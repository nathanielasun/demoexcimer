// Metal compute backend.
//
// All Obj-C objects (id<MT...>) are ARC-managed via -fobjc-arc; they release
// when the MetalBackend C++ object's lifetime ends. The only manual lifetime
// management is the std::unique_ptr fallback to CpuBackend when kernel
// compilation fails (e.g. running on a stub device).
//
// Per-step flow:
//   sync_to_device()  -> memcpy host particles into MTLBuffer (shared storage)
//   deposit_charge_cic() -> clear_atomic_int + deposit + unscale_rho
//   solve_poisson() -> per-iteration: red sweep + black sweep (Dirichlet skips
//                      boundary cells, periodic uses wrap; mean_rho is computed
//                      via a partial-sum kernel + host finalize)
//   compute_e_field() -> single 2D dispatch
//   gather_and_push() -> single 1D dispatch; absorbed power partials reduced on host
//   sync_from_device() -> memcpy back

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <numeric>
#include <string>
#include <vector>

#include "demoexcimer/backend/backend.h"
#include "demoexcimer/backend/cpu_backend.h"
#include "demoexcimer/backend/metal_backend.h"
#include "demoexcimer/core/constants.h"
#include "demoexcimer/core/math.h"
#include "demoexcimer/core/particle.h"
#include "demoexcimer/core/species.h"
#include "demoexcimer/fields/electric_drive.h"
#include "demoexcimer/fields/field_system.h"
#include "demoexcimer/fields/magnetic_grid.h"
#include "demoexcimer/fields/poisson_grid.h"
#include "demoexcimer/mcc/cross_section.h"
#include "demoexcimer/pusher/pusher.h"
#include "demoexcimer/backend/metal_sources.h"

namespace demoexcimer {

namespace {

// GPU-side particle layout. Must match struct GPUParticle in common.metal.
struct alignas(16) GPUParticleHost {
    int   species;
    float weight;
    float pos_x, pos_y;
    float vel_x, vel_y, vel_z;
    float pad0;
    float pvel_x, pvel_y, pvel_z;
    float pad1;
};
static_assert(sizeof(GPUParticleHost) == 48, "GPUParticleHost size drift");

struct alignas(16) GridParamsGPU {
    int   cols;
    int   rows;
    float dx;
    float dy;
    float thickness_m;
    int   periodic;
    int   pad[2];
};

struct alignas(16) PushParamsGPU {
    float mw_e0, mw_freq_hz, mw_angle, mw_phase;
    float mw_ellipticity, mw_wave_number;
    int   mw_polarization, mw_enabled;
    int   drive_mode;
    int   magnetic_grid;
    int   include_self_absorbed;
    int   pad0;
    float beam_center_x, beam_center_y, beam_waist_m;
    float Bx, By, Bz;
    float t_s, dt_s;
};

struct alignas(16) PoissonParamsGPU {
    float omega;
    int   periodic;
    float mean_rho;
    int   pad;
};

struct alignas(16) BoundaryParamsGPU {
    int   mode;
    float bounce;
    float width_m;
    float height_m;
};

struct alignas(16) MccParamsGPU {
    float dt_s;
    float neutral_density_m3;
    float inv_volume_m3;
    float seed_electron_temperature_ev;
    float coalesced_electron_weight_limit;
    std::uint32_t rng_seed;
    std::uint32_t step_index;
    int   ion_pass;
    int   max_particle_capacity;
};

std::size_t round_up(std::size_t value, std::size_t multiple) {
    if (multiple == 0) return value;
    const std::size_t remainder = value % multiple;
    return remainder == 0 ? value : value + (multiple - remainder);
}

std::uint32_t checked_u32_count(std::size_t value) {
    const auto limit = static_cast<std::size_t>(std::numeric_limits<std::uint32_t>::max());
    return static_cast<std::uint32_t>(std::min(value, limit));
}

Species species_from_device_value(int raw) {
    return (raw >= 0 && raw < kSpeciesCount)
        ? static_cast<Species>(raw)
        : static_cast<Species>(-1);
}

float bits_to_float(std::uint32_t bits) {
    float out = 0.0f;
    std::memcpy(&out, &bits, sizeof(float));
    return out;
}

}  // namespace

class MetalBackend final : public Backend {
public:
    MetalBackend();
    const char* name() const override { return device_name_.c_str(); }

    void bind(std::vector<Particle>& particles, PoissonGrid& grid) override;

    void mark_host_dirty(HostDirty flags) override;
    void sync_to_device(HostDirty mask = HostDirty::All) override;
    void sync_from_device(HostDirty mask = HostDirty::All) override;

    double run_field_pipeline(bool periodic, int iterations, double omega) override;
    void   deposit_charge_cic() override;
    double solve_poisson(bool periodic, int iterations, double omega) override;
    void   compute_e_field(bool periodic) override;
    double gather_and_push(double t_s, const FieldSystem& fields, double dt_s) override;
    void   apply_boundaries(int boundary_mode, double bounce,
                            double width_m, double height_m) override;
    bool   perform_mcc(const MccGpuParams& params, MccGpuStats& stats) override;
    double reduce_kinetic_energy_ev() override;
    std::size_t deposit_saturated_cells() const override { return last_deposit_sat_; }
    bool host_particles_dirty() const override {
        return (static_cast<std::uint32_t>(host_dirty_) &
            static_cast<std::uint32_t>(HostDirty::Particles)) != 0u;
    }

    bool kernels_ok() const { return library_ != nil && pipelines_ok_; }

private:
    void compile_pipelines();
    void ensure_particle_buffer(std::size_t n, bool allow_shrink = false);
    void ensure_grid_buffers(int cols, int rows);
    void ensure_particle_partials(std::size_t n);
    void ensure_grid_partials(std::size_t n_grid);
    void upload_grid_params(bool periodic);
    void clear_gpu_field_buffers();
    void run_compute(id<MTLComputePipelineState> pipe,
                     std::initializer_list<id<MTLBuffer>> buffers,
                     MTLSize threads, MTLSize tg);

    // ARC-managed
    id<MTLDevice> device_ = nil;
    id<MTLCommandQueue> queue_ = nil;
    id<MTLLibrary> library_ = nil;
    id<MTLComputePipelineState> pso_clear_int_ = nil;
    id<MTLComputePipelineState> pso_deposit_ = nil;
    id<MTLComputePipelineState> pso_unscale_rho_ = nil;
    id<MTLComputePipelineState> pso_poisson_color_ = nil;
    id<MTLComputePipelineState> pso_rho_partial_sum_ = nil;
    id<MTLComputePipelineState> pso_efield_ = nil;
    id<MTLComputePipelineState> pso_push_ = nil;
    id<MTLComputePipelineState> pso_reduce_ = nil;
    id<MTLComputePipelineState> pso_deposit_float_ = nil;
    id<MTLComputePipelineState> pso_clear_rho_float_ = nil;
    id<MTLComputePipelineState> pso_poisson_delta_ = nil;
    id<MTLComputePipelineState> pso_boundaries_ = nil;
    id<MTLComputePipelineState> pso_mcc_weights_ = nil;
    id<MTLComputePipelineState> pso_mcc_drag_ = nil;
    id<MTLComputePipelineState> pso_mcc_electrons_ = nil;

    id<MTLBuffer> particles_buf_ = nil;
    std::size_t particles_capacity_ = 0;
    id<MTLBuffer> rho_atomic_buf_ = nil;
    id<MTLBuffer> rho_float_buf_  = nil;
    id<MTLBuffer> phi_buf_ = nil;
    id<MTLBuffer> ex_buf_  = nil;
    id<MTLBuffer> ey_buf_  = nil;
    id<MTLBuffer> bx_buf_  = nil;
    id<MTLBuffer> by_buf_  = nil;
    id<MTLBuffer> bz_buf_  = nil;
    id<MTLBuffer> particle_partials_buf_ = nil;
    id<MTLBuffer> grid_partials_buf_ = nil;
    id<MTLBuffer> sat_counter_buf_ = nil;
    id<MTLBuffer> max_delta_buf_ = nil;
    id<MTLBuffer> mcc_weights_buf_ = nil;
    id<MTLBuffer> mcc_elastic_lut_buf_ = nil;
    id<MTLBuffer> mcc_excite_lut_buf_ = nil;
    id<MTLBuffer> mcc_ion_lut_buf_ = nil;
    id<MTLBuffer> mcc_thresholds_buf_ = nil;
    id<MTLBuffer> mcc_ion_events_buf_ = nil;
    id<MTLBuffer> mcc_live_count_buf_ = nil;
    int grid_cols_ = 0, grid_rows_ = 0;
    std::size_t particle_partials_capacity_ = 0;
    std::size_t grid_partials_capacity_ = 0;

    GridParamsGPU grid_gpu_{};

    std::string device_name_ = "metal";
    std::vector<Particle>* particles_ = nullptr;
    PoissonGrid* grid_ = nullptr;
    bool pipelines_ok_ = false;
    bool use_float_deposit_ = false;
    HostDirty host_dirty_ = HostDirty::All;
    std::size_t last_deposit_sat_ = 0;

    // Fallback if pipeline build fails — keeps Simulation alive on any hiccup.
    std::unique_ptr<CpuBackend> cpu_fallback_;

    void upload_mcc_luts();
    void upload_magnetic_grid(const MagneticGrid& grid);
    bool probe_float_atomic_deposit();
};

MetalBackend::MetalBackend() {
    device_ = MTLCreateSystemDefaultDevice();
    if (!device_) return;
    queue_ = [device_ newCommandQueue];
    device_name_ = "metal(";
    device_name_ += [[device_ name] UTF8String];
    device_name_ += ")";
    sat_counter_buf_ = [device_ newBufferWithLength:sizeof(std::uint32_t)
                                              options:MTLResourceStorageModeShared];
    max_delta_buf_ = [device_ newBufferWithLength:sizeof(std::uint32_t)
                                           options:MTLResourceStorageModeShared];
    mcc_weights_buf_ = [device_ newBufferWithLength:7 * sizeof(float)
                                            options:MTLResourceStorageModeShared];
    mcc_elastic_lut_buf_ = [device_ newBufferWithLength:512 * sizeof(float)
                                                options:MTLResourceStorageModeShared];
    mcc_excite_lut_buf_ = [device_ newBufferWithLength:512 * sizeof(float)
                                               options:MTLResourceStorageModeShared];
    mcc_ion_lut_buf_ = [device_ newBufferWithLength:512 * sizeof(float)
                                             options:MTLResourceStorageModeShared];
    mcc_thresholds_buf_ = [device_ newBufferWithLength:5 * sizeof(float)
                                                 options:MTLResourceStorageModeShared];
    mcc_ion_events_buf_ = [device_ newBufferWithLength:sizeof(std::uint32_t)
                                                options:MTLResourceStorageModeShared];
    mcc_live_count_buf_ = [device_ newBufferWithLength:sizeof(std::uint32_t)
                                               options:MTLResourceStorageModeShared];
    compile_pipelines();
    if (!pipelines_ok_) cpu_fallback_ = std::make_unique<CpuBackend>();
    else upload_mcc_luts();
}

void MetalBackend::compile_pipelines() {
    NSError* err = nil;
    MTLCompileOptions* opts = [MTLCompileOptions new];
#if DEMOEXCIMER_METAL_FAST_MATH
    opts.fastMathEnabled = YES;
#else
    opts.fastMathEnabled = NO;
#endif
    NSString* src = [NSString stringWithUTF8String:kMetalShaderSource];
    library_ = [device_ newLibraryWithSource:src options:opts error:&err];
    if (!library_) {
        if (err) NSLog(@"[demopic] Metal compile error: %@", err);
        return;
    }

    auto pso = [&](NSString* name, __strong id<MTLComputePipelineState>& out) {
        id<MTLFunction> fn = [library_ newFunctionWithName:name];
        if (!fn) return false;
        NSError* e = nil;
        out = [device_ newComputePipelineStateWithFunction:fn error:&e];
        if (!out) { NSLog(@"[demopic] Metal pipeline error %@: %@", name, e); return false; }
        return true;
    };

    pipelines_ok_ =
        pso(@"clear_atomic_int",   pso_clear_int_) &&
        pso(@"clear_rho_float",    pso_clear_rho_float_) &&
        pso(@"deposit_charge_cic", pso_deposit_) &&
        pso(@"deposit_charge_cic_float", pso_deposit_float_) &&
        pso(@"unscale_rho",        pso_unscale_rho_) &&
        pso(@"poisson_sor_color",  pso_poisson_color_) &&
        pso(@"poisson_sor_color_delta", pso_poisson_delta_) &&
        pso(@"rho_partial_sum",    pso_rho_partial_sum_) &&
        pso(@"compute_efield",     pso_efield_) &&
        pso(@"gather_and_push",    pso_push_) &&
        pso(@"reduce_partial",     pso_reduce_) &&
        pso(@"apply_boundaries",   pso_boundaries_) &&
        pso(@"mcc_accumulate_krypton_weights", pso_mcc_weights_) &&
        pso(@"mcc_ion_drag",       pso_mcc_drag_) &&
        pso(@"mcc_process_electrons", pso_mcc_electrons_);

    use_float_deposit_ = pipelines_ok_ && probe_float_atomic_deposit();
}

namespace {

constexpr int kMccLutBins = 512;
constexpr float kMccLutEmaxEv = 500.0f;

void fill_mcc_lut(const CrossSectionTable& table, float* out) {
    for (int i = 0; i < kMccLutBins; ++i) {
        const float energy = kMccLutEmaxEv * static_cast<float>(i) /
            static_cast<float>(kMccLutBins - 1);
        out[i] = static_cast<float>(table.sample(energy));
    }
}

}  // namespace

void MetalBackend::upload_mcc_luts() {
    if (!mcc_elastic_lut_buf_) return;
    fill_mcc_lut(kr_elastic_table(), static_cast<float*>([mcc_elastic_lut_buf_ contents]));
    fill_mcc_lut(kr_excitation_table(), static_cast<float*>([mcc_excite_lut_buf_ contents]));
    fill_mcc_lut(kr_ionization_table(), static_cast<float*>([mcc_ion_lut_buf_ contents]));
    float thresholds[5] = {
        static_cast<float>(KR_IONIZATION_EV_1),
        static_cast<float>(24.35984),
        static_cast<float>(36.950),
        static_cast<float>(52.5),
        static_cast<float>(64.7),
    };
    std::memcpy([mcc_thresholds_buf_ contents], thresholds, sizeof(thresholds));
}

bool MetalBackend::probe_float_atomic_deposit() {
    if (!pso_deposit_float_ || !pso_clear_rho_float_ || !device_) return false;
    ensure_grid_buffers(4, 4);
    GPUParticleHost test{};
    test.species = static_cast<int>(Species::Electron);
    test.weight = 1.0f;
    test.pos_x = grid_gpu_.dx * 0.5f;
    test.pos_y = grid_gpu_.dy * 0.5f;
    particles_buf_ = [device_ newBufferWithLength:sizeof(GPUParticleHost) * 2
                                            options:MTLResourceStorageModeShared];
    auto* gpu = static_cast<GPUParticleHost*>([particles_buf_ contents]);
    gpu[0] = test;
    gpu[1] = test;
    grid_gpu_.cols = 4;
    grid_gpu_.rows = 4;
    grid_gpu_.dx = 1.0e-6f / 3.0f;
    grid_gpu_.dy = 1.0e-6f / 3.0f;
    grid_gpu_.thickness_m = 1.0e-6f;
    grid_gpu_.periodic = 0;
    const uint32_t n_grid = 16;
    const uint32_t n_particles = 2;

    id<MTLCommandBuffer> cmd = [queue_ commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
    [enc setComputePipelineState:pso_clear_rho_float_];
    [enc setBuffer:rho_float_buf_ offset:0 atIndex:0];
    [enc dispatchThreads:MTLSizeMake(n_grid, 1, 1) threadsPerThreadgroup:MTLSizeMake(16, 1, 1)];
    [enc setComputePipelineState:pso_deposit_float_];
    [enc setBuffer:particles_buf_ offset:0 atIndex:0];
    [enc setBuffer:rho_float_buf_ offset:0 atIndex:1];
    [enc setBytes:&grid_gpu_ length:sizeof(grid_gpu_) atIndex:2];
    [enc setBytes:&n_particles length:sizeof(uint32_t) atIndex:3];
    [enc dispatchThreads:MTLSizeMake(n_particles, 1, 1) threadsPerThreadgroup:MTLSizeMake(2, 1, 1)];
    [enc endEncoding];
    [cmd commit];
    [cmd waitUntilCompleted];

    const auto* rho = static_cast<const float*>([rho_float_buf_ contents]);
    return rho[5] != 0.0f || rho[6] != 0.0f;
}

void MetalBackend::mark_host_dirty(HostDirty flags) {
    host_dirty_ = static_cast<HostDirty>(static_cast<std::uint32_t>(host_dirty_) |
        static_cast<std::uint32_t>(flags));
}

void MetalBackend::bind(std::vector<Particle>& particles, PoissonGrid& grid) {
    particles_ = &particles;
    grid_ = &grid;
    if (!pipelines_ok_) { cpu_fallback_->bind(particles, grid); return; }
    ensure_particle_buffer(particles.size(), /*allow_shrink*/true);
    ensure_grid_buffers(grid.cols, grid.rows);
    mark_host_dirty(HostDirty::All);
}

void MetalBackend::ensure_particle_buffer(std::size_t n, bool allow_shrink) {
    if (n == 0) n = 1;
    if (n > static_cast<std::size_t>(std::numeric_limits<std::uint32_t>::max())) {
        n = static_cast<std::size_t>(std::numeric_limits<std::uint32_t>::max());
    }
    if (particles_buf_ && particles_capacity_ >= n &&
        (!allow_shrink || particles_capacity_ <= std::max<std::size_t>(n * 2u, 1024u))) {
        ensure_particle_partials(n);
        return;
    }
    const std::size_t want = allow_shrink
        ? n
        : std::max(n, std::max<std::size_t>(particles_capacity_ * 2u, 1u));
    const std::size_t bytes = want * sizeof(GPUParticleHost);
    particles_buf_ = [device_ newBufferWithLength:bytes
                                          options:MTLResourceStorageModeShared];
    particles_capacity_ = want;
    ensure_particle_partials(want);
}

void MetalBackend::ensure_particle_partials(std::size_t n) {
    const std::size_t want = std::max<std::size_t>(1u, round_up(n, 128u) + 128u);
    if (particle_partials_buf_ && particle_partials_capacity_ >= want &&
        particle_partials_capacity_ <= std::max<std::size_t>(want * 2u, 1024u)) {
        return;
    }
    particle_partials_buf_ = [device_ newBufferWithLength:want * sizeof(float)
                                                  options:MTLResourceStorageModeShared];
    particle_partials_capacity_ = want;
}

void MetalBackend::ensure_grid_partials(std::size_t n_grid) {
    const std::size_t want = std::max<std::size_t>(1u, (n_grid + 255u) / 256u);
    if (grid_partials_buf_ && grid_partials_capacity_ >= want &&
        grid_partials_capacity_ <= std::max<std::size_t>(want * 2u, 1024u)) {
        return;
    }
    grid_partials_buf_ = [device_ newBufferWithLength:want * sizeof(float)
                                              options:MTLResourceStorageModeShared];
    grid_partials_capacity_ = want;
}

void MetalBackend::ensure_grid_buffers(int cols, int rows) {
    if (cols == grid_cols_ && rows == grid_rows_ && rho_atomic_buf_) return;
    const std::size_t n = static_cast<std::size_t>(cols) * static_cast<std::size_t>(rows);
    rho_atomic_buf_ = [device_ newBufferWithLength:n * sizeof(int32_t)
                                            options:MTLResourceStorageModeShared];
    rho_float_buf_  = [device_ newBufferWithLength:n * sizeof(float)
                                            options:MTLResourceStorageModeShared];
    phi_buf_ = [device_ newBufferWithLength:n * sizeof(float)
                                     options:MTLResourceStorageModeShared];
    ex_buf_  = [device_ newBufferWithLength:n * sizeof(float)
                                     options:MTLResourceStorageModeShared];
    ey_buf_  = [device_ newBufferWithLength:n * sizeof(float)
                                     options:MTLResourceStorageModeShared];
    bx_buf_  = [device_ newBufferWithLength:n * sizeof(float)
                                     options:MTLResourceStorageModeShared];
    by_buf_  = [device_ newBufferWithLength:n * sizeof(float)
                                     options:MTLResourceStorageModeShared];
    bz_buf_  = [device_ newBufferWithLength:n * sizeof(float)
                                     options:MTLResourceStorageModeShared];
    ensure_grid_partials(n);
    grid_cols_ = cols;
    grid_rows_ = rows;
}

void MetalBackend::upload_grid_params(bool periodic) {
    grid_gpu_.cols = grid_->cols;
    grid_gpu_.rows = grid_->rows;
    grid_gpu_.dx = static_cast<float>(grid_->dx());
    grid_gpu_.dy = static_cast<float>(grid_->dy());
    grid_gpu_.thickness_m = static_cast<float>(grid_->thickness_m);
    grid_gpu_.periodic = periodic ? 1 : 0;
}

void MetalBackend::clear_gpu_field_buffers() {
    if (!phi_buf_ || !ex_buf_ || !ey_buf_) {
        return;
    }
    const std::size_t n = static_cast<std::size_t>(grid_cols_) * static_cast<std::size_t>(grid_rows_);
    if (n == 0) {
        return;
    }
    const std::size_t bytes = n * sizeof(float);
    std::memset([phi_buf_ contents], 0, bytes);
    std::memset([ex_buf_ contents], 0, bytes);
    std::memset([ey_buf_ contents], 0, bytes);
}

void MetalBackend::sync_to_device(HostDirty mask) {
    if (!pipelines_ok_) { cpu_fallback_->sync_to_device(mask); return; }
    if (!particles_ || !grid_) return;
    const auto dirty = static_cast<std::uint32_t>(host_dirty_);
    const auto want = static_cast<std::uint32_t>(mask);
    if ((dirty & want) == 0u) return;

    if ((want & static_cast<std::uint32_t>(HostDirty::Particles)) != 0u) {
        ensure_particle_buffer(particles_->size());
        auto* gpu = static_cast<GPUParticleHost*>([particles_buf_ contents]);
        const std::size_t particle_count = std::min<std::size_t>(
            particles_->size(), std::numeric_limits<std::uint32_t>::max());
        for (std::size_t i = 0; i < particle_count; ++i) {
            const Particle& p = (*particles_)[i];
            gpu[i].species = static_cast<int>(p.species);
            gpu[i].weight = static_cast<float>(p.weight);
            gpu[i].pos_x = static_cast<float>(p.pos_m.x);
            gpu[i].pos_y = static_cast<float>(p.pos_m.y);
            gpu[i].vel_x = static_cast<float>(p.vel_m_s.x);
            gpu[i].vel_y = static_cast<float>(p.vel_m_s.y);
            gpu[i].vel_z = static_cast<float>(p.vel_m_s.z);
            gpu[i].pvel_x = static_cast<float>(p.proper_vel_m_s.x);
            gpu[i].pvel_y = static_cast<float>(p.proper_vel_m_s.y);
            gpu[i].pvel_z = static_cast<float>(p.proper_vel_m_s.z);
        }
    }

    if ((want & static_cast<std::uint32_t>(HostDirty::GridFields)) != 0u) {
        ensure_grid_buffers(grid_->cols, grid_->rows);
        const std::size_t n = static_cast<std::size_t>(grid_->cols) *
            static_cast<std::size_t>(grid_->rows);
        auto* rho_f = static_cast<float*>([rho_float_buf_ contents]);
        auto* phi_f = static_cast<float*>([phi_buf_ contents]);
        auto* ex_f  = static_cast<float*>([ex_buf_ contents]);
        auto* ey_f  = static_cast<float*>([ey_buf_ contents]);
        for (std::size_t i = 0; i < n; ++i) {
            rho_f[i] = static_cast<float>(grid_->rho_c_m3[i]);
            phi_f[i] = static_cast<float>(grid_->phi_v[i]);
            ex_f[i]  = static_cast<float>(grid_->ex_v_m[i]);
            ey_f[i]  = static_cast<float>(grid_->ey_v_m[i]);
        }
    }

    const auto cleared = static_cast<std::uint32_t>(dirty) &
        static_cast<std::uint32_t>(want);
    host_dirty_ = static_cast<HostDirty>(
        static_cast<std::uint32_t>(host_dirty_) & ~cleared);
}

void MetalBackend::sync_from_device(HostDirty mask) {
    if (!pipelines_ok_) { cpu_fallback_->sync_from_device(mask); return; }
    if (!particles_ || !grid_) return;
    const auto want = static_cast<std::uint32_t>(mask);

    if ((want & static_cast<std::uint32_t>(HostDirty::Particles)) != 0u) {
        auto* gpu = static_cast<const GPUParticleHost*>([particles_buf_ contents]);
        const std::size_t particle_count = std::min<std::size_t>(
            particles_->size(), std::numeric_limits<std::uint32_t>::max());
        for (std::size_t i = 0; i < particle_count; ++i) {
            Particle& p = (*particles_)[i];
            p.species = species_from_device_value(gpu[i].species);
            p.weight = gpu[i].weight;
            p.pos_m = Vec2{gpu[i].pos_x, gpu[i].pos_y};
            p.vel_m_s = Vec3{gpu[i].vel_x, gpu[i].vel_y, gpu[i].vel_z};
            p.proper_vel_m_s = Vec3{gpu[i].pvel_x, gpu[i].pvel_y, gpu[i].pvel_z};
        }
    }

    if ((want & static_cast<std::uint32_t>(HostDirty::GridFields)) != 0u) {
        const std::size_t n = static_cast<std::size_t>(grid_->cols) *
            static_cast<std::size_t>(grid_->rows);
        const auto* rho_f = static_cast<const float*>([rho_float_buf_ contents]);
        const auto* phi_f = static_cast<const float*>([phi_buf_ contents]);
        const auto* ex_f  = static_cast<const float*>([ex_buf_ contents]);
        const auto* ey_f  = static_cast<const float*>([ey_buf_ contents]);
        for (std::size_t i = 0; i < n; ++i) {
            grid_->rho_c_m3[i] = rho_f[i];
            grid_->phi_v[i] = phi_f[i];
            grid_->ex_v_m[i] = ex_f[i];
            grid_->ey_v_m[i] = ey_f[i];
        }
    }
}

void MetalBackend::deposit_charge_cic() {
    if (!pipelines_ok_) { cpu_fallback_->deposit_charge_cic(); return; }
    upload_grid_params(grid_ && grid_->periodic_fields());
    const uint32_t n_particles = checked_u32_count(particles_->size());
    const std::size_t n_grid_size =
        static_cast<std::size_t>(grid_cols_) * static_cast<std::size_t>(grid_rows_);
    const uint32_t n_grid = checked_u32_count(n_grid_size);

    *static_cast<std::uint32_t*>([sat_counter_buf_ contents]) = 0u;

    id<MTLCommandBuffer> cmd = [queue_ commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

    if (use_float_deposit_) {
        [enc setComputePipelineState:pso_clear_rho_float_];
        [enc setBuffer:rho_float_buf_ offset:0 atIndex:0];
        [enc dispatchThreads:MTLSizeMake(n_grid, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        [enc setComputePipelineState:pso_deposit_float_];
        [enc setBuffer:particles_buf_ offset:0 atIndex:0];
        [enc setBuffer:rho_float_buf_ offset:0 atIndex:1];
        [enc setBytes:&grid_gpu_ length:sizeof(grid_gpu_) atIndex:2];
        [enc setBytes:&n_particles length:sizeof(uint32_t) atIndex:3];
        [enc dispatchThreads:MTLSizeMake(n_particles ? n_particles : 1, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(128, 1, 1)];
    } else {
        [enc setComputePipelineState:pso_clear_int_];
        [enc setBuffer:rho_atomic_buf_ offset:0 atIndex:0];
        [enc dispatchThreads:MTLSizeMake(n_grid, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        [enc setComputePipelineState:pso_deposit_];
        [enc setBuffer:particles_buf_ offset:0 atIndex:0];
        [enc setBuffer:rho_atomic_buf_ offset:0 atIndex:1];
        [enc setBytes:&grid_gpu_ length:sizeof(grid_gpu_) atIndex:2];
        [enc setBytes:&n_particles length:sizeof(uint32_t) atIndex:3];
        [enc setBuffer:sat_counter_buf_ offset:0 atIndex:4];
        [enc dispatchThreads:MTLSizeMake(n_particles ? n_particles : 1, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(128, 1, 1)];
        [enc setComputePipelineState:pso_unscale_rho_];
        [enc setBuffer:rho_atomic_buf_ offset:0 atIndex:0];
        [enc setBuffer:rho_float_buf_  offset:0 atIndex:1];
        [enc setBytes:&n_grid length:sizeof(uint32_t) atIndex:2];
        [enc dispatchThreads:MTLSizeMake(n_grid, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
    }

    [enc endEncoding];
    [cmd commit];
    [cmd waitUntilCompleted];
    last_deposit_sat_ = *static_cast<const std::uint32_t*>([sat_counter_buf_ contents]);
}

double MetalBackend::run_field_pipeline(bool periodic, int iterations, double omega) {
    if (!pipelines_ok_) return cpu_fallback_->run_field_pipeline(periodic, iterations, omega);

    if (grid_ && grid_->prepare_poisson_solve(periodic)) {
        clear_gpu_field_buffers();
    }
    upload_grid_params(periodic);
    const uint32_t n_particles = checked_u32_count(particles_->size());
    const std::size_t n_grid_size =
        static_cast<std::size_t>(grid_cols_) * static_cast<std::size_t>(grid_rows_);
    const uint32_t n_grid = checked_u32_count(n_grid_size);
    ensure_grid_partials(n_grid_size);

    *static_cast<std::uint32_t*>([sat_counter_buf_ contents]) = 0u;
    *static_cast<std::uint32_t*>([max_delta_buf_ contents]) = 0u;

    float mean_rho = 0.0f;
    id<MTLCommandBuffer> cmd = [queue_ commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

    if (use_float_deposit_) {
        [enc setComputePipelineState:pso_clear_rho_float_];
        [enc setBuffer:rho_float_buf_ offset:0 atIndex:0];
        [enc dispatchThreads:MTLSizeMake(n_grid, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        [enc setComputePipelineState:pso_deposit_float_];
        [enc setBuffer:particles_buf_ offset:0 atIndex:0];
        [enc setBuffer:rho_float_buf_ offset:0 atIndex:1];
        [enc setBytes:&grid_gpu_ length:sizeof(grid_gpu_) atIndex:2];
        [enc setBytes:&n_particles length:sizeof(uint32_t) atIndex:3];
        [enc dispatchThreads:MTLSizeMake(n_particles ? n_particles : 1, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(128, 1, 1)];
    } else {
        [enc setComputePipelineState:pso_clear_int_];
        [enc setBuffer:rho_atomic_buf_ offset:0 atIndex:0];
        [enc dispatchThreads:MTLSizeMake(n_grid, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        [enc setComputePipelineState:pso_deposit_];
        [enc setBuffer:particles_buf_ offset:0 atIndex:0];
        [enc setBuffer:rho_atomic_buf_ offset:0 atIndex:1];
        [enc setBytes:&grid_gpu_ length:sizeof(grid_gpu_) atIndex:2];
        [enc setBytes:&n_particles length:sizeof(uint32_t) atIndex:3];
        [enc setBuffer:sat_counter_buf_ offset:0 atIndex:4];
        [enc dispatchThreads:MTLSizeMake(n_particles ? n_particles : 1, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(128, 1, 1)];
        [enc setComputePipelineState:pso_unscale_rho_];
        [enc setBuffer:rho_atomic_buf_ offset:0 atIndex:0];
        [enc setBuffer:rho_float_buf_  offset:0 atIndex:1];
        [enc setBytes:&n_grid length:sizeof(uint32_t) atIndex:2];
        [enc dispatchThreads:MTLSizeMake(n_grid, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
    }

    if (periodic) {
        [enc setComputePipelineState:pso_rho_partial_sum_];
        [enc setBuffer:rho_float_buf_ offset:0 atIndex:0];
        [enc setBuffer:grid_partials_buf_  offset:0 atIndex:1];
        [enc setBytes:&n_grid length:sizeof(uint32_t) atIndex:2];
        [enc setThreadgroupMemoryLength:256 * sizeof(float) atIndex:0];
        const uint32_t tg = 256;
        const uint32_t n_tg = (n_grid + tg - 1) / tg;
        [enc dispatchThreadgroups:MTLSizeMake(n_tg, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(tg, 1, 1)];
    }

    PoissonParamsGPU pp{};
    pp.omega = static_cast<float>(omega);
    pp.periodic = periodic ? 1 : 0;
    pp.mean_rho = 0.0f;

    [enc setComputePipelineState:pso_poisson_color_];
    [enc setBuffer:phi_buf_ offset:0 atIndex:0];
    [enc setBuffer:rho_float_buf_ offset:0 atIndex:1];
    [enc setBytes:&grid_gpu_ length:sizeof(grid_gpu_) atIndex:2];
    [enc setBytes:&pp length:sizeof(pp) atIndex:3];
    const int last_iter = std::max(1, iterations) - 1;
    for (int it = 0; it < iterations; ++it) {
        if (periodic && it == 0) {
            [enc endEncoding];
            [cmd commit];
            [cmd waitUntilCompleted];
            const auto* part = static_cast<const float*>([grid_partials_buf_ contents]);
            const uint32_t tg = 256;
            const uint32_t n_tg = (n_grid + tg - 1) / tg;
            double sum = 0.0;
            for (uint32_t i = 0; i < n_tg; ++i) sum += part[i];
            mean_rho = static_cast<float>(sum / static_cast<double>(n_grid));
            pp.mean_rho = mean_rho;
            cmd = [queue_ commandBuffer];
            enc = [cmd computeCommandEncoder];
            [enc setComputePipelineState:pso_poisson_color_];
            [enc setBuffer:phi_buf_ offset:0 atIndex:0];
            [enc setBuffer:rho_float_buf_ offset:0 atIndex:1];
            [enc setBytes:&grid_gpu_ length:sizeof(grid_gpu_) atIndex:2];
            [enc setBytes:&pp length:sizeof(pp) atIndex:3];
        }
        for (int color = 0; color <= 1; ++color) {
            const bool track_delta = (it == last_iter) && pso_poisson_delta_;
            if (track_delta) {
                [enc setComputePipelineState:pso_poisson_delta_];
            } else {
                [enc setComputePipelineState:pso_poisson_color_];
            }
            [enc setBytes:&color length:sizeof(int) atIndex:4];
            if (track_delta) {
                [enc setBuffer:max_delta_buf_ offset:0 atIndex:5];
            }
            [enc dispatchThreads:MTLSizeMake(grid_cols_, grid_rows_, 1)
                    threadsPerThreadgroup:MTLSizeMake(16, 16, 1)];
        }
    }

    [enc setComputePipelineState:pso_efield_];
    [enc setBuffer:phi_buf_ offset:0 atIndex:0];
    [enc setBuffer:ex_buf_  offset:0 atIndex:1];
    [enc setBuffer:ey_buf_  offset:0 atIndex:2];
    [enc setBytes:&grid_gpu_ length:sizeof(grid_gpu_) atIndex:3];
    [enc dispatchThreads:MTLSizeMake(grid_cols_, grid_rows_, 1)
            threadsPerThreadgroup:MTLSizeMake(16, 16, 1)];

    [enc endEncoding];
    [cmd commit];
    [cmd waitUntilCompleted];

    last_deposit_sat_ = *static_cast<const std::uint32_t*>([sat_counter_buf_ contents]);

    const std::uint32_t delta_bits = *static_cast<const std::uint32_t*>([max_delta_buf_ contents]);
    return static_cast<double>(bits_to_float(delta_bits));
}

double MetalBackend::solve_poisson(bool periodic, int iterations, double omega) {
    if (!pipelines_ok_) return cpu_fallback_->solve_poisson(periodic, iterations, omega);
    if (grid_ && grid_->prepare_poisson_solve(periodic)) {
        clear_gpu_field_buffers();
    }
    upload_grid_params(periodic);
    const std::size_t n_grid_size =
        static_cast<std::size_t>(grid_cols_) * static_cast<std::size_t>(grid_rows_);
    const uint32_t n_grid = checked_u32_count(n_grid_size);
    ensure_grid_partials(n_grid_size);

    // Compute mean_rho via partial-sum kernel + host finalize (for periodic case).
    float mean_rho = 0.0f;
    if (periodic) {
        id<MTLCommandBuffer> cmd = [queue_ commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
        [enc setComputePipelineState:pso_rho_partial_sum_];
        [enc setBuffer:rho_float_buf_ offset:0 atIndex:0];
        [enc setBuffer:grid_partials_buf_  offset:0 atIndex:1];
        [enc setBytes:&n_grid length:sizeof(uint32_t) atIndex:2];
        [enc setThreadgroupMemoryLength:256 * sizeof(float) atIndex:0];
        const uint32_t tg = 256;
        const uint32_t n_tg = (n_grid + tg - 1) / tg;
        [enc dispatchThreadgroups:MTLSizeMake(n_tg, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(tg, 1, 1)];
        [enc endEncoding];
        [cmd commit];
        [cmd waitUntilCompleted];
        const auto* part = static_cast<const float*>([grid_partials_buf_ contents]);
        double sum = 0.0;
        for (uint32_t i = 0; i < n_tg; ++i) sum += part[i];
        mean_rho = static_cast<float>(sum / static_cast<double>(n_grid));
    }

    PoissonParamsGPU pp{};
    pp.omega = static_cast<float>(omega);
    pp.periodic = periodic ? 1 : 0;
    pp.mean_rho = mean_rho;

    *static_cast<std::uint32_t*>([max_delta_buf_ contents]) = 0u;

    id<MTLCommandBuffer> cmd = [queue_ commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
    [enc setComputePipelineState:pso_poisson_color_];
    [enc setBuffer:phi_buf_ offset:0 atIndex:0];
    [enc setBuffer:rho_float_buf_ offset:0 atIndex:1];
    [enc setBytes:&grid_gpu_ length:sizeof(grid_gpu_) atIndex:2];
    [enc setBytes:&pp length:sizeof(pp) atIndex:3];
    const int last_iter = std::max(1, iterations) - 1;
    for (int it = 0; it < iterations; ++it) {
        for (int color = 0; color <= 1; ++color) {
            const bool track_delta = (it == last_iter) && pso_poisson_delta_;
            if (track_delta) {
                [enc setComputePipelineState:pso_poisson_delta_];
            } else {
                [enc setComputePipelineState:pso_poisson_color_];
            }
            [enc setBytes:&color length:sizeof(int) atIndex:4];
            if (track_delta) {
                [enc setBuffer:max_delta_buf_ offset:0 atIndex:5];
            }
            [enc dispatchThreads:MTLSizeMake(grid_cols_, grid_rows_, 1)
                    threadsPerThreadgroup:MTLSizeMake(16, 16, 1)];
        }
    }
    [enc endEncoding];
    [cmd commit];
    [cmd waitUntilCompleted];

    const std::uint32_t delta_bits = *static_cast<const std::uint32_t*>([max_delta_buf_ contents]);
    return static_cast<double>(bits_to_float(delta_bits));
}

void MetalBackend::compute_e_field(bool periodic) {
    if (!pipelines_ok_) { cpu_fallback_->compute_e_field(periodic); return; }
    upload_grid_params(periodic);
    id<MTLCommandBuffer> cmd = [queue_ commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
    [enc setComputePipelineState:pso_efield_];
    [enc setBuffer:phi_buf_ offset:0 atIndex:0];
    [enc setBuffer:ex_buf_  offset:0 atIndex:1];
    [enc setBuffer:ey_buf_  offset:0 atIndex:2];
    [enc setBytes:&grid_gpu_ length:sizeof(grid_gpu_) atIndex:3];
    [enc dispatchThreads:MTLSizeMake(grid_cols_, grid_rows_, 1)
            threadsPerThreadgroup:MTLSizeMake(16, 16, 1)];
    [enc endEncoding];
    [cmd commit];
    [cmd waitUntilCompleted];
}

void MetalBackend::upload_magnetic_grid(const MagneticGrid& magnetic) {
    if (magnetic.bx_t.empty()) {
        return;
    }
    const std::size_t n = magnetic.bx_t.size();
    float* bx = static_cast<float*>([bx_buf_ contents]);
    float* by = static_cast<float*>([by_buf_ contents]);
    float* bz = static_cast<float*>([bz_buf_ contents]);
    for (std::size_t i = 0; i < n; ++i) {
        bx[i] = static_cast<float>(magnetic.bx_t[i]);
        by[i] = static_cast<float>(magnetic.by_t[i]);
        bz[i] = static_cast<float>(magnetic.bz_t[i]);
    }
}

double MetalBackend::gather_and_push(double t_s, const FieldSystem& fields, double dt_s) {
    if (!pipelines_ok_) {
        return cpu_fallback_->gather_and_push(t_s, fields, dt_s);
    }
    const DriveParams& drive = fields.drive();
    const uint32_t n = checked_u32_count(particles_->size());
    if (n == 0) return 0.0;
    ensure_particle_partials(n);

    const Vec3 B_uniform = fields.magnetic_at({0.0, 0.0}, t_s);
    const bool mw_on = drive_contributes_to_absorbed_power(drive.mode) && drive.e0_v_m > 0.0;
    const bool grid_b = fields.magnetic_kind() == MagneticFieldKind::GridPrescribed;
    if (grid_b) {
        upload_magnetic_grid(fields.magnetic_grid());
    }

    PushParamsGPU pp{};
    pp.mw_e0 = static_cast<float>(drive.e0_v_m);
    pp.mw_freq_hz = static_cast<float>(drive.freq_hz);
    pp.mw_angle = static_cast<float>(drive.angle);
    pp.mw_phase = static_cast<float>(drive.phase);
    pp.mw_ellipticity = static_cast<float>(drive.ellipticity);
    pp.mw_wave_number = static_cast<float>(drive.wave_number);
    pp.mw_polarization = drive.polarization;
    pp.mw_enabled = mw_on ? 1 : 0;
    pp.drive_mode = static_cast<int>(drive.mode);
    pp.magnetic_grid = grid_b ? 1 : 0;
    pp.include_self_absorbed = fields.include_self_field_in_absorbed_power() ? 1 : 0;
    pp.beam_center_x = static_cast<float>(drive.beam_center_x_m);
    pp.beam_center_y = static_cast<float>(drive.beam_center_y_m);
    pp.beam_waist_m = static_cast<float>(drive.beam_waist_m);
    pp.Bx = static_cast<float>(B_uniform.x);
    pp.By = static_cast<float>(B_uniform.y);
    pp.Bz = static_cast<float>(B_uniform.z);
    pp.t_s = static_cast<float>(t_s);
    pp.dt_s = static_cast<float>(dt_s);

    id<MTLCommandBuffer> cmd = [queue_ commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

    [enc setComputePipelineState:pso_push_];
    [enc setBuffer:particles_buf_ offset:0 atIndex:0];
    [enc setBuffer:ex_buf_         offset:0 atIndex:1];
    [enc setBuffer:ey_buf_         offset:0 atIndex:2];
    [enc setBytes:&grid_gpu_ length:sizeof(grid_gpu_) atIndex:3];
    [enc setBytes:&pp length:sizeof(pp) atIndex:4];
    [enc setBytes:&n  length:sizeof(uint32_t) atIndex:5];
    [enc setBuffer:particle_partials_buf_ offset:0 atIndex:6];
    [enc setBuffer:bx_buf_         offset:0 atIndex:7];
    [enc setBuffer:by_buf_         offset:0 atIndex:8];
    [enc setBuffer:bz_buf_         offset:0 atIndex:9];
    const uint32_t tg = 128;
    const uint32_t n_round = ((n + tg - 1) / tg) * tg;
    [enc dispatchThreads:MTLSizeMake(n_round, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg, 1, 1)];

    if (pso_reduce_) {
        [enc setComputePipelineState:pso_reduce_];
        [enc setBuffer:particle_partials_buf_ offset:0 atIndex:0];
        [enc setBuffer:particle_partials_buf_ offset:0 atIndex:1];
        [enc setBytes:&n length:sizeof(uint32_t) atIndex:2];
        [enc setThreadgroupMemoryLength:tg * sizeof(float) atIndex:0];
        const uint32_t n_tg = (n + tg - 1) / tg;
        [enc dispatchThreadgroups:MTLSizeMake(n_tg, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(tg, 1, 1)];
    }

    [enc endEncoding];
    [cmd commit];
    [cmd waitUntilCompleted];

    double total = 0.0;
    if (pso_reduce_) {
        const auto* partials = static_cast<const float*>([particle_partials_buf_ contents]);
        const uint32_t n_tg = (n + tg - 1) / tg;
        for (uint32_t i = 0; i < n_tg; ++i) total += partials[i];
    } else {
        const auto* partials = static_cast<const float*>([particle_partials_buf_ contents]);
        for (uint32_t i = 0; i < n; ++i) total += partials[i];
    }
    host_dirty_ = static_cast<HostDirty>(static_cast<std::uint32_t>(host_dirty_) |
        static_cast<std::uint32_t>(HostDirty::Particles));
    return total;
}

void MetalBackend::apply_boundaries(int boundary_mode, double bounce,
                                    double width_m, double height_m) {
    if (!pipelines_ok_ || !pso_boundaries_) return;
    const uint32_t n = checked_u32_count(particles_->size());
    if (n == 0) return;

    BoundaryParamsGPU bp{};
    bp.mode = boundary_mode;
    bp.bounce = static_cast<float>(bounce);
    bp.width_m = static_cast<float>(width_m);
    bp.height_m = static_cast<float>(height_m);

    id<MTLCommandBuffer> cmd = [queue_ commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
    [enc setComputePipelineState:pso_boundaries_];
    [enc setBuffer:particles_buf_ offset:0 atIndex:0];
    [enc setBytes:&bp length:sizeof(bp) atIndex:1];
    [enc setBytes:&n length:sizeof(uint32_t) atIndex:2];
    [enc dispatchThreads:MTLSizeMake(n, 1, 1) threadsPerThreadgroup:MTLSizeMake(128, 1, 1)];
    [enc endEncoding];
    [cmd commit];
    [cmd waitUntilCompleted];
    host_dirty_ = static_cast<HostDirty>(static_cast<std::uint32_t>(host_dirty_) |
        static_cast<std::uint32_t>(HostDirty::Particles));
}

bool MetalBackend::perform_mcc(const MccGpuParams& params, MccGpuStats& stats) {
    (void)params;
    (void)stats;
    // The existing Metal MCC kernels append ionized Kr(q+1)+ particles but do
    // not select and decrement/convert the source Krq+ macro-particle. That
    // violates total krypton inventory and charge-state tracking. Host MCC is
    // conservative, so decline GPU MCC until the Metal path models target
    // removal atomically per ionization event.
    return false;
}

double MetalBackend::reduce_kinetic_energy_ev() {
    // Energy reduction is currently only used for diagnostics and bench reports
    // do not exercise it directly. Implement via CPU path after sync_from_device.
    if (!pipelines_ok_) return cpu_fallback_->reduce_kinetic_energy_ev();
    sync_from_device();
    double total = 0.0;
    for (auto& p : *particles_) {
        total += p.weight * demoexcimer::kinetic_energy_ev(p);
    }
    return total;
}

std::unique_ptr<Backend> make_metal_backend() {
    auto b = std::make_unique<MetalBackend>();
    if (!b->kernels_ok()) {
        // Even with no GPU pipelines, the backend remains usable via CPU fallback —
        // useful for surface area testing on systems without a GPU. Return it.
    }
    return b;
}

}  // namespace demoexcimer
