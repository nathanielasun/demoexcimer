#pragma once

#include <cstdint>
#include <memory>
#include <vector>

#include "demoexcimer/core/math.h"
#include "demoexcimer/core/particle.h"
#include "demoexcimer/fields/field_system.h"
#include "demoexcimer/fields/poisson_grid.h"

namespace demoexcimer {

// Legacy alias — prefer DriveParams / FieldSystem::drive() for new code.
struct MicrowaveParams {
    double e0_v_m = 0.0;
    double freq_hz = 2.45e9;
    double angle = 0.0;
    double phase = 0.0;
    double ellipticity = 0.5;
    double wave_number = 0.0;
    int polarization = 0;
    bool enabled = false;
};

enum class BackendKind { Cpu, Metal };

enum class HostDirty : std::uint32_t {
    None = 0,
    Particles = 1u << 0,
    GridFields = 1u << 1,
    All = Particles | GridFields,
};

struct MccGpuParams {
    double dt_s = 0.0;
    double neutral_density_m3 = 0.0;
    double volume_m3 = 1.0;
    double seed_electron_temperature_ev = 2.5;
    double coalesced_electron_weight_limit = 1.0;
    std::uint32_t rng_seed = 0x5eed1234u;
    std::uint32_t step_index = 0;
};

struct MccGpuStats {
    int ionization_events = 0;
    std::size_t deposit_saturated_cells = 0;
};

// Abstract numeric backend. Lifetime: bind() once after Simulation::reset() or any
// allocation change; sync_to_device() before reading device output if the host state
// was mutated externally (e.g. MCC injected particles, kick_electrons, etc.).
// Per-step methods read/write through the bound buffers.
class Backend {
public:
    virtual ~Backend() = default;
    virtual const char* name() const = 0;

    // Bind to host-authoritative state. CpuBackend stores raw refs; MetalBackend
    // sizes its MTLBuffers to particles.capacity() and grid extents and uploads.
    virtual void bind(std::vector<Particle>& particles, PoissonGrid& grid) = 0;

    virtual void mark_host_dirty(HostDirty flags) {
        (void)flags;
    }

    // Host -> device sync. Required after host-side mutation (MCC adds particles,
    // kick_electrons changes velocities, reset() reseeds). CpuBackend: no-op.
    virtual void sync_to_device(HostDirty mask = HostDirty::All) {
        (void)mask;
    }
    // Device -> host sync. Required before MCC (needs energies), diagnostics, render.
    virtual void sync_from_device(HostDirty mask = HostDirty::All) {
        (void)mask;
    }

    // Fused deposit + Poisson + E-field (Metal); CPU runs separate calls.
    virtual double run_field_pipeline(bool periodic, int iterations, double omega) {
        deposit_charge_cic();
        const double delta = solve_poisson(periodic, iterations, omega);
        compute_e_field(periodic);
        return delta;
    }

    // Per-step ops. Assume bind() + most recent sync state is correct.
    virtual void   deposit_charge_cic() = 0;
    virtual double solve_poisson(bool periodic, int iterations, double omega) = 0;
    virtual void   compute_e_field(bool periodic) = 0;
    virtual double gather_and_push(double t_s, const FieldSystem& fields, double dt_s) = 0;
    virtual void   apply_boundaries(int boundary_mode, double bounce,
                                    double width_m, double height_m) {
        (void)boundary_mode;
        (void)bounce;
        (void)width_m;
        (void)height_m;
    }
    virtual bool   perform_mcc(const MccGpuParams& params, MccGpuStats& stats) {
        (void)params;
        (void)stats;
        return false;
    }
    virtual double reduce_kinetic_energy_ev() = 0;
    virtual std::size_t deposit_saturated_cells() const { return 0; }
    virtual bool host_particles_dirty() const { return false; }
};

std::unique_ptr<Backend> make_backend(BackendKind kind);
bool backend_available(BackendKind kind);
const char* backend_kind_name(BackendKind kind);

}  // namespace demoexcimer
