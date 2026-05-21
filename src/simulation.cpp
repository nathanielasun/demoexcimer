#include "demoexcimer/simulation.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <unordered_map>

#include "demoexcimer/chemistry/state_network.h"
#include "demoexcimer/core/constants.h"
#include "demoexcimer/core/params.h"
#include "demoexcimer/mcc/cross_section.h"
#include "demoexcimer/core/math.h"
#include "demoexcimer/pusher/pusher.h"
#include "demoexcimer/ui/labels.h"

namespace demoexcimer {

namespace {

constexpr int kMinGridExtent = 3;
constexpr int kMaxGridExtent = 16384;
constexpr std::size_t kMaxGridNodes = 16u * 1024u * 1024u;
constexpr int kMaxSeedParticleCount = 10000000;
constexpr std::size_t kParticleCoalesceSoftLimit = 65536u;
constexpr int kParticleCoalesceBinsPerAxis = 16;

double wrap_coordinate(double value, double extent) {
    if (extent <= 0.0) {
        return 0.0;
    }
    double v = std::fmod(value, extent);
    if (v < 0.0) {
        v += extent;
    }
    return v;
}

std::size_t checked_particle_reserve(std::size_t seed_count, std::size_t neutral_count) {
    const std::size_t krypton_macros = seed_count + neutral_count;
    const std::size_t initial = 2u * seed_count + neutral_count;
    const std::size_t limit = std::numeric_limits<std::uint32_t>::max();
    if (initial >= limit) {
        return limit;
    }
    const std::size_t slack = std::min<std::size_t>(krypton_macros, 4096u);
    return std::min(limit, initial + slack);
}

void clamp_grid_params(int& cols, int& rows) {
    cols = std::clamp(cols, kMinGridExtent, kMaxGridExtent);
    rows = std::clamp(rows, kMinGridExtent, kMaxGridExtent);

    const auto fits = [](int c, int r) {
        return static_cast<std::size_t>(c) <=
            kMaxGridNodes / static_cast<std::size_t>(std::max(1, r));
    };
    if (fits(cols, rows)) {
        return;
    }

    if (cols >= rows) {
        cols = static_cast<int>(std::max<std::size_t>(
            kMinGridExtent, kMaxGridNodes / static_cast<std::size_t>(rows)));
    } else {
        rows = static_cast<int>(std::max<std::size_t>(
            kMinGridExtent, kMaxGridNodes / static_cast<std::size_t>(cols)));
    }
}

double shifted_ionization_cross_section(
    const CrossSectionTable& base, double electron_energy_ev, double threshold_ev) {
    if (electron_energy_ev <= threshold_ev) {
        return 0.0;
    }
    const double shifted_energy = electron_energy_ev - threshold_ev + KR_IONIZATION_EV_1;
    return base.sample(shifted_energy);
}

void particle_cell_index(
    const PoissonGrid& grid,
    const Vec2& pos_m,
    int& ix,
    int& iy) {
    const double gx = clamp_value(pos_m.x / grid.dx(), 0.0, static_cast<double>(grid.cols - 1));
    const double gy = clamp_value(pos_m.y / grid.dy(), 0.0, static_cast<double>(grid.rows - 1));
    ix = std::min(grid.cols - 1, std::max(0, static_cast<int>(gx)));
    iy = std::min(grid.rows - 1, std::max(0, static_cast<int>(gy)));
}

void deposit_krypton_weights_per_cell(
    const PoissonGrid& grid,
    const std::vector<Particle>& particles,
    bool periodic,
    std::vector<std::array<double, kKryptonChargeStateCount>>& cell_weights) {
    const std::size_t n_cells =
        static_cast<std::size_t>(grid.cols) * static_cast<std::size_t>(grid.rows);
    cell_weights.assign(n_cells, {});
    if (n_cells == 0) {
        return;
    }
    const double gx_scale = grid.dx();
    const double gy_scale = grid.dy();
    for (const auto& p : particles) {
        const int charge_state = charge_state_for_species(p.species);
        if (charge_state < 0 || charge_state > kKryptonMaxChargeState ||
            !is_finite(p.weight) || p.weight <= 0.0) {
            continue;
        }
        const double gx = clamp_value(p.pos_m.x / gx_scale, 0.0, static_cast<double>(grid.cols - 1));
        const double gy = clamp_value(p.pos_m.y / gy_scale, 0.0, static_cast<double>(grid.rows - 1));
        int ix0 = std::min(grid.cols - 2, std::max(0, static_cast<int>(std::floor(gx))));
        int iy0 = std::min(grid.rows - 2, std::max(0, static_cast<int>(std::floor(gy))));
        int ix1 = ix0 + 1;
        int iy1 = iy0 + 1;
        if (periodic) {
            ix0 %= grid.cols;
            iy0 %= grid.rows;
            ix1 %= grid.cols;
            iy1 %= grid.rows;
        }
        const double tx = gx - std::floor(gx);
        const double ty = gy - std::floor(gy);
        const std::size_t cs = static_cast<std::size_t>(charge_state);
        auto& w00 = cell_weights[grid.index(ix0, iy0)][cs];
        auto& w10 = cell_weights[grid.index(ix1, iy0)][cs];
        auto& w01 = cell_weights[grid.index(ix0, iy1)][cs];
        auto& w11 = cell_weights[grid.index(ix1, iy1)][cs];
        w00 += p.weight * (1.0 - tx) * (1.0 - ty);
        w10 += p.weight * tx * (1.0 - ty);
        w01 += p.weight * (1.0 - tx) * ty;
        w11 += p.weight * tx * ty;
    }
}

double cell_krypton_weight_near(
    const PoissonGrid& grid,
    const std::vector<std::array<double, kKryptonChargeStateCount>>& cell_weights,
    int ix,
    int iy,
    int charge_state) {
    double total = 0.0;
    for (int dy = -1; dy <= 1; ++dy) {
        for (int dx = -1; dx <= 1; ++dx) {
            int cx = ix + dx;
            int cy = iy + dy;
            if (grid.periodic_fields()) {
                cx = (cx % grid.cols + grid.cols) % grid.cols;
                cy = (cy % grid.rows + grid.rows) % grid.rows;
            } else {
                if (cx < 0 || cy < 0 || cx >= grid.cols || cy >= grid.rows) {
                    continue;
                }
            }
            total += cell_weights[grid.index(cx, cy)][static_cast<std::size_t>(charge_state)];
        }
    }
    return total;
}

Particle* select_weighted_species_target_near(
    std::vector<Particle>& particles,
    Species species,
    int ix,
    int iy,
    const PoissonGrid& grid,
    double total_weight,
    std::mt19937& rng) {
    if (!is_finite(total_weight) || total_weight <= 0.0) {
        return nullptr;
    }
    std::uniform_real_distribution<double> target_dist{0.0, total_weight};
    double selector = target_dist(rng);
    for (auto& particle : particles) {
        if (particle.species != species ||
            !is_finite(particle.weight) ||
            particle.weight <= 0.0) {
            continue;
        }
        int px = 0;
        int py = 0;
        particle_cell_index(grid, particle.pos_m, px, py);
        if (std::abs(px - ix) > 1 || std::abs(py - iy) > 1) {
            continue;
        }
        if (selector <= particle.weight) {
            return &particle;
        }
        selector -= particle.weight;
    }
    return nullptr;
}

bool finite_vec(const Vec2& v) {
    return is_finite(v.x) && is_finite(v.y);
}

bool finite_vec(const Vec3& v) {
    return is_finite(v.x) && is_finite(v.y) && is_finite(v.z);
}

struct CoalesceKey {
    int species = 0;
    int x_bin = 0;
    int y_bin = 0;
    int energy_bin = 0;

    bool operator==(const CoalesceKey& other) const {
        return species == other.species &&
            x_bin == other.x_bin &&
            y_bin == other.y_bin &&
            energy_bin == other.energy_bin;
    }
};

struct CoalesceKeyHash {
    std::size_t operator()(const CoalesceKey& key) const {
        std::size_t h = 1469598103934665603ull;
        auto mix = [&](int value) {
            h ^= static_cast<std::size_t>(value + 0x9e3779b9);
            h *= 1099511628211ull;
        };
        mix(key.species);
        mix(key.x_bin);
        mix(key.y_bin);
        mix(key.energy_bin);
        return h;
    }
};

struct CoalesceAccum {
    Particle exemplar;
    double weight = 0.0;
    Vec2 weighted_pos{};
    Vec3 weighted_vel{};
    double weighted_energy_ev = 0.0;
    std::size_t count = 0;
};

std::size_t particle_coalesce_limit(std::size_t initial_count) {
    if (initial_count > std::numeric_limits<std::size_t>::max() / 4u) {
        return std::numeric_limits<std::size_t>::max();
    }
    return std::max(kParticleCoalesceSoftLimit, 4u * initial_count);
}

int coalesce_axis_bin(double value, double extent) {
    if (!is_finite(value) || !is_finite(extent) || extent <= 0.0) {
        return 0;
    }
    const double normalized = clamp_value(value / extent, 0.0, 0.999999999);
    return std::clamp(
        static_cast<int>(normalized * static_cast<double>(kParticleCoalesceBinsPerAxis)),
        0,
        kParticleCoalesceBinsPerAxis - 1);
}

int coalesce_energy_bin(Species species, double energy_ev) {
    if (species == Species::NeutralKr) {
        return 0;
    }
    if (!is_finite(energy_ev) || energy_ev <= 1.0e-9) {
        return 0;
    }

    // Four bins per decade keeps merged particles close in energy without
    // letting high-count torus avalanches create one macro per collision.
    const int bucket = static_cast<int>(std::floor(std::log10(energy_ev) * 4.0)) + 48;
    return std::clamp(bucket, 0, 96);
}

Vec3 velocity_from_energy_along(Vec3 direction, double energy_ev, double mass_kg) {
    if (!finite_vec(direction) || length2(direction) <= 0.0) {
        direction = {1.0, 0.0, 0.0};
    }
    const double norm = std::sqrt(std::max(1.0e-300, length2(direction)));
    const double speed = std::sqrt(
        2.0 * std::max(0.0, energy_ev) * ELEMENTARY_CHARGE / mass_kg);
    return direction / norm * std::min(speed, 0.999999 * PHYSICAL_C);
}

}  // namespace

Simulation::Simulation(int width, int height)
    : world_w{std::max(1, width)}, world_h{std::max(1, height)}
{
    backend_ = make_backend(backend_kind_);
    reset();
}

void Simulation::set_backend(BackendKind kind) {
    if (backend_ && backend_kind_ == kind) return;
    if (backend_) backend_->sync_from_device();
    auto fresh = make_backend(kind);
    if (!fresh) return;  // unsupported on this platform
    backend_ = std::move(fresh);
    backend_kind_ = kind;
    backend_->bind(particles, grid);
    backend_->sync_to_device();
}

double Simulation::width_m() const {
    return plasma_params.domain_width_um * 1.0e-6;
}

double Simulation::height_m() const {
    return plasma_params.domain_height_um * 1.0e-6;
}

double Simulation::thickness_m() const {
    return plasma_params.slab_thickness_um * 1.0e-6;
}

double Simulation::volume_m3() const {
    return std::max(1.0e-30, width_m() * height_m() * thickness_m());
}

NeutralKrBackground Simulation::neutral_background() const {
    NeutralKrBackground neutral;
    neutral.pressure_pa = plasma_params.pressure_pa;
    neutral.temperature_k = plasma_params.gas_temperature_k;
    const double V = volume_m3();
    neutral.density_m3 = (V > 0.0) ? (krypton_weight_for_charge_state(0) / V) : 0.0;
    return neutral;
}

std::size_t Simulation::normalize_invalid_species() {
    std::size_t normalized = 0;
    for (auto& p : particles) {
        if (!is_valid_species(p.species)) {
            p.species = Species::Electron;
            normalized++;
        }
    }
    return normalized;
}

std::size_t Simulation::normalize_nonfinite_particles() {
    std::size_t normalized = 0;
    for (auto& p : particles) {
        if (is_finite(p.weight) && finite_vec(p.pos_m) &&
            finite_vec(p.vel_m_s) && finite_vec(p.proper_vel_m_s) &&
            is_finite(p.kinetic_energy_ev)) {
            continue;
        }
        p.species = Species::NeutralKr;
        p.weight = 0.0;
        p.pos_m = {};
        p.vel_m_s = {};
        p.proper_vel_m_s = {};
        p.kinetic_energy_ev = 0.0;
        normalized++;
    }
    return normalized;
}

double Simulation::krypton_weight_for_charge_state(int charge_state) const {
    double total = 0.0;
    for (const auto& p : particles) {
        if (is_valid_species(p.species) &&
            charge_state_for_species(p.species) == charge_state &&
            is_finite(p.weight) &&
            p.weight > 0.0) {
            total += p.weight;
        }
    }
    return total;
}

std::size_t Simulation::coalesce_particles_if_needed() {
    const std::size_t limit = particle_coalesce_limit(initial_particle_count_);
    if (particles.size() <= limit) {
        return 0;
    }

    std::unordered_map<CoalesceKey, CoalesceAccum, CoalesceKeyHash> bins;
    bins.reserve(std::min(particles.size(), limit));

    for (const auto& p : particles) {
        if (!is_valid_species(p.species) ||
            !is_finite(p.weight) ||
            p.weight <= 0.0 ||
            !finite_vec(p.pos_m) ||
            !finite_vec(p.vel_m_s) ||
            !finite_vec(p.proper_vel_m_s) ||
            !is_finite(p.kinetic_energy_ev)) {
            continue;
        }

        CoalesceKey key;
        key.species = static_cast<int>(p.species);
        key.x_bin = coalesce_axis_bin(p.pos_m.x, width_m());
        key.y_bin = coalesce_axis_bin(p.pos_m.y, height_m());
        key.energy_bin = coalesce_energy_bin(p.species, p.kinetic_energy_ev);

        auto& accum = bins[key];
        if (accum.count == 0) {
            accum.exemplar = p;
        }
        accum.weight += p.weight;
        accum.weighted_pos += p.pos_m * p.weight;
        accum.weighted_vel += p.vel_m_s * p.weight;
        accum.weighted_energy_ev += p.kinetic_energy_ev * p.weight;
        accum.count++;
    }

    if (bins.empty()) {
        const std::size_t removed = particles.size();
        particles.clear();
        return removed;
    }

    double total_electron_weight = 0.0;
    for (const auto& item : bins) {
        const CoalesceAccum& accum = item.second;
        if (accum.exemplar.species == Species::Electron &&
            is_finite(accum.weight) &&
            accum.weight > 0.0) {
            total_electron_weight += accum.weight;
        }
    }
    const double electron_budget_weight = total_electron_weight > 0.0
        ? total_electron_weight / static_cast<double>(std::max<std::size_t>(1u, limit / 2u))
        : 0.0;
    const double electron_weight_limit = std::max(
        coalesced_electron_weight_limit_, electron_budget_weight);

    std::vector<Particle> merged;
    merged.reserve(std::min(particles.size(), limit));
    for (const auto& item : bins) {
        const CoalesceAccum& accum = item.second;
        if (!is_finite(accum.weight) || accum.weight <= 0.0) {
            continue;
        }

        Particle p = accum.exemplar;
        p.weight = accum.weight;
        p.pos_m = accum.weighted_pos / accum.weight;

        if (p.species == Species::NeutralKr) {
            p.vel_m_s = {};
            p.proper_vel_m_s = {};
            p.kinetic_energy_ev = 0.0;
        } else {
            const double mean_energy_ev = accum.weighted_energy_ev / accum.weight;
            p.vel_m_s = velocity_from_energy_along(
                accum.weighted_vel, mean_energy_ev, mass_for_species(p.species));
            p.proper_vel_m_s = proper_from_velocity(p.vel_m_s);
            p.kinetic_energy_ev = demoexcimer::kinetic_energy_ev(p);
        }

        apply_boundaries(p);

        std::size_t copies = 1;
        if (p.species == Species::Electron &&
            is_finite(electron_weight_limit) &&
            electron_weight_limit > 0.0 &&
            accum.weight > electron_weight_limit) {
            copies = static_cast<std::size_t>(
                std::ceil(accum.weight / electron_weight_limit));
            copies = std::max<std::size_t>(1u, copies);
        }

        if (copies == 1u) {
            merged.push_back(p);
        } else {
            const double split_weight = accum.weight / static_cast<double>(copies);
            p.weight = split_weight;
            for (std::size_t i = 0; i < copies; ++i) {
                merged.push_back(p);
            }
        }
    }

    const std::size_t old_size = particles.size();
    particles.swap(merged);
    return old_size > particles.size() ? old_size - particles.size() : 0u;
}

void Simulation::sanitize_physical_params() {
    if (params.polarization < 0 || params.polarization > 2) {
        params.polarization = 0;
    }
    if (params.boundary_mode < 0 || params.boundary_mode > 1) {
        params.boundary_mode = 0;
    }
    if (params.plot_mode < 0 || params.plot_mode > 6) {
        params.plot_mode = 0;
    }
    if (params.ion_density_stop_mode < 0 || params.ion_density_stop_mode > 4) {
        params.ion_density_stop_mode = 0;
    }
    params.boundary_bounce = nonnegative_or_default(params.boundary_bounce, 0.85);

    plasma_params.seed_particle_count =
        std::clamp(plasma_params.seed_particle_count, 1, kMaxSeedParticleCount);
    plasma_params.dt_s = positive_or_default(plasma_params.dt_s, 2.0e-13);
    plasma_params.domain_width_um = positive_or_default(plasma_params.domain_width_um, 1.0);
    plasma_params.domain_height_um = positive_or_default(plasma_params.domain_height_um, 1.0);
    plasma_params.slab_thickness_um = positive_or_default(plasma_params.slab_thickness_um, 1.0);
    plasma_params.pressure_pa = positive_or_default(plasma_params.pressure_pa, 101325.0);
    plasma_params.gas_temperature_k = positive_or_default(plasma_params.gas_temperature_k, 300.0);
    plasma_params.seed_electron_temperature_ev = positive_or_default(
        plasma_params.seed_electron_temperature_ev, 2.5);
    plasma_params.superparticle_weight = positive_or_default(plasma_params.superparticle_weight, 1.0);
    plasma_params.microwave_frequency_hz = nonnegative_or_default(
        plasma_params.microwave_frequency_hz, 2.45e9);
    plasma_params.microwave_e0_v_m = nonnegative_or_default(plasma_params.microwave_e0_v_m, 2.5e6);
    clamp_grid_params(plasma_params.grid_cols, plasma_params.grid_rows);
    plasma_params.poisson_iterations = std::max(1, plasma_params.poisson_iterations);
    plasma_params.poisson_sor_omega = clamp_value(plasma_params.poisson_sor_omega, 1.0, 1.95);
    plasma_params.hdf5_capture_window_s = positive_or_default(
        plasma_params.hdf5_capture_window_s, 5.0e-12);
    plasma_params.hdf5_sample_interval_s = positive_or_default(
        plasma_params.hdf5_sample_interval_s, 5.0e-14);
    sanitize_drive_params(params, plasma_params);
    fields_.configure(params, plasma_params);
}

void Simulation::resize_world(int w, int h) {
    world_w = std::max(1, w);
    world_h = std::max(1, h);
    apply_boundaries_to_all_particles();
}

Vec3 Simulation::random_unit_vector(std::mt19937& rng) const {
    std::uniform_real_distribution<double> uniform{0.0, 1.0};
    const double z = 2.0 * uniform(rng) - 1.0;
    const double theta = 2.0 * PI * uniform(rng);
    const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
    return {r * std::cos(theta), r * std::sin(theta), z};
}

Vec3 Simulation::velocity_from_energy_ev(double energy_ev, double mass_kg, std::mt19937& rng) const {
    energy_ev = std::max(0.0, energy_ev);
    const double speed = std::sqrt(2.0 * energy_ev * ELEMENTARY_CHARGE / mass_kg);
    return random_unit_vector(rng) * std::min(speed, 0.999999 * PHYSICAL_C);
}

double Simulation::sample_maxwellian_energy_ev(double mean_energy_ev, std::mt19937& rng) const {
    mean_energy_ev = positive_or_default(mean_energy_ev, 2.5);
    std::gamma_distribution<double> distribution{1.5, mean_energy_ev / 1.5};
    return std::max(0.01, distribution(rng));
}

Vec3 Simulation::neutral_thermal_velocity(double mass_kg, std::mt19937& rng) const {
    const double sigma = std::sqrt(BOLTZMANN * plasma_params.gas_temperature_k / mass_kg);
    std::normal_distribution<double> normal{0.0, sigma};
    return {normal(rng), normal(rng), normal(rng)};
}

void Simulation::reset() {
    sanitize_physical_params();

    particles = std::vector<Particle>{};
    history = std::vector<HistorySample>{};
    time = 0.0;
    last_ionization_events = 0;
    last_ionization_events_by_channel = {};
    cumulative_ionization_by_channel = {};
    last_ionized_weight_by_channel = {};
    cumulative_ionized_weight_by_channel = {};
    last_ionized_weight = 0.0;
    last_absorbed_power_density_w_m3 = 0.0;
    last_invalid_species_normalizations_ = 0;
    last_nonfinite_particle_normalizations_ = 0;
    last_particle_coalescence_count_ = 0;
    initial_particle_count_ = 0;
    coalesced_electron_weight_limit_ = 1.0;

    const int seed_count = std::max(1, plasma_params.seed_particle_count);

    rng_.seed(0x5eed1234u);
    std::mt19937& rng = rng_;
    std::uniform_real_distribution<double> x_dist{0.0, width_m()};
    std::uniform_real_distribution<double> y_dist{0.0, height_m()};

    // Initial neutral gas inventory from ideal gas: N = p*V / (k_B * T).
    const double V = volume_m3();
    const double requested_neutral_gas_atoms =
        plasma_params.pressure_pa * V / (BOLTZMANN * plasma_params.gas_temperature_k);

    // Reconcile superparticle weight with the requested initial seed ion density.
    // seed_ions_real = seed_ion_density_cm3 * 1e6 (-> m^-3) * V
    // Each species gets `seed_count` superparticles. We choose
    //   superparticle_weight = max(user_weight, seed_ions_real / seed_count).
    // The user-set superparticle_weight is treated as a lower bound — if the
    // user requested a higher density that can't fit in `seed_count` macros
    // we raise the weight automatically.
    const double seed_ions_real = std::max(0.0,
        plasma_params.seed_ion_density_cm3 * 1.0e6 * V);
    const double weight_from_density =
        seed_count > 0 ? seed_ions_real / static_cast<double>(seed_count) : 0.0;
    const double weight = std::max(plasma_params.superparticle_weight, weight_from_density);
    coalesced_electron_weight_limit_ = std::max(1.0, 2048.0 * weight);
    const double seeded_ions = static_cast<double>(seed_count) * weight;
    const double n_kr_total = std::max(requested_neutral_gas_atoms, seeded_ions);
    const double neutral_atoms = std::max(0.0, n_kr_total - seeded_ions);
    const std::size_t neutral_macro_count =
        neutral_atoms > 0.0 ? static_cast<std::size_t>(seed_count) : 0u;
    const double neutral_weight = neutral_macro_count > 0
        ? neutral_atoms / static_cast<double>(neutral_macro_count)
        : 0.0;

    particles.reserve(checked_particle_reserve(
        static_cast<std::size_t>(seed_count), neutral_macro_count));

    auto spawn_electron = [&](const Vec2& pos) {
        Particle p;
        p.species = Species::Electron;
        p.pos_m = pos;
        p.weight = weight;
        const double energy_ev = sample_maxwellian_energy_ev(
            plasma_params.seed_electron_temperature_ev, rng);
        p.vel_m_s = velocity_from_energy_ev(energy_ev, ELECTRON_MASS, rng);
        p.proper_vel_m_s = proper_from_velocity(p.vel_m_s);
        p.kinetic_energy_ev = demoexcimer::kinetic_energy_ev(p);
        particles.push_back(p);
    };
    auto spawn_kr_ion = [&](const Vec2& pos) {
        Particle p;
        p.species = Species::KrIon1;
        p.pos_m = pos;
        p.weight = weight;
        p.vel_m_s = neutral_thermal_velocity(KRYPTON_ION_MASS, rng);
        p.proper_vel_m_s = proper_from_velocity(p.vel_m_s);
        p.kinetic_energy_ev = demoexcimer::kinetic_energy_ev(p);
        particles.push_back(p);
    };
    auto spawn_neutral_kr = [&](const Vec2& pos) {
        Particle p;
        p.species = Species::NeutralKr;
        p.pos_m = pos;
        p.weight = neutral_weight;
        p.vel_m_s = {};
        p.proper_vel_m_s = {};
        p.kinetic_energy_ev = 0.0;
        particles.push_back(p);
    };
    for (int i = 0; i < seed_count; ++i) {
        const Vec2 pos{x_dist(rng), y_dist(rng)};
        spawn_electron(pos);
        spawn_kr_ion(pos);
    }
    for (std::size_t i = 0; i < neutral_macro_count; ++i) {
        spawn_neutral_kr({x_dist(rng), y_dist(rng)});
    }
    initial_particle_count_ = particles.size();

    n_kr_neutral = neutral_atoms;
    n_kr_neutral_initial = neutral_atoms;
    for (int cs = 0; cs < kKryptonChargeStateCount; ++cs) {
        initial_krypton_charge_weights_[static_cast<std::size_t>(cs)] =
            krypton_weight_for_charge_state(cs);
    }

    grid.configure(plasma_params.grid_cols, plasma_params.grid_rows,
                   width_m(), height_m(), thickness_m());

    if (!backend_) backend_ = make_backend(backend_kind_);
    backend_->bind(particles, grid);
    backend_->sync_to_device();

    compute_fields();
    compute_diagnostics();
    record_history();
}

Vec3 Simulation::microwave_field_at(const Vec2& pos_m, double t_s) const {
    return fields_.electric_drive_at(pos_m, t_s);
}

void Simulation::compute_fields() {
    last_invalid_species_normalizations_ += normalize_invalid_species();
    last_nonfinite_particle_normalizations_ += normalize_nonfinite_particles();

    grid.configure(plasma_params.grid_cols, plasma_params.grid_rows,
                   width_m(), height_m(), thickness_m());
    grid.set_field_periodic(torus_boundaries_enabled());
    fields_.configure(params, plasma_params);
    fields_.sync_grids_with(grid);
    if (plasma_params.state_network_enabled) {
        state_network_.configure(plasma_params, grid);
    }
    const double n0 = plasma_params.pressure_pa / (BOLTZMANN * plasma_params.gas_temperature_k);
    fields_.neutral_field_mut().fill_uniform(n0);
    fields_.neutral_field_mut().deposit_from_macros(particles, torus_boundaries_enabled());
    if (backend_) backend_->bind(particles, grid);

    const bool periodic = torus_boundaries_enabled();
    PoissonGrid::ElectrodeConfig electrodes{};
    electrodes.enabled = params.electrode_bc_enabled && !periodic;
    electrodes.left_col = params.electrode_left_col;
    electrodes.right_col = params.electrode_right_col;
    electrodes.left_phi_v = params.electrode_left_phi_v;
    electrodes.right_phi_v = params.electrode_right_phi_v;
    if (backend_kind_ == BackendKind::Metal && !electrodes.enabled) {
        backend_->sync_to_device(HostDirty::Particles);
        diagnostics.poisson_delta_v = backend_->run_field_pipeline(
            periodic,
            plasma_params.poisson_iterations,
            plasma_params.poisson_sor_omega);
        diagnostics.deposit_saturated_cells = backend_->deposit_saturated_cells();
        backend_->sync_from_device(HostDirty::GridFields);
    } else {
        backend_->sync_to_device();
        backend_->deposit_charge_cic();
        diagnostics.poisson_delta_v = grid.solve_potential(
            periodic,
            plasma_params.poisson_iterations,
            plasma_params.poisson_sor_omega,
            electrodes);
        backend_->compute_e_field(periodic);
        if (backend_kind_ == BackendKind::Metal) {
            backend_->mark_host_dirty(HostDirty::GridFields);
            backend_->sync_to_device(HostDirty::GridFields);
        }
        backend_->sync_from_device();
    }
}

Vec3 Simulation::total_electric_field_at(const Particle& p, double t_s) const {
    return fields_.total_electric_at(grid, p.pos_m, t_s);
}

void Simulation::step() {
    sanitize_physical_params();
    compute_fields();

    const double dt_s = plasma_params.dt_s;
    const double field_time = time + 0.5 * dt_s;

    const double absorbed_power_w = backend_->gather_and_push(field_time, fields_, dt_s);
    fields_.apply_electron_beam_heating(particles, dt_s);
    last_absorbed_power_density_w_m3 = absorbed_power_w / volume_m3();

    const bool neutral_grid_varies = fields_.neutral_field().has_spatial_variation();
    const bool use_gpu_mcc = backend_kind_ == BackendKind::Metal && plasma_params.metal_gpu_mcc &&
        !neutral_grid_varies;
    if (backend_kind_ == BackendKind::Metal) {
        backend_->apply_boundaries(
            params.boundary_mode,
            params.boundary_bounce,
            width_m(),
            height_m());
    } else {
        backend_->sync_from_device();
        apply_boundaries_to_all_particles();
    }

    last_invalid_species_normalizations_ += normalize_invalid_species();
    last_nonfinite_particle_normalizations_ += normalize_nonfinite_particles();

    if (use_gpu_mcc) {
        MccGpuParams mcc_params{};
        mcc_params.dt_s = dt_s;
        mcc_params.neutral_density_m3 = neutral_background().density_m3;
        mcc_params.volume_m3 = volume_m3();
        mcc_params.seed_electron_temperature_ev = plasma_params.seed_electron_temperature_ev;
        mcc_params.coalesced_electron_weight_limit = coalesced_electron_weight_limit_;
        mcc_params.rng_seed = 0x5eed1234u;
        mcc_params.step_index = static_cast<std::uint32_t>(time / std::max(dt_s, 1.0e-30));
        MccGpuStats mcc_stats{};
        if (backend_->perform_mcc(mcc_params, mcc_stats)) {
            last_ionization_events = mcc_stats.ionization_events;
            diagnostics.deposit_saturated_cells = mcc_stats.deposit_saturated_cells;
            backend_->mark_host_dirty(HostDirty::Particles);
        } else {
            backend_->sync_from_device(HostDirty::Particles);
            perform_mcc(dt_s);
            backend_->mark_host_dirty(HostDirty::Particles);
        }
    } else {
        if (backend_kind_ == BackendKind::Metal) {
            backend_->sync_from_device(HostDirty::Particles);
        } else {
            backend_->sync_from_device();
        }
        perform_mcc(dt_s);
        backend_->mark_host_dirty(HostDirty::Particles);
    }

    last_particle_coalescence_count_ += coalesce_particles_if_needed();

    if (plasma_params.state_network_enabled) {
        ElectronRateContext ctx{};
        ctx.n_e_m3.assign(
            static_cast<std::size_t>(grid.cols) * static_cast<std::size_t>(grid.rows), 0.0);
        const double cell_vol = grid.node_volume();
        for (const auto& p : particles) {
            if (p.species != Species::Electron || p.weight <= 0.0) {
                continue;
            }
            const double gx = clamp_value(p.pos_m.x / grid.dx(), 0.0,
                static_cast<double>(grid.cols - 1));
            const double gy = clamp_value(p.pos_m.y / grid.dy(), 0.0,
                static_cast<double>(grid.rows - 1));
            const int ix = std::min(grid.cols - 1, std::max(0, static_cast<int>(gx)));
            const int iy = std::min(grid.rows - 1, std::max(0, static_cast<int>(gy)));
            const std::size_t idx = grid.index(ix, iy);
            if (cell_vol > 0.0) {
                ctx.n_e_m3[idx] += p.weight / cell_vol;
            }
        }
        double electron_weight = 0.0;
        double weighted_energy = 0.0;
        for (const auto& p : particles) {
            if (p.species != Species::Electron || p.weight <= 0.0) {
                continue;
            }
            electron_weight += p.weight;
            weighted_energy += p.weight * p.kinetic_energy_ev;
        }
        ctx.mean_energy_ev =
            electron_weight > 0.0 ? weighted_energy / electron_weight : 0.0;
        state_network_.advance(dt_s, ctx);
    }

    time += dt_s;
    compute_fields();
    compute_diagnostics();
    record_history();

    const double stop_threshold = ion_density_stop_threshold_cm3(params.ion_density_stop_mode);
    if (stop_threshold > 0.0 && diagnostics.ion_density_cm3 >= stop_threshold) {
        params.running = false;
    }
}

void Simulation::perform_mcc(double dt_s) {
    last_invalid_species_normalizations_ += normalize_invalid_species();
    last_nonfinite_particle_normalizations_ += normalize_nonfinite_particles();
    last_ionization_events = 0;
    last_ionization_events_by_channel = {};
    last_ionized_weight_by_channel = {};
    last_ionized_weight = 0.0;
    n_kr_neutral = krypton_weight_for_charge_state(0);

    const CrossSectionTable elastic = kr_elastic_table();
    const CrossSectionTable excitation = kr_excitation_table();
    const CrossSectionTable ionization = kr_ionization_table();
    std::mt19937& rng = rng_;
    std::uniform_real_distribution<double> uniform{0.0, 1.0};
    const std::size_t original_count = particles.size();
    const double inv_volume = 1.0 / volume_m3();

    std::array<double, kKryptonChargeStateCount> krypton_weights{};
    for (const auto& particle : particles) {
        const int charge_state = charge_state_for_species(particle.species);
        if (charge_state >= 0 &&
            charge_state <= kKryptonMaxChargeState &&
            is_finite(particle.weight) &&
            particle.weight > 0.0) {
            krypton_weights[static_cast<std::size_t>(charge_state)] += particle.weight;
        }
    }

    const bool periodic = torus_boundaries_enabled();
    std::vector<std::array<double, kKryptonChargeStateCount>> cell_krypton_weights;
    deposit_krypton_weights_per_cell(grid, particles, periodic, cell_krypton_weights);
    const double cell_vol = std::max(grid.node_volume(), 1.0e-30);

    for (std::size_t i = 0; i < original_count; ++i) {
        Particle& p = particles[i];
        if (!is_finite(p.weight) || p.weight <= 0.0) {
            continue;
        }

        // Charged Kr ions see ion-neutral momentum-transfer drag. Neutral Kr
        // macro-particles are stationary MCC targets and are not field-pushed.
        if (is_charged_krypton_ion(p.species)) {
            const double local_n0 = fields_.neutral_field().sample_at(p.pos_m);
            const double drag_n = local_n0 > 0.0 ? local_n0 : krypton_weights[0] * inv_volume;
            apply_ion_neutral_drag(p, drag_n, dt_s, rng);
            continue;
        }
        if (p.species == Species::NeutralKr) {
            continue;
        }

        p.kinetic_energy_ev = demoexcimer::kinetic_energy_ev(p);
        if (!is_finite(p.kinetic_energy_ev)) {
            last_nonfinite_particle_normalizations_ += normalize_nonfinite_particles();
            continue;
        }
        const double elastic_xs = elastic.sample(p.kinetic_energy_ev);
        const double excitation_xs = excitation.sample(p.kinetic_energy_ev);
        const double speed = std::sqrt(length2(p.vel_m_s));
        if (!is_finite(speed)) {
            last_nonfinite_particle_normalizations_ += normalize_nonfinite_particles();
            continue;
        }
        const double local_n0 = fields_.neutral_field().sample_at(p.pos_m);
        const double neutral_density_m3 =
            local_n0 > 0.0 ? local_n0 : krypton_weights[0] * inv_volume;
        const double elastic_rate = neutral_density_m3 * elastic_xs * speed;
        const double excitation_rate = neutral_density_m3 * excitation_xs * speed;

        int ix = 0;
        int iy = 0;
        particle_cell_index(grid, p.pos_m, ix, iy);
        const std::size_t e_cell = grid.index(ix, iy);

        std::array<double, kIonizationChannelCount> ionization_rates{};
        double ionization_rate = 0.0;
        for (int charge_state = 0; charge_state < kKryptonMaxChargeState; ++charge_state) {
            const Species target_species = species_from_krypton_charge_state(charge_state);
            const double threshold_ev = ionization_threshold_ev_for_species(target_species);
            const double xs = shifted_ionization_cross_section(
                ionization, p.kinetic_energy_ev, threshold_ev);
            double local_weight = cell_krypton_weights[e_cell][static_cast<std::size_t>(charge_state)];
            if (local_weight <= 0.0) {
                local_weight = cell_krypton_weight_near(
                    grid, cell_krypton_weights, ix, iy, charge_state);
            }
            const double density =
                local_weight > 0.0 ? local_weight / cell_vol : krypton_weights[static_cast<std::size_t>(charge_state)] * inv_volume;
            const double rate = density * xs * speed;
            ionization_rates[static_cast<std::size_t>(charge_state)] = rate;
            ionization_rate += rate;
        }

        const double total_rate = elastic_rate + excitation_rate + ionization_rate;

        if (total_rate <= 0.0) {
            continue;
        }

        const double probability = 1.0 - std::exp(-total_rate * dt_s);
        if (uniform(rng) >= clamp_value(probability, 0.0, 0.95)) {
            continue;
        }

        double selector = uniform(rng) * total_rate;
        if (selector < elastic_rate) {
            scatter_electron_isotropic(p, p.kinetic_energy_ev, rng);
        } else if (selector < elastic_rate + excitation_rate) {
            const double remaining = std::max(0.02, p.kinetic_energy_ev - KR_EXCITATION_EV);
            scatter_electron_isotropic(p, remaining, rng);
            if (plasma_params.state_network_enabled) {
                const double gx = clamp_value(p.pos_m.x / grid.dx(), 0.0,
                    static_cast<double>(grid.cols - 1));
                const double gy = clamp_value(p.pos_m.y / grid.dy(), 0.0,
                    static_cast<double>(grid.rows - 1));
                const int ix = std::min(grid.cols - 1, std::max(0, static_cast<int>(gx)));
                const int iy = std::min(grid.rows - 1, std::max(0, static_cast<int>(gy)));
                const std::size_t cell = grid.index(ix, iy);
                const double cell_vol = std::max(grid.node_volume(), 1.0e-30);
                state_network_.add_source(
                    StateId::Kr1_metastable,
                    cell,
                    p.weight / cell_vol / std::max(dt_s, 1.0e-30));
            }
        } else {
            selector -= elastic_rate + excitation_rate;
            for (int charge_state = 0; charge_state < kKryptonMaxChargeState; ++charge_state) {
                const double rate = ionization_rates[static_cast<std::size_t>(charge_state)];
                if (selector > rate) {
                    selector -= rate;
                    continue;
                }

                const Species target_species = species_from_krypton_charge_state(charge_state);
                const double local_target_weight = cell_krypton_weight_near(
                    grid, cell_krypton_weights, ix, iy, charge_state);
                Particle* target = select_weighted_species_target_near(
                    particles,
                    target_species,
                    ix,
                    iy,
                    grid,
                    local_target_weight > 0.0
                        ? local_target_weight
                        : krypton_weights[static_cast<std::size_t>(charge_state)],
                    rng);
                if (!target) {
                    break;
                }

                const double event_weight = ionize_krypton(p, *target, rng);
                if (event_weight <= 0.0) {
                    break;
                }
                double& source_weight = krypton_weights[static_cast<std::size_t>(charge_state)];
                source_weight = std::max(0.0, source_weight - event_weight);
                krypton_weights[static_cast<std::size_t>(charge_state + 1)] += event_weight;
                n_kr_neutral = krypton_weights[0];

                int tx = 0;
                int ty = 0;
                particle_cell_index(grid, target->pos_m, tx, ty);
                const std::size_t t_cell = grid.index(tx, ty);
                auto& src_cell = cell_krypton_weights[t_cell][static_cast<std::size_t>(charge_state)];
                src_cell = std::max(0.0, src_cell - event_weight);
                cell_krypton_weights[t_cell][static_cast<std::size_t>(charge_state + 1)] += event_weight;
                break;
            }
        }
    }
}

void Simulation::scatter_electron_isotropic(Particle& p, double energy_ev, std::mt19937& rng) {
    p.vel_m_s = velocity_from_energy_ev(energy_ev, ELECTRON_MASS, rng);
    p.proper_vel_m_s = proper_from_velocity(p.vel_m_s);
    p.kinetic_energy_ev = demoexcimer::kinetic_energy_ev(p);
}

double Simulation::ionize_krypton(Particle& primary, Particle& target, std::mt19937& rng) {
    const int charge_state = charge_state_for_species(target.species);
    if (charge_state < 0 || charge_state >= kKryptonMaxChargeState) {
        return 0.0;
    }

    const double threshold_ev = ionization_threshold_ev_for_species(target.species);
    if (primary.kinetic_energy_ev <= threshold_ev) {
        return 0.0;
    }

    if (!is_finite(primary.weight) || !is_finite(target.weight) ||
        primary.weight <= 0.0 || target.weight <= 0.0) {
        return 0.0;
    }

    const double event_weight = std::min(primary.weight, target.weight);
    if (!is_finite(event_weight) || event_weight <= 0.0) {
        return 0.0;
    }

    const Vec2 event_pos = primary.pos_m;
    const double excess_ev = std::max(0.02, primary.kinetic_energy_ev - threshold_ev);
    const double secondary_cap = std::min(
        0.70 * excess_ev,
        3.0 * plasma_params.seed_electron_temperature_ev);
    std::uniform_real_distribution<double> split{0.02, std::max(0.03, secondary_cap)};
    const double secondary_energy_ev = std::min(excess_ev - 0.01, split(rng));
    const double primary_energy_ev = std::max(0.01, excess_ev - secondary_energy_ev);

    auto set_primary_outgoing_energy = [&](Particle& p) {
        p.vel_m_s = velocity_from_energy_ev(primary_energy_ev, ELECTRON_MASS, rng);
        p.proper_vel_m_s = proper_from_velocity(p.vel_m_s);
        p.kinetic_energy_ev = demoexcimer::kinetic_energy_ev(p);
    };

    std::vector<Particle> additions;
    additions.reserve(3);

    if (primary.weight > event_weight) {
        Particle collided_primary = primary;
        collided_primary.weight = event_weight;
        set_primary_outgoing_energy(collided_primary);
        primary.weight -= event_weight;
        additions.push_back(collided_primary);
    } else {
        set_primary_outgoing_energy(primary);
    }

    Particle secondary;
    secondary.species = Species::Electron;
    secondary.pos_m = event_pos;
    secondary.weight = event_weight;
    secondary.vel_m_s = velocity_from_energy_ev(secondary_energy_ev, ELECTRON_MASS, rng);
    secondary.proper_vel_m_s = proper_from_velocity(secondary.vel_m_s);
    secondary.kinetic_energy_ev = demoexcimer::kinetic_energy_ev(secondary);

    Particle ionized_target = target;
    ionized_target.species = next_ionized_species(target.species);
    ionized_target.pos_m = event_pos;
    ionized_target.weight = event_weight;
    if (ionized_target.species == Species::KrIon1) {
        ionized_target.vel_m_s = neutral_thermal_velocity(KRYPTON_ION_MASS, rng);
        ionized_target.proper_vel_m_s = proper_from_velocity(ionized_target.vel_m_s);
        ionized_target.kinetic_energy_ev = demoexcimer::kinetic_energy_ev(ionized_target);
    }

    if (target.weight > event_weight) {
        target.weight -= event_weight;
        additions.push_back(ionized_target);
    } else {
        target = ionized_target;
    }

    additions.push_back(secondary);

    for (const auto& added : additions) {
        particles.push_back(added);
    }

    last_ionization_events++;
    last_ionization_events_by_channel[static_cast<std::size_t>(charge_state)]++;
    cumulative_ionization_by_channel[static_cast<std::size_t>(charge_state)]++;
    last_ionized_weight += event_weight;
    last_ionized_weight_by_channel[static_cast<std::size_t>(charge_state)] += event_weight;
    cumulative_ionized_weight_by_channel[static_cast<std::size_t>(charge_state)] += event_weight;
    return event_weight;
}

void Simulation::apply_ion_neutral_drag(
    Particle& p, double neutral_density_m3, double dt_s, std::mt19937& rng) {
    const double speed = std::sqrt(length2(p.vel_m_s));
    const double sigma_m2 = 1.0e-18;
    const double nu = neutral_density_m3 * sigma_m2 * std::max(50.0, speed);
    const double damping = std::exp(-std::min(20.0, nu * dt_s));
    const Vec3 thermal = neutral_thermal_velocity(KRYPTON_ION_MASS, rng);
    p.vel_m_s = p.vel_m_s * damping + thermal * (1.0 - damping);
    p.proper_vel_m_s = proper_from_velocity(p.vel_m_s);
    p.kinetic_energy_ev = demoexcimer::kinetic_energy_ev(p);
}

void Simulation::kick_electrons(double amount_ev) {
    std::mt19937 rng{std::random_device{}()};

    for (auto& p : particles) {
        if (p.species != Species::Electron) {
            continue;
        }

        const double added = sample_maxwellian_energy_ev(std::max(0.01, amount_ev), rng);
        const double energy = demoexcimer::kinetic_energy_ev(p) + added;
        p.vel_m_s = velocity_from_energy_ev(energy, ELECTRON_MASS, rng);
        p.proper_vel_m_s = proper_from_velocity(p.vel_m_s);
        p.kinetic_energy_ev = demoexcimer::kinetic_energy_ev(p);
    }

    if (backend_) {
        backend_->mark_host_dirty(HostDirty::Particles);
    }
    compute_diagnostics();
}

void Simulation::compute_diagnostics() {
    if (backend_kind_ == BackendKind::Metal && backend_ &&
        !backend_->host_particles_dirty()) {
        backend_->sync_from_device(HostDirty::Particles);
    }
    last_invalid_species_normalizations_ += normalize_invalid_species();
    last_nonfinite_particle_normalizations_ += normalize_nonfinite_particles();

    const double poisson_delta_v = diagnostics.poisson_delta_v;
    const double fps = diagnostics.fps;
    diagnostics = {};
    diagnostics.fps = fps;
    diagnostics.invalid_species_count = last_invalid_species_normalizations_;
    diagnostics.nonfinite_particle_count = last_nonfinite_particle_normalizations_;
    diagnostics.particle_growth_count = particles.size() > initial_particle_count_
        ? particles.size() - initial_particle_count_
        : 0u;
    diagnostics.particle_coalescence_count = last_particle_coalescence_count_;
    diagnostics.ionization_rate_cm3_s =
        last_ionized_weight / volume_m3() * 1.0e-6 / plasma_params.dt_s;
    diagnostics.absorbed_power_density_w_m3 = last_absorbed_power_density_w_m3;
    diagnostics.last_ionization_events = last_ionization_events;
    diagnostics.last_ionization_events_by_channel = last_ionization_events_by_channel;
    diagnostics.cumulative_ionization_events_by_channel = cumulative_ionization_by_channel;
    diagnostics.last_ionized_weight_by_channel = last_ionized_weight_by_channel;
    diagnostics.cumulative_ionized_weight_by_channel = cumulative_ionized_weight_by_channel;
    diagnostics.poisson_delta_v = poisson_delta_v;

    std::vector<double> electron_energies;
    std::vector<double> ion_energies;
    electron_energies.reserve(particles.size());
    ion_energies.reserve(particles.size());

    for (auto& p : particles) {
        if (!is_finite(p.weight) || p.weight <= 0.0) {
            continue;
        }
        sync_velocity_from_proper(p);
        p.kinetic_energy_ev = demoexcimer::kinetic_energy_ev(p);
        if (!is_finite(p.kinetic_energy_ev)) {
            p.species = Species::NeutralKr;
            p.weight = 0.0;
            p.pos_m = {};
            p.vel_m_s = {};
            p.proper_vel_m_s = {};
            p.kinetic_energy_ev = 0.0;
            last_nonfinite_particle_normalizations_++;
            diagnostics.nonfinite_particle_count = last_nonfinite_particle_normalizations_;
            continue;
        }

        const int sidx = static_cast<int>(p.species);
        diagnostics.species.weighted[sidx] += p.weight;
        diagnostics.species.superparticle_count[sidx]++;

        if (p.species == Species::Electron) {
            electron_energies.push_back(p.kinetic_energy_ev);
            diagnostics.mean_electron_energy_ev += p.weight * p.kinetic_energy_ev;
            diagnostics.electron_energy_max_ev =
                std::max(diagnostics.electron_energy_max_ev, p.kinetic_energy_ev);
        } else if (is_charged_krypton_ion(p.species)) {
            ion_energies.push_back(p.kinetic_energy_ev);
        }
    }

    diagnostics.electron_weight = diagnostics.species[Species::Electron];
    diagnostics.neutral_count = diagnostics.species[Species::NeutralKr];
    n_kr_neutral = diagnostics.neutral_count;
    diagnostics.neutral_density_m3 = diagnostics.neutral_count / volume_m3();
    diagnostics.ion_weight =
        diagnostics.species[Species::KrIon1] +
        diagnostics.species[Species::KrIon2] +
        diagnostics.species[Species::KrIon3] +
        diagnostics.species[Species::KrIon4] +
        diagnostics.species[Species::KrIon5];
    diagnostics.total_krypton_weight = diagnostics.neutral_count + diagnostics.ion_weight;

    {
        auto expected = initial_krypton_charge_weights_;
        for (int channel = 0; channel < kIonizationChannelCount; ++channel) {
            const double converted =
                cumulative_ionized_weight_by_channel[static_cast<std::size_t>(channel)];
            expected[static_cast<std::size_t>(channel)] -= converted;
            expected[static_cast<std::size_t>(channel + 1)] += converted;
        }
        const std::array<double, kKryptonChargeStateCount> actual{
            diagnostics.species[Species::NeutralKr],
            diagnostics.species[Species::KrIon1],
            diagnostics.species[Species::KrIon2],
            diagnostics.species[Species::KrIon3],
            diagnostics.species[Species::KrIon4],
            diagnostics.species[Species::KrIon5],
        };
        double max_error = 0.0;
        for (std::size_t i = 0; i < actual.size(); ++i) {
            max_error = std::max(max_error, std::fabs(actual[i] - expected[i]));
        }
        diagnostics.krypton_charge_state_max_error = max_error;
    }

    const double inv_volume_cm3 = 1.0e-6 / volume_m3();
    diagnostics.electron_density_cm3 = diagnostics.electron_weight * inv_volume_cm3;
    diagnostics.ion_density_cm3 = diagnostics.ion_weight * inv_volume_cm3;

    if (diagnostics.electron_weight > 0.0) {
        diagnostics.mean_electron_energy_ev /= diagnostics.electron_weight;
        diagnostics.electron_temperature_ev = (2.0 / 3.0) * diagnostics.mean_electron_energy_ev;
    }
    diagnostics.omega_ce_hz = fields_.omega_ce_hz();
    diagnostics.r_larmor_m = fields_.r_larmor_m(diagnostics.mean_electron_energy_ev);
    if (diagnostics.omega_ce_hz > 0.0) {
        diagnostics.gyro_period_s = 1.0 / diagnostics.omega_ce_hz;
        diagnostics.dt_gyro_ratio = plasma_params.dt_s / diagnostics.gyro_period_s;
    }
    if (plasma_params.state_network_enabled) {
        diagnostics.gain_proxy_mean_m3 = state_network_.gain_proxy_mean();
    }

    diagnostics.electron_energy_distribution = make_distribution(std::move(electron_energies));
    diagnostics.ion_energy_distribution = make_distribution(std::move(ion_energies));

    if (!grid.rho_c_m3.empty()) {
        auto rho_minmax = std::minmax_element(grid.rho_c_m3.begin(), grid.rho_c_m3.end());
        diagnostics.charge_density_min_c_m3 = *rho_minmax.first;
        diagnostics.charge_density_max_c_m3 = *rho_minmax.second;
    }

    if (!grid.phi_v.empty()) {
        auto phi_minmax = std::minmax_element(grid.phi_v.begin(), grid.phi_v.end());
        diagnostics.potential_min_v = *phi_minmax.first;
        diagnostics.potential_max_v = *phi_minmax.second;
    }
}

AggregateSnapshot Simulation::collect_aggregate_snapshot() {
    compute_diagnostics();

    AggregateSnapshot snapshot;
    snapshot.time_s = time;
    snapshot.electron_density_cm3 = diagnostics.electron_density_cm3;
    snapshot.ion_density_cm3 = diagnostics.ion_density_cm3;
    snapshot.electron_count_weighted = diagnostics.electron_weight;
    snapshot.ion_count_weighted = diagnostics.ion_weight;
    snapshot.neutral_atom_energy_mean_ev =
        1.5 * BOLTZMANN * plasma_params.gas_temperature_k / ELEMENTARY_CHARGE;
    snapshot.ionization_rate_cm3_s = diagnostics.ionization_rate_cm3_s;
    snapshot.absorbed_power_density_w_m3 = diagnostics.absorbed_power_density_w_m3;
    snapshot.charge_density_min_c_m3 = diagnostics.charge_density_min_c_m3;
    snapshot.charge_density_max_c_m3 = diagnostics.charge_density_max_c_m3;
    snapshot.potential_min_v = diagnostics.potential_min_v;
    snapshot.potential_max_v = diagnostics.potential_max_v;

    double electron_energy_weighted_sum = 0.0;
    double ion_energy_weighted_sum = 0.0;
    bool saw_electron = false;
    bool saw_ion = false;

    for (auto& p : particles) {
        sync_velocity_from_proper(p);
        p.kinetic_energy_ev = demoexcimer::kinetic_energy_ev(p);

        if (p.species == Species::Electron) {
            snapshot.electron_superparticle_count += 1.0;
            electron_energy_weighted_sum += p.weight * p.kinetic_energy_ev;
            if (!saw_electron) {
                snapshot.electron_energy_min_ev = p.kinetic_energy_ev;
                snapshot.electron_energy_max_ev = p.kinetic_energy_ev;
                saw_electron = true;
            } else {
                snapshot.electron_energy_min_ev = std::min(
                    snapshot.electron_energy_min_ev, p.kinetic_energy_ev);
                snapshot.electron_energy_max_ev = std::max(
                    snapshot.electron_energy_max_ev, p.kinetic_energy_ev);
            }
        } else if (is_charged_krypton_ion(p.species)) {
            snapshot.ion_superparticle_count += 1.0;
            ion_energy_weighted_sum += p.weight * p.kinetic_energy_ev;
            if (!saw_ion) {
                snapshot.ion_energy_min_ev = p.kinetic_energy_ev;
                snapshot.ion_energy_max_ev = p.kinetic_energy_ev;
                saw_ion = true;
            } else {
                snapshot.ion_energy_min_ev = std::min(
                    snapshot.ion_energy_min_ev, p.kinetic_energy_ev);
                snapshot.ion_energy_max_ev = std::max(
                    snapshot.ion_energy_max_ev, p.kinetic_energy_ev);
            }
        }
    }

    if (snapshot.electron_count_weighted > 0.0) {
        snapshot.electron_energy_mean_ev =
            electron_energy_weighted_sum / snapshot.electron_count_weighted;
    }

    if (snapshot.ion_count_weighted > 0.0) {
        snapshot.ion_energy_mean_ev = ion_energy_weighted_sum / snapshot.ion_count_weighted;
    }

    snapshot.species_weighted = diagnostics.species.weighted;
    snapshot.neutral_count = diagnostics.neutral_count;
    snapshot.cumulative_ionization_q1 = cumulative_ionization_by_channel[0];
    snapshot.cumulative_ionization_q2 = cumulative_ionization_by_channel[1];
    snapshot.cumulative_ionization_q3 = cumulative_ionization_by_channel[2];
    snapshot.cumulative_ionization_q4 = cumulative_ionization_by_channel[3];
    snapshot.cumulative_ionization_q5 = cumulative_ionization_by_channel[4];
    return snapshot;
}

void Simulation::record_history() {
    HistorySample sample{};
    sample.time_s = time;
    sample.ion_density_cm3 = diagnostics.ion_density_cm3;
    sample.electron_temperature_ev = diagnostics.electron_temperature_ev;
    sample.ionization_rate_cm3_s = diagnostics.ionization_rate_cm3_s;
    sample.absorbed_power_density_w_m3 = diagnostics.absorbed_power_density_w_m3;
    sample.species_weighted = diagnostics.species.weighted;
    sample.neutral_count = diagnostics.neutral_count;
    history.push_back(sample);

    constexpr std::size_t max_history = 1200;
    if (history.size() > max_history) {
        history.erase(
            history.begin(),
            history.begin() + static_cast<std::ptrdiff_t>(history.size() - max_history));
    }
}

void Simulation::apply_boundaries(Particle& p) {
    if (torus_boundaries_enabled()) {
        p.pos_m.x = wrap_coordinate(p.pos_m.x, width_m());
        p.pos_m.y = wrap_coordinate(p.pos_m.y, height_m());
        return;
    }

    const double min_x = 0.0;
    const double min_y = 0.0;
    const double max_x = width_m();
    const double max_y = height_m();

    if (p.pos_m.x < min_x) {
        p.pos_m.x = min_x;
        p.proper_vel_m_s.x *= -params.boundary_bounce;
        sync_velocity_from_proper(p);
    }
    if (p.pos_m.x > max_x) {
        p.pos_m.x = max_x;
        p.proper_vel_m_s.x *= -params.boundary_bounce;
        sync_velocity_from_proper(p);
    }
    if (p.pos_m.y < min_y) {
        p.pos_m.y = min_y;
        p.proper_vel_m_s.y *= -params.boundary_bounce;
        sync_velocity_from_proper(p);
    }
    if (p.pos_m.y > max_y) {
        p.pos_m.y = max_y;
        p.proper_vel_m_s.y *= -params.boundary_bounce;
        sync_velocity_from_proper(p);
    }
}

void Simulation::apply_boundaries_to_all_particles() {
    for (auto& p : particles) {
        apply_boundaries(p);
    }
}

}  // namespace demoexcimer
