#pragma once

#include <array>
#include <functional>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "demoexcimer/backend/backend.h"
#include "demoexcimer/diag/diagnostics.h"
#include "demoexcimer/core/math.h"
#include "demoexcimer/core/params.h"
#include "demoexcimer/core/particle.h"
#include "demoexcimer/chemistry/state_network.h"
#include "demoexcimer/fields/field_system.h"
#include "demoexcimer/fields/poisson_grid.h"
#include "demoexcimer/core/species.h"

namespace demoexcimer {

class Simulation {
public:
    Simulation(int width, int height);

    void reset();
    void resize_world(int w, int h);
    void step();
    void kick_electrons(double amount_ev);

    // Backend management. Hot-swap is safe between steps: host state is
    // authoritative; replacement backend rebinds and uploads.
    void set_backend(BackendKind kind);
    BackendKind backend_kind() const { return backend_kind_; }
    const char* backend_name() const { return backend_ ? backend_->name() : "none"; }

    void compute_fields();
    void compute_diagnostics();
    void apply_boundaries_to_all_particles();

    void sanitize_physical_params();

    bool torus_boundaries_enabled() const { return params.boundary_mode == 1; }

    double width_m() const;
    double height_m() const;
    double thickness_m() const;
    double volume_m3() const;

    NeutralKrBackground neutral_background() const;

    AggregateSnapshot collect_aggregate_snapshot();

    bool export_statistics_page(
        const std::string& html_path,
        const std::string& csv_path,
        std::string& error
    );

    bool export_hdf5_timeshots(
        const std::string& hdf5_path,
        double window_s,
        double sample_interval_s,
        std::string& error,
        const std::function<void(const Hdf5Progress&)>& progress_callback = {}
    );

    Vec3 microwave_field_at(const Vec2& pos_m, double t_s) const;
    Vec3 total_electric_field_at(const Particle& p, double t_s) const;
    FieldSystem& fields() { return fields_; }
    const FieldSystem& fields() const { return fields_; }

    // Public data — directly inspected by the renderer and UI callbacks.
    std::vector<Particle> particles;
    std::vector<HistorySample> history;
    SimParams params;
    PlasmaParams plasma_params;
    Diagnostics diagnostics;
    PoissonGrid grid;
    FieldSystem fields_;
    StateNetwork state_network_;
    double time = 0.0;

    // Last-step ionization counters (per channel: [0]=Kr->Kr+, ...,
    // [4]=Kr4+->Kr5+). last_ionization_events is the legacy total (sum).
    int last_ionization_events = 0;
    std::array<int, kIonizationChannelCount> last_ionization_events_by_channel{};
    std::array<long long, kIonizationChannelCount> cumulative_ionization_by_channel{};
    std::array<double, kIonizationChannelCount> last_ionized_weight_by_channel{};
    std::array<double, kIonizationChannelCount> cumulative_ionized_weight_by_channel{};
    double last_ionized_weight = 0.0;
    double last_absorbed_power_density_w_m3 = 0.0;

    // Cached neutral Kr count, derived from NeutralKr macro-particles. Kept for
    // UI/export compatibility; it is not an ionization source reservoir.
    double n_kr_neutral = 0.0;
    double n_kr_neutral_initial = 0.0;  // for diagnostics / conservation check
    std::array<double, kKryptonChargeStateCount> initial_krypton_charge_weights_{};

    int world_w = 800;
    int world_h = 600;

private:
    void apply_boundaries(Particle& p);
    void perform_mcc(double dt_s);
    void scatter_electron_isotropic(Particle& p, double energy_ev, std::mt19937& rng);
    double ionize_krypton(Particle& primary, Particle& target, std::mt19937& rng);
    void apply_ion_neutral_drag(Particle& p, double neutral_density_m3, double dt_s, std::mt19937& rng);
    std::size_t normalize_invalid_species();
    std::size_t normalize_nonfinite_particles();
    std::size_t coalesce_particles_if_needed();
    double krypton_weight_for_charge_state(int charge_state) const;
    void record_history();

    Vec3 random_unit_vector(std::mt19937& rng) const;
    Vec3 velocity_from_energy_ev(double energy_ev, double mass_kg, std::mt19937& rng) const;
    double sample_maxwellian_energy_ev(double mean_energy_ev, std::mt19937& rng) const;
    Vec3 neutral_thermal_velocity(double mass_kg, std::mt19937& rng) const;

    std::mt19937 rng_{0x5eed1234u};

    std::unique_ptr<Backend> backend_;
    BackendKind backend_kind_ = BackendKind::Cpu;
    std::size_t last_invalid_species_normalizations_ = 0;
    std::size_t last_nonfinite_particle_normalizations_ = 0;
    std::size_t last_particle_coalescence_count_ = 0;
    std::size_t initial_particle_count_ = 0;
    double coalesced_electron_weight_limit_ = 1.0;
};

}  // namespace demoexcimer
