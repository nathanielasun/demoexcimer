#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "demoexcimer/core/species.h"

namespace demoexcimer {

struct HistogramBin {
    double low = 0.0;
    double high = 0.0;
    std::size_t count = 0;
};

struct DistributionStats {
    std::vector<double> samples;
    std::vector<HistogramBin> bins;
    double min = 0.0;
    double max = 0.0;
    double mean = 0.0;
    double stddev = 0.0;
};

DistributionStats make_distribution(std::vector<double> samples, std::size_t bin_count = 48);

// Per-species particle accounting. Indexed by static_cast<int>(Species).
// Counts are weighted (physical-particle equivalent); for raw superparticle
// counts use superparticle_count.
struct PerSpecies {
    std::array<double, kSpeciesCount> weighted{};        // Σ weight per species
    std::array<std::size_t, kSpeciesCount> superparticle_count{};

    double& operator[](Species s) { return weighted[static_cast<int>(s)]; }
    double  operator[](Species s) const { return weighted[static_cast<int>(s)]; }
};

struct Diagnostics {
    double fps = 0.0;

    // Neutral Kr represented by NeutralKr macro-particles. `neutral_count` is
    // total Kr atoms (NOT a density); density_m3 is derived from domain volume.
    double neutral_count = 0.0;
    double neutral_density_m3 = 0.0;

    // Per-species particle counts (electron, neutral Kr, Kr+..Kr5+).
    PerSpecies species;
    std::size_t invalid_species_count = 0;
    std::size_t nonfinite_particle_count = 0;
    std::size_t particle_growth_count = 0;
    std::size_t particle_coalescence_count = 0;

    // Convenience aggregate derived from `species`.
    double electron_weight = 0.0;
    double ion_weight = 0.0;
    double total_krypton_weight = 0.0;
    // Max |actual - expected| per Kr charge state after cumulative ionization transfers.
    double krypton_charge_state_max_error = 0.0;
    double electron_density_cm3 = 0.0;
    double ion_density_cm3 = 0.0;

    double electron_temperature_ev = 0.0;
    double mean_electron_energy_ev = 0.0;
    double electron_energy_max_ev = 0.0;
    double ionization_rate_cm3_s = 0.0;
    double absorbed_power_density_w_m3 = 0.0;
    double omega_ce_hz = 0.0;
    double r_larmor_m = 0.0;
    double gyro_period_s = 0.0;
    double dt_gyro_ratio = 0.0;
    double gain_proxy_mean_m3 = 0.0;
    double charge_density_min_c_m3 = 0.0;
    double charge_density_max_c_m3 = 0.0;
    double potential_min_v = 0.0;
    double potential_max_v = 0.0;
    double poisson_delta_v = 0.0;
    std::size_t deposit_saturated_cells = 0;

    // Per-channel ionization counters (this step + cumulative).
    std::array<int, kIonizationChannelCount> last_ionization_events_by_channel{};
    std::array<long long, kIonizationChannelCount> cumulative_ionization_events_by_channel{};
    std::array<double, kIonizationChannelCount> last_ionized_weight_by_channel{};
    std::array<double, kIonizationChannelCount> cumulative_ionized_weight_by_channel{};
    int last_ionization_events = 0;  // sum across channels (back-compat alias)

    DistributionStats electron_energy_distribution;
    DistributionStats ion_energy_distribution;

    double charge_balance_error() const {
        // ne_w - Σ(q_i*N_Kr_i). Should be ~0 modulo
        // numerical roundoff for a strictly conservation-respecting model.
        return electron_weight
             - 1.0 * species[Species::KrIon1]
             - 2.0 * species[Species::KrIon2]
             - 3.0 * species[Species::KrIon3]
             - 4.0 * species[Species::KrIon4]
             - 5.0 * species[Species::KrIon5];
    }
};

struct HistorySample {
    double time_s = 0.0;
    double ion_density_cm3 = 0.0;
    double electron_temperature_ev = 0.0;
    double ionization_rate_cm3_s = 0.0;
    double absorbed_power_density_w_m3 = 0.0;
    // Per-species weighted counts.
    std::array<double, kSpeciesCount> species_weighted{};
    double neutral_count = 0.0;
};

struct AggregateSnapshot {
    double time_s = 0.0;
    double electron_density_cm3 = 0.0;
    double ion_density_cm3 = 0.0;
    double electron_count_weighted = 0.0;
    double ion_count_weighted = 0.0;
    double electron_superparticle_count = 0.0;
    double ion_superparticle_count = 0.0;
    double electron_energy_mean_ev = 0.0;
    double electron_energy_min_ev = 0.0;
    double electron_energy_max_ev = 0.0;
    double ion_energy_mean_ev = 0.0;
    double ion_energy_min_ev = 0.0;
    double ion_energy_max_ev = 0.0;
    double neutral_atom_energy_mean_ev = 0.0;
    double ionization_rate_cm3_s = 0.0;
    double absorbed_power_density_w_m3 = 0.0;
    double charge_density_min_c_m3 = 0.0;
    double charge_density_max_c_m3 = 0.0;
    double potential_min_v = 0.0;
    double potential_max_v = 0.0;

    // Per-species weighted counts and cumulative ionization counters.
    std::array<double, kSpeciesCount> species_weighted{};
    double neutral_count = 0.0;
    long long cumulative_ionization_q1 = 0;
    long long cumulative_ionization_q2 = 0;
    long long cumulative_ionization_q3 = 0;
    long long cumulative_ionization_q4 = 0;
    long long cumulative_ionization_q5 = 0;
};

struct Hdf5Progress {
    double captured_s = 0.0;
    double window_s = 0.0;
    long long steps_done = 0;
    long long estimated_total_steps = 0;
    double elapsed_wall_s = 0.0;
    double eta_wall_s = -1.0;
    std::size_t samples_written = 0;
};

}  // namespace demoexcimer
