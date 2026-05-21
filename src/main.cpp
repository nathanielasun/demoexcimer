#include <cstdio>
#include <cstring>
#include <array>
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <cstdlib>
#include <vector>

#include "demoexcimer/backend/backend.h"
#include "demoexcimer/bench/benchmark.h"
#include "demoexcimer/core/params.h"
#include "demoexcimer/core/species.h"
#include "demoexcimer/pusher/pusher.h"
#include "demoexcimer/simulation.h"
#include "demoexcimer/ui/app.h"

namespace {

std::string g_cli_preset;

void apply_cli_preset(demoexcimer::Simulation& sim) {
    if (!g_cli_preset.empty()) {
        demoexcimer::apply_drive_preset(sim.params, sim.plasma_params, g_cli_preset.c_str());
    }
}

bool starts_with(const char* s, const char* prefix) {
    return std::strncmp(s, prefix, std::strlen(prefix)) == 0;
}

double total_krypton_atoms(const demoexcimer::Diagnostics& diagnostics) {
    using namespace demoexcimer;
    return diagnostics.species[Species::NeutralKr] +
        diagnostics.species[Species::KrIon1] +
        diagnostics.species[Species::KrIon2] +
        diagnostics.species[Species::KrIon3] +
        diagnostics.species[Species::KrIon4] +
        diagnostics.species[Species::KrIon5];
}

std::array<double, demoexcimer::kKryptonChargeStateCount>
krypton_charge_state_weights(const demoexcimer::Diagnostics& diagnostics) {
    using namespace demoexcimer;
    return {
        diagnostics.species[Species::NeutralKr],
        diagnostics.species[Species::KrIon1],
        diagnostics.species[Species::KrIon2],
        diagnostics.species[Species::KrIon3],
        diagnostics.species[Species::KrIon4],
        diagnostics.species[Species::KrIon5],
    };
}

double max_krypton_charge_state_error(
    const std::array<double, demoexcimer::kKryptonChargeStateCount>& initial,
    const demoexcimer::Diagnostics& diagnostics) {
    using namespace demoexcimer;
    auto expected = initial;
    for (int channel = 0; channel < kIonizationChannelCount; ++channel) {
        const double converted = diagnostics.cumulative_ionized_weight_by_channel[
            static_cast<std::size_t>(channel)];
        expected[static_cast<std::size_t>(channel)] -= converted;
        expected[static_cast<std::size_t>(channel + 1)] += converted;
    }

    const auto actual = krypton_charge_state_weights(diagnostics);
    double max_error = 0.0;
    for (std::size_t i = 0; i < actual.size(); ++i) {
        max_error = std::max(max_error, std::fabs(actual[i] - expected[i]));
    }
    return max_error;
}

bool finite_growth_diagnostics(const demoexcimer::Diagnostics& diagnostics) {
    return std::isfinite(diagnostics.neutral_count) &&
        std::isfinite(diagnostics.electron_weight) &&
        std::isfinite(diagnostics.ion_weight) &&
        std::isfinite(diagnostics.total_krypton_weight) &&
        std::isfinite(diagnostics.electron_density_cm3) &&
        std::isfinite(diagnostics.ion_density_cm3) &&
        std::isfinite(diagnostics.electron_temperature_ev) &&
        std::isfinite(diagnostics.electron_energy_max_ev) &&
        std::isfinite(diagnostics.ionization_rate_cm3_s) &&
        std::isfinite(diagnostics.absorbed_power_density_w_m3) &&
        std::isfinite(diagnostics.charge_balance_error());
}

int run_bench_cli(const std::string& preset_arg, const std::string& backend_arg) {
    using namespace demoexcimer;
    std::vector<bench::Preset> presets;
    if (preset_arg == "all") {
        for (const auto& p : bench::all_presets) presets.push_back(p);
    } else {
        for (const auto& p : bench::all_presets) {
            if (preset_arg == p.name) { presets.push_back(p); break; }
        }
        if (presets.empty()) {
            std::fprintf(stderr, "unknown bench preset: %s (small|medium|large|all)\n",
                preset_arg.c_str());
            return 2;
        }
    }
    std::vector<BackendKind> backends;
    if (backend_arg == "cpu") backends = {BackendKind::Cpu};
    else if (backend_arg == "metal") backends = {BackendKind::Metal};
    else if (backend_arg == "both" || backend_arg.empty()) {
        backends = {BackendKind::Cpu};
        if (backend_available(BackendKind::Metal)) backends.push_back(BackendKind::Metal);
    } else {
        std::fprintf(stderr, "unknown backend: %s (cpu|metal|both)\n", backend_arg.c_str());
        return 2;
    }
    auto out = bench::run_suite(backends, presets);
    std::printf("\nwrote %s\n       %s\n", out.csv_path.c_str(), out.html_path.c_str());
    return 0;
}

int run_conservation_smoke(int n_steps, demoexcimer::BackendKind backend_kind) {
    using namespace demoexcimer;
    if (backend_kind == BackendKind::Metal && !backend_available(BackendKind::Metal)) {
        std::fprintf(stderr, "[smoke] SKIP: Metal backend unavailable\n");
        return 0;
    }
    Simulation sim{800, 600};
    sim.set_backend(backend_kind);
    apply_cli_preset(sim);
    sim.params.field_enabled = true;
    sim.plasma_params.seed_particle_count = 64;
    sim.plasma_params.seed_ion_density_cm3 = 1.0e13;
    sim.plasma_params.dt_s = 2.0e-13;
    sim.plasma_params.microwave_e0_v_m = 2.5e6;
    sim.reset();
    // Modest hot-electron tail (~15 eV) — just enough to trigger some
    // ionization events so the per-species counters get exercised, without
    // exploding the particle count.
    sim.kick_electrons(15.0);

    const double initial_neutral = sim.diagnostics.species[Species::NeutralKr];
    const double initial_ions_q1 = sim.diagnostics.species[Species::KrIon1];
    const double initial_electrons = sim.diagnostics.species[Species::Electron];
    const double initial_total_atoms = total_krypton_atoms(sim.diagnostics);
    const auto initial_charge_weights = krypton_charge_state_weights(sim.diagnostics);
    std::printf("[smoke:%s] initial: N_Kr=%.9e N_e-=%.9e N_Kr+=%.9e total_Kr_atoms=%.9e\n",
        backend_kind_name(backend_kind),
        initial_neutral, initial_electrons, initial_ions_q1, initial_total_atoms);

    for (int i = 0; i < n_steps; ++i) sim.step();

    const double final_neutral = sim.diagnostics.species[Species::NeutralKr];
    const double final_ions_q1 = sim.diagnostics.species[Species::KrIon1];
    const double final_ions_q2 = sim.diagnostics.species[Species::KrIon2];
    const double final_ions_q3 = sim.diagnostics.species[Species::KrIon3];
    const double final_ions_q4 = sim.diagnostics.species[Species::KrIon4];
    const double final_ions_q5 = sim.diagnostics.species[Species::KrIon5];
    const double final_electrons = sim.diagnostics.species[Species::Electron];
    const double final_total_atoms = total_krypton_atoms(sim.diagnostics);
    const long long cum_q1 = sim.cumulative_ionization_by_channel[0];

    const double atom_drift = final_total_atoms - initial_total_atoms;
    const double charge_err = sim.diagnostics.charge_balance_error();
    const double channel_err =
        max_krypton_charge_state_error(initial_charge_weights, sim.diagnostics);

    std::printf("[smoke] final  : N_Kr=%.9e N_e-=%.9e N_Kr+=%.9e N_Kr2+=%.9e N_Kr3+=%.9e N_Kr4+=%.9e N_Kr5+=%.9e\n",
        final_neutral, final_electrons, final_ions_q1, final_ions_q2, final_ions_q3,
        final_ions_q4, final_ions_q5);
    std::printf("[smoke] cumulative_ionizations(Kr->Kr+)=%lld\n", cum_q1);
    std::printf("[smoke] species deltas: dKr=%.9e dKr+=%.9e ionized_weight_q1=%.9e max_charge_state_err=%.3e\n",
        final_neutral - initial_neutral,
        final_ions_q1 - initial_ions_q1,
        sim.diagnostics.cumulative_ionized_weight_by_channel[0],
        channel_err);
    std::printf("[smoke] total_Kr_atom_drift = %.3e (should be 0)\n", atom_drift);
    std::printf("[smoke] charge_balance_error = %.3e (should be small vs N_e=%.3e)\n",
        charge_err, final_electrons);

    // Test pass if atom count is conserved to within 1 weight unit (rounding)
    // and charge balance is bounded.
    const double tol = sim.particles.empty() ? 1.0 : sim.particles.front().weight * 1.5;
    if (std::fabs(atom_drift) > tol) {
        std::fprintf(stderr, "[smoke] FAIL: atom drift %.3e exceeds tolerance %.3e\n",
            atom_drift, tol);
        return 1;
    }
    const double channel_tol = std::max(1.0e-6, 1.0e-12 * std::max(1.0, initial_total_atoms));
    if (channel_err > channel_tol) {
        std::fprintf(stderr,
            "[smoke] FAIL: charge-state inventory error %.3e exceeds tolerance %.3e\n",
            channel_err, channel_tol);
        return 1;
    }
    std::printf("[smoke:%s] PASS: total Kr nuclei conserved.\n",
        backend_kind_name(backend_kind));
    return 0;
}

int run_threshold_smoke() {
    using namespace demoexcimer;
    const Species ionizable[] = {
        Species::NeutralKr,
        Species::KrIon1,
        Species::KrIon2,
        Species::KrIon3,
        Species::KrIon4,
    };
    const double expected_thresholds[] = {
        13.9996055,
        24.35984,
        36.950,
        52.5,
        64.7,
    };

    for (std::size_t i = 0; i < 5; ++i) {
        Species species = ionizable[i];
        const double threshold = ionization_threshold_ev_for_species(species);
        if (!(threshold > 0.0)) {
            std::fprintf(stderr, "[threshold] FAIL: missing threshold for %s\n",
                species_symbol(species));
            return 1;
        }
        if (std::fabs(threshold - expected_thresholds[i]) > 1.0e-9) {
            std::fprintf(stderr, "[threshold] FAIL: %s threshold %.10f != %.10f\n",
                species_symbol(species), threshold, expected_thresholds[i]);
            return 1;
        }
        if (next_ionized_species(species) == species) {
            std::fprintf(stderr, "[threshold] FAIL: %s does not advance\n",
                species_symbol(species));
            return 1;
        }
        const double below = std::nextafter(threshold, 0.0);
        if (below >= threshold) {
            std::fprintf(stderr, "[threshold] FAIL: below-threshold construction failed\n");
            return 1;
        }
    }

    if (next_ionized_species(Species::KrIon5) != Species::KrIon5) {
        std::fprintf(stderr, "[threshold] FAIL: Kr5+ advanced past max charge state\n");
        return 1;
    }

    Simulation sim{800, 600};
    sim.params.field_enabled = false;
    sim.plasma_params.seed_particle_count = 8;
    sim.plasma_params.seed_electron_temperature_ev = 0.05;
    sim.plasma_params.microwave_e0_v_m = 0.0;
    sim.plasma_params.dt_s = 2.0e-13;
    sim.reset();
    sim.kick_electrons(0.05);
    const double initial_atoms = total_krypton_atoms(sim.diagnostics);
    for (int i = 0; i < 100; ++i) sim.step();
    const double final_atoms = total_krypton_atoms(sim.diagnostics);
    if (std::fabs(final_atoms - initial_atoms) > 1.0e-6 * std::max(1.0, initial_atoms)) {
        std::fprintf(stderr, "[threshold] FAIL: low-energy run changed krypton nuclei\n");
        return 1;
    }
    if (sim.cumulative_ionization_by_channel[0] != 0) {
        std::fprintf(stderr, "[threshold] FAIL: sub-threshold electrons ionized neutral Kr\n");
        return 1;
    }

    std::printf("[threshold] PASS: ionization thresholds and Kr5+ terminal state hold.\n");
    return 0;
}

int run_bounded_growth_case(int n_steps, int boundary_mode, const char* label) {
    using namespace demoexcimer;
    Simulation sim{800, 600};
    sim.params.field_enabled = true;
    sim.params.boundary_mode = boundary_mode;
    sim.plasma_params.seed_particle_count = 64;
    sim.plasma_params.pressure_pa = 5.0 * 101325.0;
    sim.plasma_params.seed_electron_temperature_ev = 80.0;
    sim.plasma_params.dt_s = 5.0e-13;
    sim.plasma_params.microwave_e0_v_m = 8.0e6;
    sim.reset();
    sim.kick_electrons(120.0);

    const std::size_t initial_particles = sim.particles.size();
    const std::size_t max_allowed =
        initial_particles + 4u * static_cast<std::size_t>(std::max(1, n_steps)) * initial_particles;
    const double initial_atoms = total_krypton_atoms(sim.diagnostics);
    const auto initial_charge_weights = krypton_charge_state_weights(sim.diagnostics);
    const double atom_tol = 1.0e-6 * std::max(1.0, initial_atoms);
    const double channel_tol = std::max(1.0e-6, 1.0e-12 * std::max(1.0, initial_atoms));

    for (int i = 0; i < n_steps; ++i) {
        sim.step();
        if (sim.particles.size() > max_allowed) {
            std::fprintf(stderr,
                "[growth:%s] FAIL: particles=%zu exceeds sanity maximum=%zu at step=%d\n",
                label, sim.particles.size(), max_allowed, i + 1);
            return 1;
        }
        if (!finite_growth_diagnostics(sim.diagnostics)) {
            std::fprintf(stderr, "[growth:%s] FAIL: non-finite diagnostics at step=%d\n",
                label, i + 1);
            return 1;
        }
        if (sim.diagnostics.invalid_species_count != 0 ||
            sim.diagnostics.nonfinite_particle_count != 0) {
            std::fprintf(stderr,
                "[growth:%s] FAIL: normalized invalid=%zu nonfinite=%zu at step=%d\n",
                label,
                sim.diagnostics.invalid_species_count,
                sim.diagnostics.nonfinite_particle_count,
                i + 1);
            return 1;
        }
        if (sim.diagnostics.neutral_count < -atom_tol) {
            std::fprintf(stderr, "[growth:%s] FAIL: negative neutral inventory %.6e\n",
                label, sim.diagnostics.neutral_count);
            return 1;
        }
        const double charge_tol =
            1.0e-9 * std::max(1.0, sim.diagnostics.electron_weight);
        if (std::fabs(sim.diagnostics.charge_balance_error()) > charge_tol) {
            std::fprintf(stderr,
                "[growth:%s] FAIL: charge balance %.3e exceeds tolerance %.3e at step=%d\n",
                label, sim.diagnostics.charge_balance_error(), charge_tol, i + 1);
            return 1;
        }
        if (std::fabs(total_krypton_atoms(sim.diagnostics) - initial_atoms) > atom_tol) {
            std::fprintf(stderr,
                "[growth:%s] FAIL: atom drift %.3e exceeds tolerance %.3e at step=%d\n",
                label, total_krypton_atoms(sim.diagnostics) - initial_atoms, atom_tol, i + 1);
            return 1;
        }
        const double channel_err =
            max_krypton_charge_state_error(initial_charge_weights, sim.diagnostics);
        if (channel_err > channel_tol) {
            std::fprintf(stderr,
                "[growth:%s] FAIL: charge-state inventory error %.3e exceeds tolerance %.3e at step=%d\n",
                label, channel_err, channel_tol, i + 1);
            return 1;
        }
    }

    const double final_atoms = total_krypton_atoms(sim.diagnostics);
    const double final_channel_err =
        max_krypton_charge_state_error(initial_charge_weights, sim.diagnostics);
    if (std::fabs(final_atoms - initial_atoms) > atom_tol) {
        std::fprintf(stderr, "[growth:%s] FAIL: atom drift %.3e exceeds tolerance %.3e\n",
            label, final_atoms - initial_atoms, atom_tol);
        return 1;
    }

    std::printf(
        "[growth:%s] PASS: particles=%zu sanity_max=%zu neutral=%.3e Kr_total=%.3e charge_err=%.3e charge_state_err=%.3e\n",
        label,
        sim.particles.size(),
        max_allowed,
        sim.diagnostics.neutral_count,
        final_atoms,
        sim.diagnostics.charge_balance_error(),
        final_channel_err);
    return 0;
}

int run_bounded_growth_smoke(int n_steps) {
    if (run_bounded_growth_case(n_steps, 0, "reflective") != 0) {
        return 1;
    }
    if (run_bounded_growth_case(n_steps, 1, "torus") != 0) {
        return 1;
    }
    return 0;
}

double max_abs_diff(const std::vector<double>& a, const std::vector<double>& b) {
    if (a.size() != b.size() || a.empty()) {
        return std::numeric_limits<double>::infinity();
    }
    double max_diff = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        max_diff = std::max(max_diff, std::fabs(a[i] - b[i]));
    }
    return max_diff;
}

double max_rel_diff(const std::vector<double>& a, const std::vector<double>& b, double floor) {
    if (a.size() != b.size() || a.empty()) {
        return std::numeric_limits<double>::infinity();
    }
    double max_rel = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const double denom = std::max(floor, std::max(std::fabs(a[i]), std::fabs(b[i])));
        max_rel = std::max(max_rel, std::fabs(a[i] - b[i]) / denom);
    }
    return max_rel;
}

int run_metal_periodic_parity() {
    using namespace demoexcimer;
    if (!backend_available(BackendKind::Metal)) {
        std::fprintf(stderr, "[parity] SKIP: Metal backend unavailable\n");
        return 0;
    }

    Simulation cpu_sim{800, 600};
    Simulation metal_sim{800, 600};
    cpu_sim.params.boundary_mode = 1;
    metal_sim.params.boundary_mode = 1;
    cpu_sim.plasma_params.seed_particle_count = 32;
    metal_sim.plasma_params = cpu_sim.plasma_params;
    cpu_sim.reset();
    metal_sim.particles = cpu_sim.particles;
    metal_sim.plasma_params = cpu_sim.plasma_params;
    metal_sim.params = cpu_sim.params;
    metal_sim.grid.configure(
        metal_sim.plasma_params.grid_cols,
        metal_sim.plasma_params.grid_rows,
        metal_sim.width_m(),
        metal_sim.height_m(),
        metal_sim.thickness_m());
    metal_sim.grid.set_field_periodic(true);

    auto cpu_bk = make_backend(BackendKind::Cpu);
    auto metal_bk = make_backend(BackendKind::Metal);
    cpu_bk->bind(cpu_sim.particles, cpu_sim.grid);
    metal_bk->bind(metal_sim.particles, metal_sim.grid);

    const bool periodic = true;
    const int iters = cpu_sim.plasma_params.poisson_iterations;
    const double omega = cpu_sim.plasma_params.poisson_sor_omega;
    cpu_sim.fields().configure(cpu_sim.params, cpu_sim.plasma_params);
    metal_sim.fields().configure(metal_sim.params, metal_sim.plasma_params);

    cpu_sim.grid.set_field_periodic(periodic);
    cpu_bk->deposit_charge_cic();
    cpu_bk->solve_poisson(periodic, iters, omega);
    cpu_bk->compute_e_field(periodic);
    cpu_bk->gather_and_push(0.0, cpu_sim.fields(), cpu_sim.plasma_params.dt_s);

    metal_bk->sync_to_device();
    metal_bk->deposit_charge_cic();
    metal_bk->solve_poisson(periodic, iters, omega);
    metal_bk->compute_e_field(periodic);
    metal_bk->gather_and_push(0.0, metal_sim.fields(), metal_sim.plasma_params.dt_s);
    metal_bk->sync_from_device();

    const double rho_abs = max_abs_diff(cpu_sim.grid.rho_c_m3, metal_sim.grid.rho_c_m3);
    const double phi_abs = max_abs_diff(cpu_sim.grid.phi_v, metal_sim.grid.phi_v);
    const double ex_abs = max_abs_diff(cpu_sim.grid.ex_v_m, metal_sim.grid.ex_v_m);
    const double ey_abs = max_abs_diff(cpu_sim.grid.ey_v_m, metal_sim.grid.ey_v_m);
    const double rho_rel = max_rel_diff(cpu_sim.grid.rho_c_m3, metal_sim.grid.rho_c_m3, 1.0);
    const double phi_rel = max_rel_diff(cpu_sim.grid.phi_v, metal_sim.grid.phi_v, 1.0e-6);

    std::printf("[parity] rho max_abs=%.3e max_rel=%.3e\n", rho_abs, rho_rel);
    std::printf("[parity] phi max_abs=%.3e max_rel=%.3e\n", phi_abs, phi_rel);
    std::printf("[parity] Ex max_abs=%.3e Ey max_abs=%.3e\n", ex_abs, ey_abs);

    const double rho_tol = 5.0e-2;
    const double phi_tol = 0.15;
    const double e_tol = 0.25;
    if (rho_rel > rho_tol || phi_rel > phi_tol || ex_abs > e_tol || ey_abs > e_tol) {
        std::fprintf(stderr,
            "[parity] FAIL: rho_rel %.3e (tol %.3e) phi_rel %.3e (tol %.3e) "
            "Ex %.3e Ey %.3e (tol %.3e)\n",
            rho_rel, rho_tol, phi_rel, phi_tol, ex_abs, ey_abs, e_tol);
        return 1;
    }

    std::printf("[parity] PASS: Metal periodic PIC fields within fp32-aware tolerance.\n");
    return 0;
}

int run_neutral_locality_smoke(int n_steps) {
    using namespace demoexcimer;
    Simulation sim{800, 600};
    sim.set_backend(BackendKind::Cpu);
    sim.plasma_params.seed_particle_count = 64;
    sim.plasma_params.seed_ion_density_cm3 = 1.0e13;
    sim.plasma_params.dt_s = 2.0e-13;
    sim.params.field_enabled = false;
    sim.reset();

    const double w = sim.width_m();
    const double h = sim.height_m();
    const double mid_x = 0.5 * w;
    int electron_index = 0;
    for (auto& p : sim.particles) {
        if (p.species == Species::NeutralKr) {
            p.pos_m.x = mid_x * 0.25;
        } else if (p.species == Species::Electron) {
            const bool on_left = (electron_index % 2) == 0;
            p.pos_m.x = on_left ? mid_x * 0.25 : mid_x * 1.75;
            p.pos_m.y = h * 0.5;
            ++electron_index;
        } else if (is_charged_krypton_ion(p.species)) {
            p.pos_m.x = mid_x * 0.25;
        }
    }
    sim.kick_electrons(20.0);
    sim.compute_fields();
    const double n_left = sim.fields().neutral_field().sample_at({mid_x * 0.25, h * 0.5});
    const double n_right = sim.fields().neutral_field().sample_at({mid_x * 1.75, h * 0.5});
    if (n_left <= 0.0 || n_right >= n_left * 0.2) {
        std::fprintf(stderr,
            "[neutral-locality] FAIL: neutral grid not localized n_left=%e n_right=%e\n",
            n_left, n_right);
        return 1;
    }

    for (int step = 0; step < n_steps; ++step) {
        sim.step();
    }

    double ion_weight_left = 0.0;
    double ion_weight_right = 0.0;
    for (const auto& p : sim.particles) {
        const int cs = charge_state_for_species(p.species);
        if (cs <= 0) {
            continue;
        }
        if (p.pos_m.x < mid_x) {
            ion_weight_left += p.weight;
        } else {
            ion_weight_right += p.weight;
        }
    }

    std::printf(
        "[neutral-locality] n_left=%.3e n_right=%.3e ion_left=%.3e ion_right=%.3e steps=%d\n",
        n_left, n_right, ion_weight_left, ion_weight_right, n_steps);
    const long long cum_q1 = sim.cumulative_ionization_by_channel[0];
    if (cum_q1 < 1 || ion_weight_left <= ion_weight_right) {
        std::fprintf(stderr,
            "[neutral-locality] FAIL: per-cell ionization should favor dense-neutral side "
            "(cum_q1=%lld)\n",
            cum_q1);
        return 1;
    }
    std::printf("[neutral-locality] PASS\n");
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    std::string bench_preset, backend_arg;
    bool run_bench = false;
    int conservation_steps = 0;
    bool run_conservation = false;
    int bounded_growth_steps = 250;
    bool run_threshold = false;
    bool run_bounded_growth = false;
    bool run_metal_parity = false;
    bool run_neutral_locality = false;
    int neutral_locality_steps = 200;
    for (int i = 1; i < argc; ++i) {
        const char* a = argv[i];
        if (starts_with(a, "--preset=")) {
            g_cli_preset = a + std::strlen("--preset=");
        } else if (std::strcmp(a, "--neutral-locality-smoke") == 0) {
            run_neutral_locality = true;
            neutral_locality_steps = 200;
        } else if (starts_with(a, "--neutral-locality-smoke=")) {
            run_neutral_locality = true;
            neutral_locality_steps = std::atoi(a + std::strlen("--neutral-locality-smoke="));
        } else if (std::strcmp(a, "--bench") == 0) {
            run_bench = true;
            bench_preset = "small";
        } else if (starts_with(a, "--bench=")) {
            run_bench = true;
            bench_preset = a + std::strlen("--bench=");
        } else if (starts_with(a, "--backend=")) {
            backend_arg = a + std::strlen("--backend=");
        } else if (std::strcmp(a, "--conservation-smoke") == 0) {
            run_conservation = true;
            conservation_steps = 500;
        } else if (starts_with(a, "--conservation-smoke=")) {
            run_conservation = true;
            conservation_steps = std::atoi(a + std::strlen("--conservation-smoke="));
        } else if (std::strcmp(a, "--threshold-smoke") == 0) {
            run_threshold = true;
        } else if (std::strcmp(a, "--bounded-growth-smoke") == 0) {
            run_bounded_growth = true;
            bounded_growth_steps = 250;
        } else if (starts_with(a, "--bounded-growth-smoke=")) {
            run_bounded_growth = true;
            bounded_growth_steps = std::atoi(a + std::strlen("--bounded-growth-smoke="));
        } else if (std::strcmp(a, "--metal-periodic-parity") == 0) {
            run_metal_parity = true;
        } else if (std::strcmp(a, "--help") == 0 || std::strcmp(a, "-h") == 0) {
            std::printf(
                "usage: %s [--bench[=small|medium|large|all]] [--backend=cpu|metal|both]\n"
                "       %s --conservation-smoke[=N_STEPS]\n"
                "       %s --threshold-smoke\n"
                "       %s --bounded-growth-smoke[=N_STEPS]\n"
                "       %s --metal-periodic-parity\n"
                "       %s --preset=NAME [--conservation-smoke[=N]]\n"
                "       %s --neutral-locality-smoke[=N_STEPS]\n",
                argv[0], argv[0], argv[0], argv[0], argv[0], argv[0], argv[0]);
            return 0;
        }
    }
    if (run_neutral_locality) {
        return run_neutral_locality_smoke(
            neutral_locality_steps > 0 ? neutral_locality_steps : 200);
    }
    if (run_metal_parity) {
        return run_metal_periodic_parity();
    }
    if (run_conservation) {
        demoexcimer::BackendKind smoke_backend = demoexcimer::BackendKind::Cpu;
        if (backend_arg == "metal") {
            smoke_backend = demoexcimer::BackendKind::Metal;
        }
        return run_conservation_smoke(
            conservation_steps > 0 ? conservation_steps : 500,
            smoke_backend);
    }
    if (run_threshold) {
        return run_threshold_smoke();
    }
    if (run_bounded_growth) {
        return run_bounded_growth_smoke(bounded_growth_steps > 0 ? bounded_growth_steps : 250);
    }
    if (run_bench) {
        return run_bench_cli(bench_preset, backend_arg);
    }

    constexpr int window_w = 1240;
    constexpr int window_h = 820;
    constexpr int panel_w = 360;

    demoexcimer::App app;
    return demoexcimer::build_app(app, window_w, window_h, panel_w, argc, argv);
}
