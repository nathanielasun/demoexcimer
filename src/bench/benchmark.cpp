#include "demoexcimer/bench/benchmark.h"

#include <chrono>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <sstream>

#include "demoexcimer/backend/backend.h"
#include "demoexcimer/core/math.h"
#include "demoexcimer/simulation.h"

namespace demoexcimer::bench {

namespace {

using Clock = std::chrono::steady_clock;

double ms_since(Clock::time_point t0) {
    using namespace std::chrono;
    return duration<double, std::milli>(Clock::now() - t0).count();
}

std::string utc_stamp() {
    const auto t = std::time(nullptr);
    std::tm tm{};
    gmtime_r(&t, &tm);
    char buf[32];
    std::strftime(buf, sizeof(buf), "%Y%m%dT%H%M%SZ", &tm);
    return buf;
}

}  // namespace

Result run_one(BackendKind backend, const Preset& preset) {
    Result r;
    r.preset = preset.name;
    r.backend = backend_kind_name(backend);
    r.n_particles = preset.seed_particle_count;
    r.grid_cols = preset.grid_cols;
    r.grid_rows = preset.grid_rows;
    r.n_steps = preset.n_steps;

    if (!backend_available(backend)) {
        r.ok = false;
        r.error = std::string{"backend "} + r.backend + " unavailable";
        return r;
    }

    Simulation sim{800, 600};
    sim.plasma_params.seed_particle_count = preset.seed_particle_count;
    sim.plasma_params.grid_cols = preset.grid_cols;
    sim.plasma_params.grid_rows = preset.grid_rows;
    sim.plasma_params.dt_s = preset.dt_s;
    sim.plasma_params.domain_width_um = preset.domain_um;
    sim.plasma_params.domain_height_um = preset.domain_um;
    sim.plasma_params.pressure_pa = preset.pressure_pa;
    sim.plasma_params.microwave_e0_v_m = preset.microwave_e0_v_m;
    sim.params.field_enabled = true;
    sim.set_backend(backend);
    sim.reset();
    r.n_particles = static_cast<int>(sim.particles.size());

    // Use Simulation::step but accumulate phase timings via wall-clock around
    // direct backend calls. We re-implement the inner loop here.
    sim.fields().configure(sim.params, sim.plasma_params);
    const bool periodic = sim.torus_boundaries_enabled();
    const int iters = sim.plasma_params.poisson_iterations;
    const double omega = sim.plasma_params.poisson_sor_omega;
    const double dt = sim.plasma_params.dt_s;

    // Backend was just bound by reset(); re-fetch via a fresh make_backend + bind.
    auto bk_owned = make_backend(backend);
    bk_owned->bind(sim.particles, sim.grid);
    bk_owned->sync_to_device();

    double dep_ms_total = 0.0, pois_ms_total = 0.0, ef_ms_total = 0.0, push_ms_total = 0.0;
    const auto t0 = Clock::now();

    for (int s = 0; s < preset.n_steps; ++s) {
        auto t = Clock::now();
        bk_owned->deposit_charge_cic();
        dep_ms_total += ms_since(t);

        t = Clock::now();
        bk_owned->solve_poisson(periodic, iters, omega);
        pois_ms_total += ms_since(t);

        t = Clock::now();
        bk_owned->compute_e_field(periodic);
        ef_ms_total += ms_since(t);

        t = Clock::now();
        bk_owned->gather_and_push(s * dt, sim.fields(), dt);
        push_ms_total += ms_since(t);
    }
    bk_owned->sync_from_device();
    r.wall_ms = ms_since(t0);
    r.deposit_ms_per_step = dep_ms_total / preset.n_steps;
    r.poisson_ms_per_step = pois_ms_total / preset.n_steps;
    r.efield_ms_per_step = ef_ms_total / preset.n_steps;
    r.push_ms_per_step = push_ms_total / preset.n_steps;
    r.particle_steps_per_s =
        (static_cast<double>(sim.particles.size()) * preset.n_steps) /
        (r.wall_ms / 1000.0);
    r.ok = true;
    return r;
}

bool write_csv(const std::vector<Result>& rows, const std::string& path) {
    std::ofstream csv{path};
    if (!csv) return false;
    csv << "preset,backend,n_particles,grid_cols,grid_rows,n_steps,wall_ms,"
        << "deposit_ms_per_step,poisson_ms_per_step,efield_ms_per_step,push_ms_per_step,"
        << "particle_steps_per_s,ok,error\n";
    csv << std::setprecision(8);
    for (const auto& r : rows) {
        csv << r.preset << ',' << r.backend << ','
            << r.n_particles << ',' << r.grid_cols << ',' << r.grid_rows << ','
            << r.n_steps << ',' << r.wall_ms << ','
            << r.deposit_ms_per_step << ',' << r.poisson_ms_per_step << ','
            << r.efield_ms_per_step << ',' << r.push_ms_per_step << ','
            << r.particle_steps_per_s << ','
            << (r.ok ? 1 : 0) << ','
            << '"' << r.error << "\"\n";
    }
    return static_cast<bool>(csv);
}

bool write_html(const std::vector<Result>& rows, const std::string& path) {
    std::ofstream html{path};
    if (!html) return false;
    html << "<!doctype html><html><head><meta charset=\"utf-8\"><title>demoexcimer benchmark</title>"
         << "<style>body{font:14px/1.4 -apple-system,BlinkMacSystemFont,Segoe UI,sans-serif;"
         << "margin:24px;color:#17202a}h1{font-size:24px}"
         << "table{border-collapse:collapse;margin-top:12px}"
         << "th,td{border-bottom:1px solid #ccc;padding:6px 10px;text-align:right;"
         << "font-variant-numeric:tabular-nums}th{background:#f0f3f7}"
         << "th:first-child,td:first-child,td:nth-child(2){text-align:left}"
         << ".speedup{color:#0a7d2c;font-weight:600}"
         << "</style></head><body><h1>demoexcimer backend benchmark</h1><table>";
    html << "<tr><th>preset</th><th>backend</th><th>N</th><th>grid</th><th>steps</th>"
         << "<th>wall ms</th><th>deposit ms/step</th><th>poisson ms/step</th>"
         << "<th>efield ms/step</th><th>push ms/step</th><th>particle-steps/s</th></tr>";
    html << std::setprecision(5);
    for (const auto& r : rows) {
        html << "<tr><td>" << r.preset << "</td><td>" << r.backend << "</td>"
             << "<td>" << r.n_particles << "</td>"
             << "<td>" << r.grid_cols << "x" << r.grid_rows << "</td>"
             << "<td>" << r.n_steps << "</td>"
             << "<td>" << r.wall_ms << "</td>"
             << "<td>" << r.deposit_ms_per_step << "</td>"
             << "<td>" << r.poisson_ms_per_step << "</td>"
             << "<td>" << r.efield_ms_per_step << "</td>"
             << "<td>" << r.push_ms_per_step << "</td>"
             << "<td>" << r.particle_steps_per_s << "</td></tr>";
    }
    html << "</table>";

    // Speedup section: for each preset, compare metal vs cpu where both ran.
    html << "<h2>Speedups (metal / cpu)</h2><table>";
    html << "<tr><th>preset</th><th>wall</th><th>deposit</th><th>poisson</th>"
         << "<th>efield</th><th>push</th><th>throughput</th></tr>";
    auto find_row = [&](const std::string& preset, const std::string& backend) -> const Result* {
        for (const auto& r : rows) {
            if (r.preset == preset && r.backend == backend && r.ok) return &r;
        }
        return nullptr;
    };
    for (const auto& base : rows) {
        if (base.backend != "cpu") continue;
        const Result* m = find_row(base.preset, "metal");
        if (!m) continue;
        auto rs = [](double a, double b) { return b > 0 ? a / b : 0.0; };
        html << "<tr><td>" << base.preset << "</td>"
             << "<td class=speedup>" << std::setprecision(3) << rs(base.wall_ms, m->wall_ms) << "x</td>"
             << "<td class=speedup>" << rs(base.deposit_ms_per_step, m->deposit_ms_per_step) << "x</td>"
             << "<td class=speedup>" << rs(base.poisson_ms_per_step, m->poisson_ms_per_step) << "x</td>"
             << "<td class=speedup>" << rs(base.efield_ms_per_step, m->efield_ms_per_step) << "x</td>"
             << "<td class=speedup>" << rs(base.push_ms_per_step, m->push_ms_per_step) << "x</td>"
             << "<td class=speedup>" << rs(m->particle_steps_per_s, base.particle_steps_per_s) << "x</td>"
             << "</tr>";
    }
    html << "</table></body></html>";
    return static_cast<bool>(html);
}

SuiteOutput run_suite(const std::vector<BackendKind>& backends,
                      const std::vector<Preset>& presets,
                      const std::string& output_dir) {
    SuiteOutput out;
    for (const auto& p : presets) {
        for (auto b : backends) {
            std::printf("[bench] preset=%s backend=%s ...\n", p.name, backend_kind_name(b));
            std::fflush(stdout);
            Result r = run_one(b, p);
            std::printf("[bench] preset=%s backend=%s wall=%.1fms throughput=%.3e particle-steps/s ok=%d\n",
                r.preset.c_str(), r.backend.c_str(),
                r.wall_ms, r.particle_steps_per_s, r.ok ? 1 : 0);
            out.rows.push_back(std::move(r));
        }
    }
    const std::string stamp = utc_stamp();
    out.csv_path = output_dir + "/bench_" + stamp + ".csv";
    out.html_path = output_dir + "/bench_" + stamp + ".html";
    write_csv(out.rows, out.csv_path);
    write_html(out.rows, out.html_path);
    return out;
}

}  // namespace demoexcimer::bench
