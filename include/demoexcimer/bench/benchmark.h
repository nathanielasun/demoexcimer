#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "demoexcimer/backend/backend.h"
#include "demoexcimer/bench/bench_cases.h"

namespace demoexcimer::bench {

struct Result {
    std::string preset;
    std::string backend;
    int    n_particles = 0;
    int    grid_cols = 0;
    int    grid_rows = 0;
    int    n_steps = 0;
    double wall_ms = 0.0;
    double deposit_ms_per_step = 0.0;
    double poisson_ms_per_step = 0.0;
    double efield_ms_per_step = 0.0;
    double push_ms_per_step = 0.0;
    double particle_steps_per_s = 0.0;
    bool   ok = true;
    std::string error;
};

// Run a single (backend, preset). Returns a partial result with `ok=false` on
// unsupported backend.
Result run_one(BackendKind backend, const Preset& preset);

// Run a sequence: every (backend, preset) in `backends` x `presets`. Writes CSV
// + HTML next to the executable, returns all rows.
struct SuiteOutput {
    std::vector<Result> rows;
    std::string csv_path;
    std::string html_path;
};

SuiteOutput run_suite(const std::vector<BackendKind>& backends,
                      const std::vector<Preset>& presets,
                      const std::string& output_dir = ".");

bool write_csv(const std::vector<Result>&, const std::string& path);
bool write_html(const std::vector<Result>&, const std::string& path);

}  // namespace demoexcimer::bench
