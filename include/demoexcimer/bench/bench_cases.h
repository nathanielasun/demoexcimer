#pragma once

#include <array>
#include <cstddef>

namespace demoexcimer::bench {

struct Preset {
    const char* name;
    int    seed_particle_count;
    int    grid_cols;
    int    grid_rows;
    int    n_steps;
    double dt_s;
    double domain_um;
    double pressure_pa;
    double microwave_e0_v_m;
};

inline constexpr std::array<Preset, 3> all_presets = {{
    {"small",    10'000,  33,  33, 1000, 2.0e-13, 1.0, 101325.0, 2.5e6},
    {"medium",  100'000,  65,  65, 1000, 2.0e-13, 1.0, 101325.0, 2.5e6},
    {"large", 1'000'000, 129, 129,  500, 2.0e-13, 1.0, 101325.0, 2.5e6},
}};

}  // namespace demoexcimer::bench
