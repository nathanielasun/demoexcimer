#include <cmath>
#include <cstdio>

#include "demoexcimer/core/constants.h"
#include "demoexcimer/core/math.h"
#include "demoexcimer/core/params.h"
#include "demoexcimer/fields/electric_drive.h"

using demoexcimer::DriveParams;
using demoexcimer::ElectricDriveMode;
using demoexcimer::PlasmaParams;
using demoexcimer::SimParams;
using demoexcimer::Vec2;
using demoexcimer::Vec3;
using demoexcimer::drive_params_from;
using demoexcimer::electric_drive_at;

namespace {

bool approx(double a, double b, double rel_tol) {
    const double scale = std::max({1.0, std::abs(a), std::abs(b)});
    return std::abs(a - b) <= rel_tol * scale;
}

}  // namespace

int run_drive_tests() {
    int failures = 0;

    SimParams sim{};
    PlasmaParams plasma{};
    plasma.microwave_e0_v_m = 1.0e6;
    plasma.microwave_frequency_hz = 2.45e9;
    sim.drive_mode = ElectricDriveMode::UniformAC;
    sim.field_enabled = true;
    sim.field_wave_number = 0.0;
    sim.field_angle = 0.0;
    sim.field_phase = 0.0;
    sim.polarization = 0;

    const DriveParams drive = drive_params_from(sim, plasma);
    const double t_s = 1.0e-9;
    const Vec3 e_left = electric_drive_at(drive, Vec2{0.0, 0.0}, t_s);
    const Vec3 e_right = electric_drive_at(drive, Vec2{0.5e-6, 0.25e-6}, t_s);
    if (!approx(e_left.x, e_right.x, 1.0e-9) || !approx(e_left.y, e_right.y, 1.0e-9)) {
        std::printf("FAIL: UniformAC E should be spatially uniform\n");
        ++failures;
    }

    sim.drive_mode = ElectricDriveMode::PlaneWave;
    sim.field_wave_number = 1.0e5;
    sim.field_angle = 0.3;
    const DriveParams pw = drive_params_from(sim, plasma);
    const Vec2 pos{0.2e-6, 0.1e-6};
    const Vec3 e_pw = electric_drive_at(pw, pos, t_s);

    const double ca = std::cos(pw.angle);
    const double sa = std::sin(pw.angle);
    const double phase =
        2.0 * demoexcimer::PI * pw.freq_hz * t_s -
        pw.wave_number * (ca * pos.x + sa * pos.y) + pw.phase;
    const Vec3 expected{pw.e0_v_m * std::cos(phase) * ca, pw.e0_v_m * std::cos(phase) * sa, 0.0};
    if (!approx(e_pw.x, expected.x, 1.0e-9) || !approx(e_pw.y, expected.y, 1.0e-9)) {
        std::printf("FAIL: PlaneWave mismatch ex=%e ey=%e vs %e %e\n",
            e_pw.x, e_pw.y, expected.x, expected.y);
        ++failures;
    }

    return failures;
}
