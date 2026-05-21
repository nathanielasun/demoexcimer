#pragma once

#include "demoexcimer/core/math.h"
#include "demoexcimer/core/params.h"
#include "demoexcimer/core/particle.h"

namespace demoexcimer {

struct DriveParams {
    ElectricDriveMode mode = ElectricDriveMode::Off;
    double e0_v_m = 0.0;
    double freq_hz = 2.45e9;
    double angle = 0.0;
    double phase = 0.0;
    double ellipticity = 0.5;
    double wave_number = 0.0;
    int polarization = 0;
    double beam_center_x_m = 0.0;
    double beam_center_y_m = 0.0;
    double beam_waist_m = 1.0e-6;
};

DriveParams drive_params_from(const SimParams& sim, const PlasmaParams& plasma);

Vec3 electric_drive_at(const DriveParams& drive, const Vec2& pos_m, double t_s);

bool drive_contributes_to_absorbed_power(ElectricDriveMode mode);
bool drive_uses_oscillating_e_field(ElectricDriveMode mode);

double absorbed_power_integrand(
    ElectricDriveMode mode,
    const Vec3& drive_e,
    const Vec3& self_e,
    const Particle& p,
    bool include_self_field);

}  // namespace demoexcimer
