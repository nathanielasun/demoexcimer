#include "demoexcimer/fields/electric_drive.h"

#include <cmath>

#include "demoexcimer/core/constants.h"

namespace demoexcimer {

DriveParams drive_params_from(const SimParams& sim, const PlasmaParams& plasma) {
    DriveParams d{};
    d.mode = sim.drive_mode;
    if (sim.field_enabled && d.mode == ElectricDriveMode::Off) {
        d.mode = ElectricDriveMode::PlaneWave;
    }
    d.e0_v_m = plasma.microwave_e0_v_m;
    d.freq_hz = plasma.microwave_frequency_hz;
    d.angle = sim.field_angle;
    d.phase = sim.field_phase;
    d.ellipticity = sim.field_ellipticity;
    d.wave_number = sim.field_wave_number;
    d.polarization = sim.polarization;
    d.beam_center_x_m = sim.beam_center_x_m;
    d.beam_center_y_m = sim.beam_center_y_m;
    d.beam_waist_m = sim.beam_waist_m;
    if (d.mode == ElectricDriveMode::UniformAC) {
        d.wave_number = 0.0;
    }
    return d;
}

namespace {

Vec3 plane_wave_component(const DriveParams& drive, const Vec2& pos_m, double t_s) {
    const double ca = std::cos(drive.angle);
    const double sa = std::sin(drive.angle);
    const Vec3 major{ca, sa, 0.0};
    const Vec3 minor{-sa, ca, 0.0};
    const double phase =
        2.0 * PI * drive.freq_hz * t_s -
        drive.wave_number * (ca * pos_m.x + sa * pos_m.y) +
        drive.phase;
    const double cp = std::cos(phase);
    const double sp = std::sin(phase);
    if (drive.polarization == 1) {
        return major * (drive.e0_v_m * cp) + minor * (drive.e0_v_m * sp);
    }
    if (drive.polarization == 2) {
        return major * (drive.e0_v_m * cp) + minor * (drive.e0_v_m * drive.ellipticity * sp);
    }
    return major * (drive.e0_v_m * cp);
}

}  // namespace

Vec3 electric_drive_at(const DriveParams& drive, const Vec2& pos_m, double t_s) {
    if (drive.e0_v_m <= 0.0) {
        return {};
    }
    switch (drive.mode) {
        case ElectricDriveMode::Off:
        case ElectricDriveMode::SelfFieldOnly:
        case ElectricDriveMode::ElectronBeamDeposition:
            return {};
        case ElectricDriveMode::PlaneWave:
        case ElectricDriveMode::UniformAC:
            return plane_wave_component(drive, pos_m, t_s);
        case ElectricDriveMode::GaussianBeam: {
            const double ca = std::cos(drive.angle);
            const double sa = std::sin(drive.angle);
            const double dx = pos_m.x - drive.beam_center_x_m;
            const double dy = pos_m.y - drive.beam_center_y_m;
            const double r_perp = std::abs(-sa * dx + ca * dy);
            const double w0 = std::max(drive.beam_waist_m, 1.0e-12);
            const double envelope = std::exp(-(r_perp * r_perp) / (w0 * w0));
            return plane_wave_component(drive, pos_m, t_s) * envelope;
        }
        default:
            return {};
    }
}

bool drive_contributes_to_absorbed_power(ElectricDriveMode mode) {
    return drive_uses_oscillating_e_field(mode);
}

bool drive_uses_oscillating_e_field(ElectricDriveMode mode) {
    switch (mode) {
        case ElectricDriveMode::PlaneWave:
        case ElectricDriveMode::UniformAC:
        case ElectricDriveMode::GaussianBeam:
            return true;
        default:
            return false;
    }
}

double absorbed_power_integrand(
    ElectricDriveMode mode,
    const Vec3& drive_e,
    const Vec3& self_e,
    const Particle& p,
    bool include_self_field) {
    if (p.species == Species::NeutralKr) {
        return 0.0;
    }
    const double q = charge_for_species(p.species);
    if (drive_contributes_to_absorbed_power(mode)) {
        return q * p.weight * dot(drive_e, p.vel_m_s);
    }
    if (mode == ElectricDriveMode::SelfFieldOnly && include_self_field) {
        return q * p.weight * dot(self_e, p.vel_m_s);
    }
    return 0.0;
}

}  // namespace demoexcimer
