#include "demoexcimer/fields/field_system.h"

#include <algorithm>
#include <cmath>

#include "demoexcimer/core/constants.h"
#include "demoexcimer/core/species.h"
#include "demoexcimer/pusher/pusher.h"

namespace demoexcimer {

void FieldSystem::configure(const SimParams& sim, const PlasmaParams& plasma) {
    sim_ = sim;
    plasma_ = plasma;
    drive_ = drive_params_from(sim, plasma);
    sanitize_drive_params(sim_, plasma_);
    drive_ = drive_params_from(sim_, plasma_);
}

void FieldSystem::sync_grids_with(const PoissonGrid& poisson) {
    magnetic_grid_.configure(poisson.cols, poisson.rows, poisson.width_m, poisson.height_m);
    neutral_field_.configure(poisson.cols, poisson.rows, poisson.width_m, poisson.height_m);

    if (sim_.magnetic_kind == MagneticFieldKind::Uniform) {
        magnetic_grid_.fill_uniform(sim_.magnetic_bx, sim_.magnetic_by, sim_.magnetic_bz);
    }
}

Vec3 FieldSystem::magnetic_at(const Vec2& pos_m, double /*t_s*/) const {
    if (sim_.magnetic_kind == MagneticFieldKind::GridPrescribed) {
        return magnetic_grid_.field_at(pos_m);
    }
    return {sim_.magnetic_bx, sim_.magnetic_by, sim_.magnetic_bz};
}

Vec3 FieldSystem::electric_drive_at(const Vec2& pos_m, double t_s) const {
    return demoexcimer::electric_drive_at(drive_, pos_m, t_s);
}

Vec3 FieldSystem::total_electric_at(const PoissonGrid& poisson, const Vec2& pos_m, double t_s) const {
    const Vec2 self_e = poisson.field_at(pos_m);
    const Vec3 drive_e = electric_drive_at(pos_m, t_s);
    return {self_e.x + drive_e.x, self_e.y + drive_e.y, drive_e.z};
}

double FieldSystem::absorbed_power_integrand(
    const PoissonGrid& poisson,
    const Particle& p,
    double t_s) const {
    const Vec2 self2 = poisson.field_at(p.pos_m);
    const Vec3 self_e{self2.x, self2.y, 0.0};
    const Vec3 drive_e = electric_drive_at(p.pos_m, t_s);
    return demoexcimer::absorbed_power_integrand(
        drive_.mode, drive_e, self_e, p, sim_.include_self_field_in_absorbed_power);
}

void FieldSystem::apply_electron_beam_heating(std::vector<Particle>& particles, double dt_s) const {
    if (drive_.mode != ElectricDriveMode::ElectronBeamDeposition || sim_.ebeam_power_w <= 0.0) {
        return;
    }
    const double area = PI * sim_.ebeam_radius_m * sim_.ebeam_radius_m;
    if (area <= 0.0 || dt_s <= 0.0) {
        return;
    }
    const double power_density = sim_.ebeam_power_w / area;
    for (auto& p : particles) {
        if (p.species != Species::Electron || p.weight <= 0.0) {
            continue;
        }
        const double dx = p.pos_m.x - sim_.beam_center_x_m;
        const double dy = p.pos_m.y - sim_.beam_center_y_m;
        if (dx * dx + dy * dy > sim_.ebeam_radius_m * sim_.ebeam_radius_m) {
            continue;
        }
        const double delta_ev = power_density * dt_s / std::max(p.weight, 1.0e-30) / ELEMENTARY_CHARGE;
        const double new_ev = std::max(0.01, kinetic_energy_ev(p) + delta_ev);
        Vec3 dir = p.vel_m_s;
        if (length2(dir) < 1.0e-30) {
            dir = {1.0, 0.0, 0.0};
        } else {
            dir = dir * (1.0 / std::sqrt(length2(dir)));
        }
        const double speed = std::sqrt(2.0 * new_ev * ELEMENTARY_CHARGE / ELECTRON_MASS);
        p.vel_m_s = dir * std::min(speed, 0.999999 * PHYSICAL_C);
        p.proper_vel_m_s = proper_from_velocity(p.vel_m_s);
        p.kinetic_energy_ev = kinetic_energy_ev(p);
    }
}

double FieldSystem::omega_ce_hz() const {
    double b_max = std::abs(sim_.magnetic_bz);
    if (sim_.magnetic_kind == MagneticFieldKind::GridPrescribed) {
        for (double bz : magnetic_grid_.bz_t) {
            b_max = std::max(b_max, std::abs(bz));
        }
    }
    return ELEMENTARY_CHARGE * b_max / (2.0 * PI * ELECTRON_MASS);
}

double FieldSystem::r_larmor_m(double mean_energy_ev) const {
    const double omega = omega_ce_hz();
    if (omega <= 0.0) {
        return 0.0;
    }
    const double v = std::sqrt(2.0 * std::max(0.0, mean_energy_ev) * ELEMENTARY_CHARGE / ELECTRON_MASS);
    return v / (2.0 * PI * omega);
}

}  // namespace demoexcimer
