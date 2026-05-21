#include "demoexcimer/backend/cpu_backend.h"

#include "demoexcimer/core/species.h"
#include "demoexcimer/fields/electric_drive.h"
#include "demoexcimer/pusher/pusher.h"

namespace demoexcimer {

void CpuBackend::bind(std::vector<Particle>& particles, PoissonGrid& grid) {
    particles_ = &particles;
    grid_ = &grid;
}

void CpuBackend::deposit_charge_cic() {
    grid_->clear_charge();
    for (const auto& p : *particles_) {
        grid_->deposit_charge_cic(
            p.pos_m, charge_for_species(p.species) * p.weight, grid_->periodic_fields());
    }
}

double CpuBackend::solve_poisson(bool periodic, int iterations, double omega) {
    return grid_->solve_potential(periodic, iterations, omega);
}

void CpuBackend::compute_e_field(bool periodic) {
    grid_->compute_electric_field(periodic);
}

double CpuBackend::gather_and_push(double t_s, const FieldSystem& fields, double dt_s) {
    double absorbed_power_w = 0.0;
    const DriveParams& drive = fields.drive();
    for (auto& p : *particles_) {
        if (p.species == Species::NeutralKr) {
            continue;
        }
        const Vec3 drive_e = fields.electric_drive_at(p.pos_m, t_s);
        const Vec2 self_field = grid_->field_at(p.pos_m);
        const Vec3 self_e{self_field.x, self_field.y, 0.0};
        const Vec3 electric{self_e.x + drive_e.x, self_e.y + drive_e.y, drive_e.z};
        const Vec3 B = fields.magnetic_at(p.pos_m, t_s);
        absorbed_power_w += absorbed_power_integrand(
            drive.mode,
            drive_e,
            self_e,
            p,
            fields.include_self_field_in_absorbed_power());
        higuera_cary_push(p, electric, B, dt_s);
    }
    for (auto& p : *particles_) {
        if (p.species == Species::NeutralKr) {
            continue;
        }
        p.pos_m += Vec2{p.vel_m_s.x, p.vel_m_s.y} * dt_s;
    }
    return absorbed_power_w;
}

double CpuBackend::reduce_kinetic_energy_ev() {
    double total = 0.0;
    for (auto& p : *particles_) {
        total += p.weight * kinetic_energy_ev(p);
    }
    return total;
}

}  // namespace demoexcimer
