#pragma once

#include "demoexcimer/core/math.h"
#include "demoexcimer/core/params.h"
#include "demoexcimer/core/particle.h"
#include "demoexcimer/fields/electric_drive.h"
#include "demoexcimer/fields/magnetic_grid.h"
#include "demoexcimer/fields/neutral_field.h"
#include "demoexcimer/fields/poisson_grid.h"

namespace demoexcimer {

class FieldSystem {
public:
    void configure(const SimParams& sim, const PlasmaParams& plasma);
    void sync_grids_with(const PoissonGrid& poisson);

    Vec3 magnetic_at(const Vec2& pos_m, double t_s) const;
    Vec3 electric_drive_at(const Vec2& pos_m, double t_s) const;
    Vec3 total_electric_at(const PoissonGrid& poisson, const Vec2& pos_m, double t_s) const;

    double absorbed_power_integrand(
        const PoissonGrid& poisson,
        const Particle& p,
        double t_s) const;

    void apply_electron_beam_heating(std::vector<Particle>& particles, double dt_s) const;

    const DriveParams& drive() const { return drive_; }
    const MagneticGrid& magnetic_grid() const { return magnetic_grid_; }
    MagneticGrid& magnetic_grid_mut() { return magnetic_grid_; }
    const NeutralDensityGrid& neutral_field() const { return neutral_field_; }
    NeutralDensityGrid& neutral_field_mut() { return neutral_field_; }

    double omega_ce_hz() const;
    double r_larmor_m(double mean_energy_ev) const;
    bool include_self_field_in_absorbed_power() const {
        return sim_.include_self_field_in_absorbed_power;
    }
    MagneticFieldKind magnetic_kind() const { return sim_.magnetic_kind; }

private:
    SimParams sim_{};
    PlasmaParams plasma_{};
    DriveParams drive_{};
    MagneticGrid magnetic_grid_{};
    NeutralDensityGrid neutral_field_{};
};

}  // namespace demoexcimer
