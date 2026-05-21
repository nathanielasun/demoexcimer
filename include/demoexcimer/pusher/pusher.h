#pragma once

#include "demoexcimer/core/math.h"
#include "demoexcimer/core/particle.h"

namespace demoexcimer {

Vec3 velocity_from_proper(const Vec3& proper_velocity);
Vec3 proper_from_velocity(Vec3 velocity);
double kinetic_energy_ev(const Particle& p);
void sync_velocity_from_proper(Particle& p);

// Higuera-Cary relativistic push for a single particle in given E and B fields.
void higuera_cary_push(Particle& p, const Vec3& electric_v_m, const Vec3& magnetic_t, double dt_s);

}  // namespace demoexcimer
