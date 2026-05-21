#pragma once

#include "demoexcimer/core/math.h"
#include "demoexcimer/core/species.h"

namespace demoexcimer {

struct Particle {
    Species species = Species::Electron;
    Vec2 pos_m;
    Vec3 vel_m_s;
    Vec3 proper_vel_m_s;
    double weight = 1.0;
    double kinetic_energy_ev = 0.0;
};

}  // namespace demoexcimer
