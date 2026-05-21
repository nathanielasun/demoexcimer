#include "demoexcimer/pusher/pusher.h"

#include <algorithm>
#include <cmath>

#include "demoexcimer/core/constants.h"
#include "demoexcimer/core/math.h"
#include "demoexcimer/core/species.h"

namespace demoexcimer {

Vec3 velocity_from_proper(const Vec3& proper_velocity) {
    const double gamma = std::sqrt(1.0 + length2(proper_velocity) / (PHYSICAL_C * PHYSICAL_C));
    return proper_velocity / gamma;
}

Vec3 proper_from_velocity(Vec3 velocity) {
    const double c2 = PHYSICAL_C * PHYSICAL_C;
    const double speed2 = length2(velocity);
    if (speed2 >= c2) {
        const double speed = std::sqrt(speed2);
        if (speed > 0.0) {
            velocity *= (0.999999 * PHYSICAL_C / speed);
        }
    }

    const double beta2 = std::min(length2(velocity) / c2, 0.999999999999);
    const double gamma = 1.0 / std::sqrt(1.0 - beta2);
    return velocity * gamma;
}

double kinetic_energy_ev(const Particle& p) {
    const double gamma = std::sqrt(1.0 + length2(p.proper_vel_m_s) / (PHYSICAL_C * PHYSICAL_C));
    return (gamma - 1.0) * mass_for_species(p.species) * PHYSICAL_C * PHYSICAL_C /
        ELEMENTARY_CHARGE;
}

void sync_velocity_from_proper(Particle& p) {
    p.vel_m_s = velocity_from_proper(p.proper_vel_m_s);
}

void higuera_cary_push(Particle& p, const Vec3& electric_v_m, const Vec3& magnetic_t, double dt_s) {
    const double qm = charge_for_species(p.species) / mass_for_species(p.species);
    const double half_dt_qm = 0.5 * dt_s * qm;
    const Vec3 electric_half = electric_v_m * half_dt_qm;
    const Vec3 u_minus = p.proper_vel_m_s + electric_half;
    const Vec3 u_minus_over_c = u_minus / PHYSICAL_C;
    const double gamma_minus = std::sqrt(1.0 + length2(u_minus_over_c));

    const Vec3 b = magnetic_t * half_dt_qm;
    const double b2 = length2(b);
    const double b_dot_u = dot(b, u_minus_over_c);
    const double gamma_minus2 = gamma_minus * gamma_minus;
    const double sigma = gamma_minus2 - b2;
    const double gamma_new2 = 0.5 * (
        sigma + std::sqrt(std::max(0.0, sigma * sigma + 4.0 * (b2 + b_dot_u * b_dot_u)))
    );
    const double gamma_new = std::sqrt(std::max(gamma_new2, 1.0e-24));

    const Vec3 t_vec = b / gamma_new;
    const Vec3 u_prime = u_minus + cross(u_minus, t_vec);
    const Vec3 s_vec = t_vec * (2.0 / (1.0 + length2(t_vec)));
    const Vec3 u_plus = u_minus + cross(u_prime, s_vec);

    p.proper_vel_m_s = u_plus + electric_half;
    sync_velocity_from_proper(p);
}

}  // namespace demoexcimer
