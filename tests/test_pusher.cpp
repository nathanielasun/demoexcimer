#include <cmath>
#include <cstdio>

#include "demoexcimer/core/constants.h"
#include "demoexcimer/core/math.h"
#include "demoexcimer/core/particle.h"
#include "demoexcimer/core/species.h"
#include "demoexcimer/pusher/pusher.h"

using demoexcimer::higuera_cary_push;
using demoexcimer::length2;
using demoexcimer::sync_velocity_from_proper;

namespace {

bool approx(double a, double b, double tol) {
    return std::abs(a - b) <= tol;
}

}  // namespace

int run_drive_tests();

int main() {
    int failures = run_drive_tests();

    demoexcimer::Particle p{};
    p.species = demoexcimer::Species::Electron;
    p.proper_vel_m_s = {0.0, 1.0e7, 0.0};
    sync_velocity_from_proper(p);
    const double u0 = length2(p.proper_vel_m_s);

    const demoexcimer::Vec3 B{0.0, 0.0, 1.0};
    const demoexcimer::Vec3 E{};
    const double dt = 1.0e-11;
    higuera_cary_push(p, E, B, dt);
    const double u1 = length2(p.proper_vel_m_s);
    if (!approx(u0, u1, 1.0e-4 * u0)) {
        std::printf("FAIL: pure-B should conserve |u|, u0=%e u1=%e\n", u0, u1);
        ++failures;
    }

    p.proper_vel_m_s = {0.0, 0.0, 0.0};
    sync_velocity_from_proper(p);
    const demoexcimer::Vec3 E_cross{1.0e5, 0.0, 0.0};
    double vy_sum = 0.0;
    constexpr int n_gyro = 400;
    for (int i = 0; i < n_gyro; ++i) {
        higuera_cary_push(p, E_cross, B, dt);
        vy_sum += p.vel_m_s.y;
    }
    const double vy_mean = vy_sum / static_cast<double>(n_gyro);
    const double expected_vd = -E_cross.x / B.z;
    if (!approx(vy_mean, expected_vd, 0.35 * std::abs(expected_vd) + 1.0e4)) {
        std::printf("FAIL: ExB drift vy_mean=%e expected~%e\n", vy_mean, expected_vd);
        ++failures;
    }

    p.proper_vel_m_s = {0.0, 1.0e6, 0.0};
    sync_velocity_from_proper(p);
    const demoexcimer::Vec3 E_strong{5.0e7, 0.0, 0.0};
    const demoexcimer::Vec3 B_strong{0.0, 0.0, 0.5};
    double max_ev = 0.0;
    constexpr int n_bounded = 2000;
    for (int i = 0; i < n_bounded; ++i) {
        higuera_cary_push(p, E_strong, B_strong, dt);
        const double ev = demoexcimer::kinetic_energy_ev(p);
        if (!std::isfinite(ev) || ev < 0.0) {
            std::printf("FAIL: hc_energy_bounded non-finite energy at step %d\n", i);
            ++failures;
            break;
        }
        max_ev = std::max(max_ev, ev);
    }
    const double speed = std::sqrt(demoexcimer::length2(p.vel_m_s));
    if (speed >= demoexcimer::PHYSICAL_C || max_ev > 5.0e8) {
        std::printf("FAIL: hc_energy_bounded max_ev=%e speed/c=%e\n",
            max_ev, speed / demoexcimer::PHYSICAL_C);
        ++failures;
    }

    if (failures == 0) {
        std::printf("excimer_tests: OK\n");
        return 0;
    }
    return 1;
}
