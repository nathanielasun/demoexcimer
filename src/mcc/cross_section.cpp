#include "demoexcimer/mcc/cross_section.h"

#include <cstddef>

#include "demoexcimer/core/constants.h"
#include "demoexcimer/core/math.h"

namespace demoexcimer {

double CrossSectionTable::sample(double energy_ev) const {
    if (points.empty() || energy_ev <= points.front().first) {
        return points.empty() ? 0.0 : points.front().second;
    }

    for (std::size_t i = 1; i < points.size(); ++i) {
        const auto& lo = points[i - 1];
        const auto& hi = points[i];
        if (energy_ev <= hi.first) {
            const double width = hi.first - lo.first;
            const double t = width > 0.0 ? (energy_ev - lo.first) / width : 0.0;
            return lo.second + (hi.second - lo.second) * clamp_value(t, 0.0, 1.0);
        }
    }

    return points.back().second;
}

CrossSectionTable kr_elastic_table() {
    return {{
        {0.0, 6.0e-20},
        {0.2, 7.0e-20},
        {1.0, 6.5e-20},
        {5.0, 5.2e-20},
        {10.0, 4.2e-20},
        {20.0, 3.2e-20},
        {50.0, 2.2e-20},
        {100.0, 1.6e-20},
        {500.0, 8.0e-21}
    }};
}

CrossSectionTable kr_excitation_table() {
    return {{
        {0.0, 0.0},
        {KR_EXCITATION_EV, 0.0},
        {12.0, 2.0e-21},
        {15.0, 9.0e-21},
        {20.0, 1.5e-20},
        {50.0, 1.1e-20},
        {100.0, 7.0e-21},
        {500.0, 2.0e-21}
    }};
}

CrossSectionTable kr_ionization_table() {
    return {{
        {0.0, 0.0},
        {KR_IONIZATION_EV, 0.0},
        {18.0, 3.0e-21},
        {25.0, 1.1e-20},
        {50.0, 3.0e-20},
        {100.0, 4.0e-20},
        {200.0, 3.3e-20},
        {500.0, 2.0e-20}
    }};
}

}  // namespace demoexcimer
