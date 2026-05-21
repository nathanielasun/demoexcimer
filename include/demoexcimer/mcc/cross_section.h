#pragma once

#include <utility>
#include <vector>

namespace demoexcimer {

struct CrossSectionTable {
    std::vector<std::pair<double, double>> points;
    double sample(double energy_ev) const;
};

CrossSectionTable kr_elastic_table();
CrossSectionTable kr_excitation_table();
CrossSectionTable kr_ionization_table();

}  // namespace demoexcimer
