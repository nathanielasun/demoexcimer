#pragma once

#include <string>
#include <vector>

#include "demoexcimer/core/params.h"
#include "demoexcimer/fields/poisson_grid.h"

namespace demoexcimer {

enum class StateId : int {
    Kr0 = 0,
    Kr1_metastable = 1,
    Kr2_resonant = 2,
    Kr2exc_dimer = 3,
    KrF_B = 4,
    KrF_X = 5,
    F_ground = 6,
    StateCount = 7,
};

struct ElectronRateContext {
    std::vector<double> n_e_m3;
    double mean_energy_ev = 0.0;
};

class StateNetwork {
public:
    void configure(const PlasmaParams& plasma, const PoissonGrid& grid);
    void zero_sources();
    void add_source(StateId state, std::size_t cell, double dn_dt);
    void advance(double dt, const ElectronRateContext& ctx);
    double density(StateId state, std::size_t cell) const;
    const std::vector<double>& field(StateId state) const;
    double gain_proxy_mean() const;

private:
    PlasmaParams plasma_{};
    int cols_ = 0;
    int rows_ = 0;
    std::vector<std::vector<double>> states_;
    std::vector<std::vector<double>> sources_;
};

}  // namespace demoexcimer
