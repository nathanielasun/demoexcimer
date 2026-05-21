#include "demoexcimer/chemistry/state_network.h"

#include <algorithm>
#include <cmath>

namespace demoexcimer {

void StateNetwork::configure(const PlasmaParams& plasma, const PoissonGrid& grid) {
    plasma_ = plasma;
    cols_ = grid.cols;
    rows_ = grid.rows;
    const std::size_t n =
        static_cast<std::size_t>(cols_) * static_cast<std::size_t>(rows_);
    states_.assign(static_cast<int>(StateId::StateCount), std::vector<double>(n, 0.0));
    sources_.assign(static_cast<int>(StateId::StateCount), std::vector<double>(n, 0.0));
}

void StateNetwork::zero_sources() {
    for (auto& s : sources_) {
        std::fill(s.begin(), s.end(), 0.0);
    }
}

void StateNetwork::add_source(StateId state, std::size_t cell, double dn_dt) {
    const int idx = static_cast<int>(state);
    if (idx < 0 || idx >= static_cast<int>(StateId::StateCount)) {
        return;
    }
    if (cell < sources_[idx].size()) {
        sources_[idx][cell] += dn_dt;
    }
}

void StateNetwork::advance(double dt, const ElectronRateContext& ctx) {
    if (dt <= 0.0 || states_.empty()) {
        return;
    }
    const double kr_pool = plasma_.kr_pooling_rate_m6_s;
    const double quench = plasma_.krf_quench_rate_m3_s;
    const double g_stim = plasma_.stimulated_emission_coeff;

    for (int s = 0; s < static_cast<int>(StateId::StateCount); ++s) {
        for (std::size_t c = 0; c < states_[s].size(); ++c) {
            states_[s][c] += sources_[s][c] * dt;
            sources_[s][c] = 0.0;
        }
    }

    const auto& kr1 = states_[static_cast<int>(StateId::Kr1_metastable)];
    auto& kr2 = states_[static_cast<int>(StateId::Kr2_resonant)];
    auto& kr2exc = states_[static_cast<int>(StateId::Kr2exc_dimer)];
    auto& b = states_[static_cast<int>(StateId::KrF_B)];
    auto& x = states_[static_cast<int>(StateId::KrF_X)];

    for (std::size_t c = 0; c < kr1.size(); ++c) {
        const double ne = c < ctx.n_e_m3.size() ? ctx.n_e_m3[c] : 0.0;
        (void)ne;
        const double pool = kr_pool * kr1[c] * kr1[c];
        kr2exc[c] += pool * dt;
        kr2[c] *= std::max(0.0, 1.0 - 1.0e9 * dt);
        const double form = 1.0e-15 * kr2exc[c];
        b[c] += form * dt;
        kr2exc[c] = std::max(0.0, kr2exc[c] - form * dt);
        const double q = quench * b[c];
        x[c] += q * dt;
        b[c] = std::max(0.0, b[c] - q * dt);
        const double gain = g_stim * std::max(0.0, b[c] - x[c]);
        b[c] = std::max(0.0, b[c] - gain * dt);
    }
}

double StateNetwork::density(StateId state, std::size_t cell) const {
    const int idx = static_cast<int>(state);
    if (idx < 0 || idx >= static_cast<int>(StateId::StateCount) || cell >= states_[idx].size()) {
        return 0.0;
    }
    return states_[idx][cell];
}

const std::vector<double>& StateNetwork::field(StateId state) const {
    const int idx = static_cast<int>(state);
    static const std::vector<double> empty;
    if (idx < 0 || idx >= static_cast<int>(StateId::StateCount)) {
        return empty;
    }
    return states_[idx];
}

double StateNetwork::gain_proxy_mean() const {
    const auto& b = states_[static_cast<int>(StateId::KrF_B)];
    const auto& x = states_[static_cast<int>(StateId::KrF_X)];
    if (b.empty()) {
        return 0.0;
    }
    double sum = 0.0;
    for (std::size_t i = 0; i < b.size(); ++i) {
        sum += b[i] - x[i];
    }
    return sum / static_cast<double>(b.size());
}

}  // namespace demoexcimer
