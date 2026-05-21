#pragma once

#include <vector>

#include "demoexcimer/core/math.h"
#include "demoexcimer/core/particle.h"

namespace demoexcimer {

struct NeutralDensityGrid {
    int cols = 33;
    int rows = 33;
    double width_m = 1.0e-6;
    double height_m = 1.0e-6;

    std::vector<double> n_kr0_m3;

    void configure(int cols_, int rows_, double width_m_, double height_m_);
    void fill_uniform(double n0_m3);
    void deposit_from_macros(const std::vector<Particle>& particles, bool periodic);
    double sample_at(const Vec2& pos_m) const;
    double cell_density(int ix, int iy) const;
    bool has_spatial_variation(double ratio_tol = 1.01) const;

private:
    std::size_t index(int ix, int iy) const;
    double dx() const;
    double dy() const;
};

}  // namespace demoexcimer
