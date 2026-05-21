#pragma once

#include <vector>

#include "demoexcimer/core/math.h"

namespace demoexcimer {

struct MagneticGrid {
    int cols = 33;
    int rows = 33;
    double width_m = 1.0e-6;
    double height_m = 1.0e-6;

    std::vector<double> bx_t;
    std::vector<double> by_t;
    std::vector<double> bz_t;

    void configure(int cols_, int rows_, double width_m_, double height_m_);
    void fill_uniform(double bx, double by, double bz);
    Vec3 field_at(const Vec2& pos_m) const;

private:
    std::size_t index(int ix, int iy) const;
    double dx() const;
    double dy() const;
};

}  // namespace demoexcimer
