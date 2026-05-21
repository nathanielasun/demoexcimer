#include "demoexcimer/fields/magnetic_grid.h"

#include <algorithm>
#include <cmath>

#include "demoexcimer/core/math.h"

namespace demoexcimer {

void MagneticGrid::configure(int cols_, int rows_, double width_m_, double height_m_) {
    cols = std::max(3, cols_);
    rows = std::max(3, rows_);
    width_m = std::max(width_m_, 1.0e-12);
    height_m = std::max(height_m_, 1.0e-12);
    const std::size_t n = static_cast<std::size_t>(cols) * static_cast<std::size_t>(rows);
    bx_t.assign(n, 0.0);
    by_t.assign(n, 0.0);
    bz_t.assign(n, 0.0);
}

void MagneticGrid::fill_uniform(double bx, double by, double bz) {
    std::fill(bx_t.begin(), bx_t.end(), bx);
    std::fill(by_t.begin(), by_t.end(), by);
    std::fill(bz_t.begin(), bz_t.end(), bz);
}

double MagneticGrid::dx() const {
    return cols > 1 ? width_m / static_cast<double>(cols - 1) : width_m;
}

double MagneticGrid::dy() const {
    return rows > 1 ? height_m / static_cast<double>(rows - 1) : height_m;
}

std::size_t MagneticGrid::index(int ix, int iy) const {
    return static_cast<std::size_t>(iy) * static_cast<std::size_t>(cols) +
        static_cast<std::size_t>(ix);
}

Vec3 MagneticGrid::field_at(const Vec2& pos_m) const {
    if (bx_t.empty()) {
        return {};
    }
    const double gx = clamp_value(pos_m.x / dx(), 0.0, static_cast<double>(cols - 1));
    const double gy = clamp_value(pos_m.y / dy(), 0.0, static_cast<double>(rows - 1));
    const int ix0 = std::min(cols - 2, std::max(0, static_cast<int>(std::floor(gx))));
    const int iy0 = std::min(rows - 2, std::max(0, static_cast<int>(std::floor(gy))));
    const int ix1 = ix0 + 1;
    const int iy1 = iy0 + 1;
    const double tx = gx - static_cast<double>(ix0);
    const double ty = gy - static_cast<double>(iy0);

    auto sample = [&](const std::vector<double>& f) {
        return f[index(ix0, iy0)] * (1.0 - tx) * (1.0 - ty) +
            f[index(ix1, iy0)] * tx * (1.0 - ty) +
            f[index(ix0, iy1)] * (1.0 - tx) * ty +
            f[index(ix1, iy1)] * tx * ty;
    };
    return {sample(bx_t), sample(by_t), sample(bz_t)};
}

}  // namespace demoexcimer
