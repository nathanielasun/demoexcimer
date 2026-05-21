#include "demoexcimer/fields/neutral_field.h"

#include <algorithm>
#include <cmath>

#include "demoexcimer/core/math.h"
#include "demoexcimer/core/species.h"

namespace demoexcimer {

void NeutralDensityGrid::configure(int cols_, int rows_, double width_m_, double height_m_) {
    cols = std::max(3, cols_);
    rows = std::max(3, rows_);
    width_m = std::max(width_m_, 1.0e-12);
    height_m = std::max(height_m_, 1.0e-12);
    n_kr0_m3.assign(static_cast<std::size_t>(cols) * static_cast<std::size_t>(rows), 0.0);
}

void NeutralDensityGrid::fill_uniform(double n0_m3) {
    std::fill(n_kr0_m3.begin(), n_kr0_m3.end(), std::max(0.0, n0_m3));
}

double NeutralDensityGrid::dx() const {
    return cols > 1 ? width_m / static_cast<double>(cols - 1) : width_m;
}

double NeutralDensityGrid::dy() const {
    return rows > 1 ? height_m / static_cast<double>(rows - 1) : height_m;
}

std::size_t NeutralDensityGrid::index(int ix, int iy) const {
    return static_cast<std::size_t>(iy) * static_cast<std::size_t>(cols) +
        static_cast<std::size_t>(ix);
}

double NeutralDensityGrid::cell_density(int ix, int iy) const {
    if (n_kr0_m3.empty()) {
        return 0.0;
    }
    ix = std::clamp(ix, 0, cols - 1);
    iy = std::clamp(iy, 0, rows - 1);
    return n_kr0_m3[index(ix, iy)];
}

double NeutralDensityGrid::sample_at(const Vec2& pos_m) const {
    if (n_kr0_m3.empty()) {
        return 0.0;
    }
    const double gx = clamp_value(pos_m.x / dx(), 0.0, static_cast<double>(cols - 1));
    const double gy = clamp_value(pos_m.y / dy(), 0.0, static_cast<double>(rows - 1));
    const int ix0 = std::min(cols - 2, std::max(0, static_cast<int>(std::floor(gx))));
    const int iy0 = std::min(rows - 2, std::max(0, static_cast<int>(std::floor(gy))));
    const int ix1 = ix0 + 1;
    const int iy1 = iy0 + 1;
    const double tx = gx - static_cast<double>(ix0);
    const double ty = gy - static_cast<double>(iy0);

    return n_kr0_m3[index(ix0, iy0)] * (1.0 - tx) * (1.0 - ty) +
        n_kr0_m3[index(ix1, iy0)] * tx * (1.0 - ty) +
        n_kr0_m3[index(ix0, iy1)] * (1.0 - tx) * ty +
        n_kr0_m3[index(ix1, iy1)] * tx * ty;
}

bool NeutralDensityGrid::has_spatial_variation(double ratio_tol) const {
    if (n_kr0_m3.empty()) {
        return false;
    }
    double min_n = n_kr0_m3.front();
    double max_n = n_kr0_m3.front();
    for (double n : n_kr0_m3) {
        if (!std::isfinite(n)) {
            continue;
        }
        min_n = std::min(min_n, n);
        max_n = std::max(max_n, n);
    }
    if (max_n <= 0.0) {
        return false;
    }
    return min_n <= 0.0 || (max_n / std::max(min_n, 1.0e-30)) > ratio_tol;
}

void NeutralDensityGrid::deposit_from_macros(
    const std::vector<Particle>& particles,
    bool periodic) {
    if (n_kr0_m3.empty()) {
        return;
    }
    std::fill(n_kr0_m3.begin(), n_kr0_m3.end(), 0.0);
    const double cell_vol = dx() * dy() * 1.0;  // slab thickness applied externally
    if (cell_vol <= 0.0) {
        return;
    }
    for (const auto& p : particles) {
        if (p.species != Species::NeutralKr || p.weight <= 0.0) {
            continue;
        }
        const double gx = clamp_value(p.pos_m.x / dx(), 0.0, static_cast<double>(cols - 1));
        const double gy = clamp_value(p.pos_m.y / dy(), 0.0, static_cast<double>(rows - 1));
        int ix0 = std::min(cols - 2, std::max(0, static_cast<int>(std::floor(gx))));
        int iy0 = std::min(rows - 2, std::max(0, static_cast<int>(std::floor(gy))));
        int ix1 = ix0 + 1;
        int iy1 = iy0 + 1;
        if (periodic) {
            ix0 %= cols;
            iy0 %= rows;
            ix1 %= cols;
            iy1 %= rows;
        }
        const double tx = gx - std::floor(gx);
        const double ty = gy - std::floor(gy);
        const double n = p.weight / cell_vol;
        n_kr0_m3[index(ix0, iy0)] += n * (1.0 - tx) * (1.0 - ty);
        n_kr0_m3[index(ix1, iy0)] += n * tx * (1.0 - ty);
        n_kr0_m3[index(ix0, iy1)] += n * (1.0 - tx) * ty;
        n_kr0_m3[index(ix1, iy1)] += n * tx * ty;
    }
}

}  // namespace demoexcimer
