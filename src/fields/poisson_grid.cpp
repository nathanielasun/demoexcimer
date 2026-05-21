#include "demoexcimer/fields/poisson_grid.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>

#include "demoexcimer/core/constants.h"
#include "demoexcimer/core/math.h"

namespace demoexcimer {

namespace {

constexpr int kMinGridExtent = 3;
constexpr int kMaxGridExtent = 16384;
constexpr std::size_t kMaxGridNodes = 16u * 1024u * 1024u;

int wrap_index(int v, int n) {
    int r = v % n;
    if (r < 0) {
        r += n;
    }
    return r;
}

double grid_coord_from_pos(double pos_m, double cell_size, int n, bool periodic) {
    if (cell_size <= 0.0 || n <= 1) {
        return 0.0;
    }
    double g = pos_m / cell_size;
    if (periodic) {
        const double span = cell_size * static_cast<double>(n - 1);
        if (span > 0.0) {
            g = std::fmod(g, static_cast<double>(n - 1));
            if (g < 0.0) {
                g += static_cast<double>(n - 1);
            }
        }
        return g;
    }
    return clamp_value(g, 0.0, static_cast<double>(n - 1));
}

struct CicStencil {
    int ix0 = 0;
    int iy0 = 0;
    int ix1 = 0;
    int iy1 = 0;
    double tx = 0.0;
    double ty = 0.0;
};

CicStencil cic_stencil(double gx, double gy, int cols, int rows, bool periodic) {
    CicStencil s{};
    if (periodic) {
        const int ix_f = static_cast<int>(std::floor(gx));
        const int iy_f = static_cast<int>(std::floor(gy));
        s.ix0 = wrap_index(ix_f, cols);
        s.iy0 = wrap_index(iy_f, rows);
        s.ix1 = wrap_index(ix_f + 1, cols);
        s.iy1 = wrap_index(iy_f + 1, rows);
        s.tx = gx - static_cast<double>(ix_f);
        s.ty = gy - static_cast<double>(iy_f);
        if (s.tx < 0.0) s.tx += 1.0;
        if (s.ty < 0.0) s.ty += 1.0;
        return s;
    }

    s.ix0 = std::min(cols - 2, std::max(0, static_cast<int>(std::floor(gx))));
    s.iy0 = std::min(rows - 2, std::max(0, static_cast<int>(std::floor(gy))));
    s.ix1 = s.ix0 + 1;
    s.iy1 = s.iy0 + 1;
    s.tx = gx - static_cast<double>(s.ix0);
    s.ty = gy - static_cast<double>(s.iy0);
    return s;
}

void clamp_grid_extents(int& cols, int& rows) {
    cols = std::clamp(cols, kMinGridExtent, kMaxGridExtent);
    rows = std::clamp(rows, kMinGridExtent, kMaxGridExtent);

    if (static_cast<std::size_t>(cols) <=
        kMaxGridNodes / static_cast<std::size_t>(rows)) {
        return;
    }

    if (cols >= rows) {
        cols = static_cast<int>(std::max<std::size_t>(
            kMinGridExtent, kMaxGridNodes / static_cast<std::size_t>(rows)));
    } else {
        rows = static_cast<int>(std::max<std::size_t>(
            kMinGridExtent, kMaxGridNodes / static_cast<std::size_t>(cols)));
    }
}

}  // namespace

void PoissonGrid::configure(int cols_, int rows_, double width_m_, double height_m_, double thickness_m_) {
    cols = cols_;
    rows = rows_;
    clamp_grid_extents(cols, rows);
    width_m = positive_or_default(width_m_, 1.0e-6);
    height_m = positive_or_default(height_m_, 1.0e-6);
    thickness_m = positive_or_default(thickness_m_, 1.0e-6);
    const std::size_t n = static_cast<std::size_t>(cols) * static_cast<std::size_t>(rows);
    rho_c_m3.assign(n, 0.0);
    phi_v.assign(n, 0.0);
    ex_v_m.assign(n, 0.0);
    ey_v_m.assign(n, 0.0);
    invalidate_poisson_solver_state();
}

double PoissonGrid::dx() const {
    return width_m / static_cast<double>(std::max(1, cols - 1));
}

double PoissonGrid::dy() const {
    return height_m / static_cast<double>(std::max(1, rows - 1));
}

double PoissonGrid::node_volume() const {
    return std::max(1.0e-30, dx() * dy() * thickness_m);
}

void PoissonGrid::clear_charge() {
    std::fill(rho_c_m3.begin(), rho_c_m3.end(), 0.0);
}

void PoissonGrid::invalidate_poisson_solver_state() {
    poisson_boundary_mode_ = -1;
}

bool PoissonGrid::prepare_poisson_solve(bool periodic) {
    const int mode = periodic ? 1 : 0;
    const bool mode_changed = poisson_boundary_mode_ != mode;
    if (mode_changed && !phi_v.empty()) {
        std::fill(phi_v.begin(), phi_v.end(), 0.0);
        std::fill(ex_v_m.begin(), ex_v_m.end(), 0.0);
        std::fill(ey_v_m.begin(), ey_v_m.end(), 0.0);
    }
    poisson_boundary_mode_ = mode;
    return mode_changed;
}

void PoissonGrid::deposit_charge_cic(const Vec2& pos_m, double charge_c, bool periodic) {
    if (rho_c_m3.empty()) {
        return;
    }

    const double gx = grid_coord_from_pos(pos_m.x, dx(), cols, periodic);
    const double gy = grid_coord_from_pos(pos_m.y, dy(), rows, periodic);
    const CicStencil s = cic_stencil(gx, gy, cols, rows, periodic);
    const double scale = charge_c / node_volume();

    rho_c_m3[index(s.ix0, s.iy0)] += scale * (1.0 - s.tx) * (1.0 - s.ty);
    rho_c_m3[index(s.ix1, s.iy0)] += scale * s.tx * (1.0 - s.ty);
    rho_c_m3[index(s.ix0, s.iy1)] += scale * (1.0 - s.tx) * s.ty;
    rho_c_m3[index(s.ix1, s.iy1)] += scale * s.tx * s.ty;
}

double PoissonGrid::solve_potential(bool periodic, int iterations, double omega) {
    return solve_potential(periodic, iterations, omega, ElectrodeConfig{});
}

double PoissonGrid::solve_potential(bool periodic, int iterations, double omega,
                                    const ElectrodeConfig& electrodes) {
    if (rho_c_m3.empty()) {
        return 0.0;
    }

    prepare_poisson_solve(periodic);

    iterations = std::max(1, iterations);
    omega = clamp_value(omega, 1.0, 1.95);
    const double dx2 = dx() * dx();
    const double dy2 = dy() * dy();
    const double denom = 2.0 * (dx2 + dy2);
    double mean_rho = 0.0;

    if (periodic) {
        mean_rho = std::accumulate(rho_c_m3.begin(), rho_c_m3.end(), 0.0) /
            static_cast<double>(rho_c_m3.size());
    } else if (electrodes.enabled) {
        const int left = std::clamp(electrodes.left_col, 0, cols - 1);
        const int right = std::clamp(
            electrodes.right_col < 0 ? cols - 1 : electrodes.right_col, 0, cols - 1);
        for (int iy = 0; iy < rows; ++iy) {
            phi_v[index(left, iy)] = electrodes.left_phi_v;
            phi_v[index(right, iy)] = electrodes.right_phi_v;
        }
        for (int ix = 0; ix < cols; ++ix) {
            phi_v[index(ix, 0)] = 0.0;
            phi_v[index(ix, rows - 1)] = 0.0;
        }
        for (int iy = 1; iy < rows - 1; ++iy) {
            if (left + 1 < right) {
                for (int ix = left + 1; ix < right; ++ix) {
                    phi_v[index(ix, iy)] = 0.0;
                }
            }
        }
    } else {
        for (int ix = 0; ix < cols; ++ix) {
            phi_v[index(ix, 0)] = 0.0;
            phi_v[index(ix, rows - 1)] = 0.0;
        }
        for (int iy = 0; iy < rows; ++iy) {
            phi_v[index(0, iy)] = 0.0;
            phi_v[index(cols - 1, iy)] = 0.0;
        }
    }

    double max_delta = 0.0;
    for (int iter = 0; iter < iterations; ++iter) {
        max_delta = 0.0;
        const int y_begin = periodic ? 0 : 1;
        const int y_end = periodic ? rows : rows - 1;
        const int x_begin = periodic ? 0 : 1;
        const int x_end = periodic ? cols : cols - 1;

        for (int iy = y_begin; iy < y_end; ++iy) {
            const int iy_m = periodic ? (iy + rows - 1) % rows : iy - 1;
            const int iy_p = periodic ? (iy + 1) % rows : iy + 1;
            for (int ix = x_begin; ix < x_end; ++ix) {
                if (!periodic && electrodes.enabled) {
                    const int left = std::clamp(electrodes.left_col, 0, cols - 1);
                    const int right = std::clamp(
                        electrodes.right_col < 0 ? cols - 1 : electrodes.right_col, 0, cols - 1);
                    if (ix == left || ix == right) {
                        continue;
                    }
                }
                const int ix_m = periodic ? (ix + cols - 1) % cols : ix - 1;
                const int ix_p = periodic ? (ix + 1) % cols : ix + 1;
                const int idx = index(ix, iy);
                const double rho = rho_c_m3[idx] - mean_rho;
                const double solved = (
                    (phi_v[index(ix_m, iy)] + phi_v[index(ix_p, iy)]) * dy2 +
                    (phi_v[index(ix, iy_m)] + phi_v[index(ix, iy_p)]) * dx2 +
                    (rho / VACUUM_PERMITTIVITY) * dx2 * dy2
                ) / denom;
                const double updated = phi_v[idx] + omega * (solved - phi_v[idx]);
                max_delta = std::max(max_delta, std::abs(updated - phi_v[idx]));
                phi_v[idx] = updated;
            }
        }
    }

    compute_electric_field(periodic);
    return max_delta;
}

void PoissonGrid::compute_electric_field(bool periodic) {
    if (phi_v.empty()) {
        return;
    }

    const double inv_2dx = 1.0 / (2.0 * dx());
    const double inv_2dy = 1.0 / (2.0 * dy());

    for (int iy = 0; iy < rows; ++iy) {
        for (int ix = 0; ix < cols; ++ix) {
            int ix_m = ix - 1;
            int ix_p = ix + 1;
            int iy_m = iy - 1;
            int iy_p = iy + 1;

            if (periodic) {
                ix_m = (ix + cols - 1) % cols;
                ix_p = (ix + 1) % cols;
                iy_m = (iy + rows - 1) % rows;
                iy_p = (iy + 1) % rows;
            } else {
                ix_m = std::max(0, ix_m);
                ix_p = std::min(cols - 1, ix_p);
                iy_m = std::max(0, iy_m);
                iy_p = std::min(rows - 1, iy_p);
            }

            const double dphi_dx = (phi_v[index(ix_p, iy)] - phi_v[index(ix_m, iy)]) *
                (ix_p == ix_m ? 0.0 : inv_2dx * (periodic || (ix > 0 && ix + 1 < cols) ? 1.0 : 2.0));
            const double dphi_dy = (phi_v[index(ix, iy_p)] - phi_v[index(ix, iy_m)]) *
                (iy_p == iy_m ? 0.0 : inv_2dy * (periodic || (iy > 0 && iy + 1 < rows) ? 1.0 : 2.0));

            ex_v_m[index(ix, iy)] = -dphi_dx;
            ey_v_m[index(ix, iy)] = -dphi_dy;
        }
    }
}

Vec2 PoissonGrid::field_at(const Vec2& pos_m) const {
    return field_at(pos_m, periodic_fields());
}

Vec2 PoissonGrid::field_at(const Vec2& pos_m, bool periodic) const {
    if (ex_v_m.empty()) {
        return {};
    }

    const double gx = grid_coord_from_pos(pos_m.x, dx(), cols, periodic);
    const double gy = grid_coord_from_pos(pos_m.y, dy(), rows, periodic);
    const CicStencil s = cic_stencil(gx, gy, cols, rows, periodic);

    auto sample = [&](const std::vector<double>& values) {
        return values[index(s.ix0, s.iy0)] * (1.0 - s.tx) * (1.0 - s.ty) +
            values[index(s.ix1, s.iy0)] * s.tx * (1.0 - s.ty) +
            values[index(s.ix0, s.iy1)] * (1.0 - s.tx) * s.ty +
            values[index(s.ix1, s.iy1)] * s.tx * s.ty;
    };

    return {sample(ex_v_m), sample(ey_v_m)};
}

}  // namespace demoexcimer
