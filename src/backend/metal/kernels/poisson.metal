// Red-black SOR Poisson solver kernels.
//
// Standard SOR has data dependencies that prevent parallelization. Red-black
// coloring splits the grid into two interleaved sets; each color is updated
// reading only the other color, which is safe to do in parallel. Two kernel
// dispatches per SOR iteration.
//
// For non-periodic boundaries phi at the edges stays 0 (Dirichlet) — we just
// skip them by clamping the iteration range. For periodic ("torus") we wrap
// neighbor indices.

#include "common.metal"

struct PoissonParams {
    float omega;
    int   periodic;       // 0 = Dirichlet, 1 = periodic
    float mean_rho;       // subtracted only when periodic (charge neutrality)
};

inline int wrap(int v, int n) {
    int r = v % n;
    return r < 0 ? r + n : r;
}

// One thread per grid cell of the given color.
// color: 0 = red ((ix+iy) even), 1 = black (odd)
kernel void poisson_sor_color(
    device float*           phi      [[buffer(0)]],
    device const float*     rho      [[buffer(1)]],
    constant GridParams&    grid     [[buffer(2)]],
    constant PoissonParams& pp       [[buffer(3)]],
    constant int&           color    [[buffer(4)]],
    uint2                   gid      [[thread_position_in_grid]])
{
    int ix = int(gid.x);
    int iy = int(gid.y);
    if (ix >= grid.cols || iy >= grid.rows) return;
    if (((ix + iy) & 1) != color) return;
    if (!pp.periodic) {
        if (ix == 0 || iy == 0 || ix == grid.cols - 1 || iy == grid.rows - 1) {
            phi[iy * grid.cols + ix] = 0.0f;
            return;
        }
    }

    int ix_m, ix_p, iy_m, iy_p;
    if (pp.periodic) {
        ix_m = wrap(ix - 1, grid.cols);
        ix_p = wrap(ix + 1, grid.cols);
        iy_m = wrap(iy - 1, grid.rows);
        iy_p = wrap(iy + 1, grid.rows);
    } else {
        ix_m = max(0, ix - 1);
        ix_p = min(grid.cols - 1, ix + 1);
        iy_m = max(0, iy - 1);
        iy_p = min(grid.rows - 1, iy + 1);
    }

    const int idx = iy * grid.cols + ix;
    const float dx2 = grid.dx * grid.dx;
    const float dy2 = grid.dy * grid.dy;
    const float denom = 2.0f * (dx2 + dy2);
    const float rho_eff = pp.periodic ? (rho[idx] - pp.mean_rho) : rho[idx];
    const float solved = (
        (phi[iy * grid.cols + ix_m] + phi[iy * grid.cols + ix_p]) * dy2 +
        (phi[iy_m * grid.cols + ix] + phi[iy_p * grid.cols + ix]) * dx2 +
        (rho_eff / VACUUM_PERMITTIVITY) * dx2 * dy2
    ) / denom;
    const float prev = phi[idx];
    phi[idx] = prev + pp.omega * (solved - prev);
}

// Compute mean_rho for periodic case. Two-stage reduction: per-threadgroup
// partial sums, then host or follow-up kernel does final divide.
kernel void rho_partial_sum(
    device const float* rho       [[buffer(0)]],
    device float*       partials  [[buffer(1)]],
    constant uint&      n         [[buffer(2)]],
    threadgroup float*  shared    [[threadgroup(0)]],
    uint                gid       [[thread_position_in_grid]],
    uint                lid       [[thread_position_in_threadgroup]],
    uint                tg_size   [[threads_per_threadgroup]],
    uint                tg_id     [[threadgroup_position_in_grid]])
{
    shared[lid] = (gid < n) ? rho[gid] : 0.0f;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint stride = tg_size / 2; stride > 0; stride >>= 1) {
        if (lid < stride) shared[lid] += shared[lid + stride];
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    if (lid == 0) partials[tg_id] = shared[0];
}

// Track max |Δφ| on the final SOR sweep (when track_delta != 0).
kernel void poisson_sor_color_delta(
    device float*           phi      [[buffer(0)]],
    device const float*     rho      [[buffer(1)]],
    constant GridParams&    grid     [[buffer(2)]],
    constant PoissonParams& pp       [[buffer(3)]],
    constant int&           color    [[buffer(4)]],
    device atomic_uint*     max_delta_bits [[buffer(5)]],
    uint2                   gid      [[thread_position_in_grid]])
{
    int ix = int(gid.x);
    int iy = int(gid.y);
    if (ix >= grid.cols || iy >= grid.rows) return;
    if (((ix + iy) & 1) != color) return;
    if (!pp.periodic) {
        if (ix == 0 || iy == 0 || ix == grid.cols - 1 || iy == grid.rows - 1) {
            phi[iy * grid.cols + ix] = 0.0f;
            return;
        }
    }

    int ix_m, ix_p, iy_m, iy_p;
    if (pp.periodic) {
        ix_m = wrap(ix - 1, grid.cols);
        ix_p = wrap(ix + 1, grid.cols);
        iy_m = wrap(iy - 1, grid.rows);
        iy_p = wrap(iy + 1, grid.rows);
    } else {
        ix_m = max(0, ix - 1);
        ix_p = min(grid.cols - 1, ix + 1);
        iy_m = max(0, iy - 1);
        iy_p = min(grid.rows - 1, iy + 1);
    }

    const int idx = iy * grid.cols + ix;
    const float dx2 = grid.dx * grid.dx;
    const float dy2 = grid.dy * grid.dy;
    const float denom = 2.0f * (dx2 + dy2);
    const float rho_eff = pp.periodic ? (rho[idx] - pp.mean_rho) : rho[idx];
    const float solved = (
        (phi[iy * grid.cols + ix_m] + phi[iy * grid.cols + ix_p]) * dy2 +
        (phi[iy_m * grid.cols + ix] + phi[iy_p * grid.cols + ix]) * dx2 +
        (rho_eff / VACUUM_PERMITTIVITY) * dx2 * dy2
    ) / denom;
    const float prev = phi[idx];
    const float updated = prev + pp.omega * (solved - prev);
    const float delta = fabs(updated - prev);
    phi[idx] = updated;
    const uint bits = as_type<uint>(delta);
    atomic_fetch_max_explicit(max_delta_bits, bits, memory_order_relaxed);
}
