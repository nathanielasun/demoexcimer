// CIC charge deposition kernel.
//
// One thread per particle. Each particle scatters its (charge * weight / volume)
// into the 4 surrounding grid nodes via cloud-in-cell bilinear weights, using
// atomic_int adds in fixed-point space. The host runs a follow-up `unscale_rho`
// pass to convert the int buffer back to float rho_c_m3.

#include "common.metal"

constant int RHO_FIXED_MAX = 2147483000;
constant int RHO_FIXED_MIN = -2147483000;

inline int clamp_fixed_charge(float v) {
    const float clamped = clamp(v, float(RHO_FIXED_MIN), float(RHO_FIXED_MAX));
    return int(clamped >= 0.0f ? clamped + 0.5f : clamped - 0.5f);
}

inline void atomic_saturating_add(device atomic_int* cell, int delta) {
    int current = atomic_load_explicit(cell, memory_order_relaxed);
    while (true) {
        int next = current;
        if (delta > 0) {
            next = current > RHO_FIXED_MAX - delta ? RHO_FIXED_MAX : current + delta;
        } else if (delta < 0) {
            next = current < RHO_FIXED_MIN - delta ? RHO_FIXED_MIN : current + delta;
        }

        int expected = current;
        if (atomic_compare_exchange_weak_explicit(
                cell, &expected, next, memory_order_relaxed, memory_order_relaxed)) {
            return;
        }
        current = expected;
    }
}

kernel void clear_rho_float(
    device float* rho [[buffer(0)]],
    uint          gid [[thread_position_in_grid]])
{
    rho[gid] = 0.0f;
}

kernel void clear_atomic_int(
    device atomic_int* buf [[buffer(0)]],
    uint                gid [[thread_position_in_grid]])
{
    atomic_store_explicit(&buf[gid], 0, memory_order_relaxed);
}

kernel void deposit_charge_cic_float(
    device const GPUParticle* particles [[buffer(0)]],
    device atomic<float>*     rho       [[buffer(1)]],
    constant GridParams&      grid      [[buffer(2)]],
    constant uint&            n_particles [[buffer(3)]],
    uint                      gid       [[thread_position_in_grid]])
{
    if (gid >= n_particles) return;

    GPUParticle p = particles[gid];
    if (is_neutral_kr(p.species)) return;

    const float node_volume = max(1.0e-30f, grid.dx * grid.dy * grid.thickness_m);
    const float q_per_vol = charge_for(p.species) * p.weight / node_volume;
    const bool periodic = grid.periodic != 0;

    const float gx = grid_coord_from_pos(p.pos_m.x, grid.dx, grid.cols, periodic);
    const float gy = grid_coord_from_pos(p.pos_m.y, grid.dy, grid.rows, periodic);
    const CICStencil stencil = cic_stencil(gx, gy, grid.cols, grid.rows, periodic);

    auto deposit = [&](int ix, int iy, float w) {
        atomic_fetch_add_explicit(
            &rho[iy * grid.cols + ix], q_per_vol * w, memory_order_relaxed);
    };

    deposit(stencil.ix0, stencil.iy0, (1.0f - stencil.tx) * (1.0f - stencil.ty));
    deposit(stencil.ix1, stencil.iy0, stencil.tx         * (1.0f - stencil.ty));
    deposit(stencil.ix0, stencil.iy1, (1.0f - stencil.tx) * stencil.ty);
    deposit(stencil.ix1, stencil.iy1, stencil.tx         * stencil.ty);
}

kernel void deposit_charge_cic(
    device const GPUParticle* particles    [[buffer(0)]],
    device atomic_int*        rho_fixed    [[buffer(1)]],
    constant GridParams&      grid         [[buffer(2)]],
    constant uint&            n_particles  [[buffer(3)]],
    device atomic_uint*       sat_counter  [[buffer(4)]],
    uint                      gid          [[thread_position_in_grid]])
{
    if (gid >= n_particles) return;

    GPUParticle p = particles[gid];
    if (is_neutral_kr(p.species)) return;

    const float node_volume = max(1.0e-30f, grid.dx * grid.dy * grid.thickness_m);
    const float q_per_vol = charge_for(p.species) * p.weight / node_volume;
    const bool periodic = grid.periodic != 0;

    const float gx = grid_coord_from_pos(p.pos_m.x, grid.dx, grid.cols, periodic);
    const float gy = grid_coord_from_pos(p.pos_m.y, grid.dy, grid.rows, periodic);
    const CICStencil stencil = cic_stencil(gx, gy, grid.cols, grid.rows, periodic);

    auto deposit = [&](int ix, int iy, float w) {
        const float v = q_per_vol * w * RHO_FIXED_SCALE;
        const int q = clamp_fixed_charge(v);
        const int before = atomic_load_explicit(&rho_fixed[iy * grid.cols + ix], memory_order_relaxed);
        atomic_saturating_add(&rho_fixed[iy * grid.cols + ix], q);
        const int after = atomic_load_explicit(&rho_fixed[iy * grid.cols + ix], memory_order_relaxed);
        if ((q > 0 && after == RHO_FIXED_MAX && before >= RHO_FIXED_MAX - q) ||
            (q < 0 && after == RHO_FIXED_MIN && before <= RHO_FIXED_MIN - q)) {
            atomic_fetch_add_explicit(sat_counter, 1u, memory_order_relaxed);
        }
    };

    deposit(stencil.ix0, stencil.iy0, (1.0f - stencil.tx) * (1.0f - stencil.ty));
    deposit(stencil.ix1, stencil.iy0, stencil.tx         * (1.0f - stencil.ty));
    deposit(stencil.ix0, stencil.iy1, (1.0f - stencil.tx) * stencil.ty);
    deposit(stencil.ix1, stencil.iy1, stencil.tx         * stencil.ty);
}

kernel void unscale_rho(
    device const atomic_int* rho_fixed [[buffer(0)]],
    device float*            rho       [[buffer(1)]],
    constant uint&           n         [[buffer(2)]],
    uint                     gid       [[thread_position_in_grid]])
{
    if (gid >= n) return;
    int q = atomic_load_explicit(&rho_fixed[gid], memory_order_relaxed);
    rho[gid] = float(q) / RHO_FIXED_SCALE;
}
