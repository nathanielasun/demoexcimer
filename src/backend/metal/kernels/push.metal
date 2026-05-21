// Gather + Higuera-Cary push fused kernel. One thread per particle.

#include "common.metal"

inline float3 cross3(float3 a, float3 b) {
    return float3(a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x);
}
inline float dot3(float3 a, float3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
inline float len2_3(float3 v) { return dot3(v, v); }

inline float3 velocity_from_proper(float3 u) {
    float gamma = sqrt(1.0f + len2_3(u) / (PHYSICAL_C * PHYSICAL_C));
    return u / gamma;
}

inline float2 gather_field(device const float* fx, device const float* fy,
                            float2 pos_m, constant GridParams& grid) {
    const bool periodic = grid.periodic != 0;
    const float gx = grid_coord_from_pos(pos_m.x, grid.dx, grid.cols, periodic);
    const float gy = grid_coord_from_pos(pos_m.y, grid.dy, grid.rows, periodic);
    const CICStencil stencil = cic_stencil(gx, gy, grid.cols, grid.rows, periodic);

    auto sample = [&](device const float* f) -> float {
        return f[stencil.iy0*grid.cols + stencil.ix0] * (1.0f - stencil.tx) * (1.0f - stencil.ty)
             + f[stencil.iy0*grid.cols + stencil.ix1] * stencil.tx         * (1.0f - stencil.ty)
             + f[stencil.iy1*grid.cols + stencil.ix0] * (1.0f - stencil.tx) * stencil.ty
             + f[stencil.iy1*grid.cols + stencil.ix1] * stencil.tx         * stencil.ty;
    };
    return float2(sample(fx), sample(fy));
}

inline float3 plane_wave_component(constant PushParams& pp, float2 pos_m, float t_s) {
    if (!pp.mw_enabled || pp.mw_e0 <= 0.0f) return float3(0.0f);
    float ca = cos(pp.mw_angle);
    float sa = sin(pp.mw_angle);
    float3 major = float3(ca, sa, 0.0f);
    float3 minor = float3(-sa, ca, 0.0f);
    float phase = 2.0f * PI_F * pp.mw_freq_hz * t_s
                  - pp.mw_wave_number * (ca * pos_m.x + sa * pos_m.y)
                  + pp.mw_phase;
    float cp = cos(phase), sp = sin(phase);
    if (pp.mw_polarization == 1) {
        return major * (pp.mw_e0 * cp) + minor * (pp.mw_e0 * sp);
    } else if (pp.mw_polarization == 2) {
        return major * (pp.mw_e0 * cp) + minor * (pp.mw_e0 * pp.mw_ellipticity * sp);
    }
    return major * (pp.mw_e0 * cp);
}

inline float3 drive_electric_at(constant PushParams& pp, float2 pos_m, float t_s) {
    const int mode = pp.drive_mode;
    if (mode == 0 || mode == 1 || mode == 5) {
        return float3(0.0f);
    }
    float3 e = plane_wave_component(pp, pos_m, t_s);
    if (mode == 4) {
        float ca = cos(pp.mw_angle);
        float sa = sin(pp.mw_angle);
        float dx = pos_m.x - pp.beam_center_x;
        float dy = pos_m.y - pp.beam_center_y;
        float r_perp = fabs(-sa * dx + ca * dy);
        float w0 = max(pp.beam_waist_m, 1.0e-12f);
        float envelope = exp(-(r_perp * r_perp) / (w0 * w0));
        e *= envelope;
    }
    return e;
}

inline float3 magnetic_at(device const float* bx, device const float* by, device const float* bz,
                          constant PushParams& pp, constant GridParams& grid, float2 pos_m) {
    if (pp.magnetic_grid == 0) {
        return float3(pp.Bx, pp.By, pp.Bz);
    }
    const bool periodic = grid.periodic != 0;
    const float gx = grid_coord_from_pos(pos_m.x, grid.dx, grid.cols, periodic);
    const float gy = grid_coord_from_pos(pos_m.y, grid.dy, grid.rows, periodic);
    const CICStencil stencil = cic_stencil(gx, gy, grid.cols, grid.rows, periodic);
    auto sample = [&](device const float* f) -> float {
        return f[stencil.iy0*grid.cols + stencil.ix0] * (1.0f - stencil.tx) * (1.0f - stencil.ty)
             + f[stencil.iy0*grid.cols + stencil.ix1] * stencil.tx         * (1.0f - stencil.ty)
             + f[stencil.iy1*grid.cols + stencil.ix0] * (1.0f - stencil.tx) * stencil.ty
             + f[stencil.iy1*grid.cols + stencil.ix1] * stencil.tx         * stencil.ty;
    };
    return float3(sample(bx), sample(by), sample(bz));
}

inline float absorbed_power(constant PushParams& pp, float3 drive_e, float3 self_e,
                            float q, float weight, float3 vel) {
    const int mode = pp.drive_mode;
    if (mode == 2 || mode == 3 || mode == 4) {
        return q * weight * dot3(drive_e, vel);
    }
    if (mode == 1 && pp.include_self_absorbed != 0) {
        return q * weight * dot3(self_e, vel);
    }
    return 0.0f;
}

kernel void gather_and_push(
    device GPUParticle*     particles    [[buffer(0)]],
    device const float*     ex           [[buffer(1)]],
    device const float*     ey           [[buffer(2)]],
    constant GridParams&    grid         [[buffer(3)]],
    constant PushParams&    pp           [[buffer(4)]],
    constant uint&          n            [[buffer(5)]],
    device float*           absorbed_partial [[buffer(6)]],
    device const float*     bx           [[buffer(7)]],
    device const float*     by           [[buffer(8)]],
    device const float*     bz           [[buffer(9)]],
    uint                    gid          [[thread_position_in_grid]])
{
    if (gid >= n) {
        if (gid < n + 1024) absorbed_partial[gid] = 0.0f;
        return;
    }

    GPUParticle p = particles[gid];
    if (is_neutral_kr(p.species)) {
        absorbed_partial[gid] = 0.0f;
        return;
    }

    float3 drive_e = drive_electric_at(pp, p.pos_m, pp.t_s);
    float2 self2 = gather_field(ex, ey, p.pos_m, grid);
    float3 self_e = float3(self2.x, self2.y, 0.0f);
    float3 E = float3(self_e.x + drive_e.x, self_e.y + drive_e.y, drive_e.z);

    float q = charge_for(p.species);
    float m = mass_for(p.species);
    float qm = q / m;
    float half_dt_qm = 0.5f * pp.dt_s * qm;
    float3 E_half = E * half_dt_qm;
    float3 u_minus = p.proper_vel_m_s + E_half;
    float3 u_minus_over_c = u_minus / PHYSICAL_C;
    float gamma_minus = sqrt(1.0f + len2_3(u_minus_over_c));

    float3 B = magnetic_at(bx, by, bz, pp, grid, p.pos_m);
    float3 b = B * half_dt_qm;
    float b2 = len2_3(b);
    float bdotu = dot3(b, u_minus_over_c);
    float gm2 = gamma_minus * gamma_minus;
    float sigma_v = gm2 - b2;
    float gn2 = 0.5f * (sigma_v + sqrt(max(0.0f, sigma_v*sigma_v + 4.0f * (b2 + bdotu*bdotu))));
    float gamma_new = sqrt(max(gn2, 1.0e-24f));

    float3 t_vec = b / gamma_new;
    float3 u_prime = u_minus + cross3(u_minus, t_vec);
    float3 s_vec = t_vec * (2.0f / (1.0f + len2_3(t_vec)));
    float3 u_plus = u_minus + cross3(u_prime, s_vec);

    p.proper_vel_m_s = u_plus + E_half;
    p.vel_m_s = velocity_from_proper(p.proper_vel_m_s);
    p.pos_m += float2(p.vel_m_s.x, p.vel_m_s.y) * pp.dt_s;

    particles[gid] = p;
    absorbed_partial[gid] = absorbed_power(pp, drive_e, self_e, q, p.weight, p.vel_m_s);
}

kernel void reduce_partial(
    device const float* input    [[buffer(0)]],
    device float*       partials [[buffer(1)]],
    constant uint&      n        [[buffer(2)]],
    threadgroup float*  shared   [[threadgroup(0)]],
    uint                gid      [[thread_position_in_grid]],
    uint                lid      [[thread_position_in_threadgroup]],
    uint                tg_size  [[threads_per_threadgroup]],
    uint                tg_id    [[threadgroup_position_in_grid]])
{
    shared[lid] = (gid < n) ? input[gid] : 0.0f;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint stride = tg_size / 2; stride > 0; stride >>= 1) {
        if (lid < stride) shared[lid] += shared[lid + stride];
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    if (lid == 0) partials[tg_id] = shared[0];
}
