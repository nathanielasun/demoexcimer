#include "common.metal"

struct BoundaryParams {
    int   mode;           // 0 reflective, 1 torus
    float bounce;
    float width_m;
    float height_m;
};

inline float wrap_pos(float value, float extent) {
    if (extent <= 0.0f) return 0.0f;
    float v = fmod(value, extent);
    if (v < 0.0f) v += extent;
    return v;
}

kernel void apply_boundaries(
    device GPUParticle*      particles [[buffer(0)]],
    constant BoundaryParams& params  [[buffer(1)]],
    constant uint&           n       [[buffer(2)]],
    uint                     gid     [[thread_position_in_grid]])
{
    if (gid >= n) return;

    GPUParticle p = particles[gid];
    if (is_neutral_kr(p.species)) return;

    if (params.mode == 1) {
        p.pos_m.x = wrap_pos(p.pos_m.x, params.width_m);
        p.pos_m.y = wrap_pos(p.pos_m.y, params.height_m);
        particles[gid] = p;
        return;
    }

    const float min_x = 0.0f;
    const float min_y = 0.0f;
    const float max_x = params.width_m;
    const float max_y = params.height_m;

    if (p.pos_m.x < min_x) {
        p.pos_m.x = min_x;
        p.proper_vel_m_s.x *= -params.bounce;
        const float gamma = sqrt(1.0f + len2_3f(p.proper_vel_m_s) / (PHYSICAL_C * PHYSICAL_C));
        p.vel_m_s = p.proper_vel_m_s / gamma;
    }
    if (p.pos_m.x > max_x) {
        p.pos_m.x = max_x;
        p.proper_vel_m_s.x *= -params.bounce;
        const float gamma = sqrt(1.0f + len2_3f(p.proper_vel_m_s) / (PHYSICAL_C * PHYSICAL_C));
        p.vel_m_s = p.proper_vel_m_s / gamma;
    }
    if (p.pos_m.y < min_y) {
        p.pos_m.y = min_y;
        p.proper_vel_m_s.y *= -params.bounce;
        const float gamma = sqrt(1.0f + len2_3f(p.proper_vel_m_s) / (PHYSICAL_C * PHYSICAL_C));
        p.vel_m_s = p.proper_vel_m_s / gamma;
    }
    if (p.pos_m.y > max_y) {
        p.pos_m.y = max_y;
        p.proper_vel_m_s.y *= -params.bounce;
        const float gamma = sqrt(1.0f + len2_3f(p.proper_vel_m_s) / (PHYSICAL_C * PHYSICAL_C));
        p.vel_m_s = p.proper_vel_m_s / gamma;
    }

    particles[gid] = p;
}
