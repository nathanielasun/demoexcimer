#include "common.metal"

constant int MCC_LUT_BINS = 512;
constant float MCC_LUT_EMAX_EV = 500.0f;
constant float KR_EXCITATION_EV_F = 9.9f;

struct MccParamsGPU {
    float dt_s;
    float neutral_density_m3;
    float inv_volume_m3;
    float seed_electron_temperature_ev;
    float coalesced_electron_weight_limit;
    uint  rng_seed;
    uint  step_index;
    int   ion_pass;              // -1 = elastic/excite only, 0..4 = ionization channel
    int   max_particle_capacity;
};

struct MccStatsGPU {
    device atomic_uint* ionization_events;
    device atomic_uint* saturated_deposit;
};

inline float lut_sample(device const float* lut, float energy_ev) {
    const float e = clamp(energy_ev, 0.0f, MCC_LUT_EMAX_EV);
    const float t = e / MCC_LUT_EMAX_EV * float(MCC_LUT_BINS - 1);
    const int i0 = int(floor(t));
    const int i1 = min(MCC_LUT_BINS - 1, i0 + 1);
    const float f = t - float(i0);
    return lut[i0] * (1.0f - f) + lut[i1] * f;
}

inline uint rng_u32(uint seed, uint gid, uint stream) {
    uint x = seed ^ (gid * 747796405u) ^ (stream * 2891336453u);
    x ^= x >> 16;
    x *= 2246822519u;
    x ^= x >> 13;
    x *= 3266489917u;
    x ^= x >> 16;
    return x;
}

inline float rand01(uint seed, uint gid, uint stream) {
    return float(rng_u32(seed, gid, stream)) / 4294967295.0f;
}

inline float3 random_unit_vector(uint seed, uint gid, uint stream_a, uint stream_b) {
    const float z = 2.0f * rand01(seed, gid, stream_a) - 1.0f;
    const float theta = 2.0f * PI_F * rand01(seed, gid, stream_b);
    const float r = sqrt(max(0.0f, 1.0f - z * z));
    return float3(r * cos(theta), r * sin(theta), z);
}

inline float3 velocity_from_energy_ev(float energy_ev, float mass_kg, uint seed, uint gid, uint sa, uint sb) {
    energy_ev = max(0.0f, energy_ev);
    const float speed = sqrt(2.0f * energy_ev * ELEMENTARY_CHARGE / mass_kg);
    const float3 dir = random_unit_vector(seed, gid, sa, sb);
    return dir * min(speed, 0.999999f * PHYSICAL_C);
}

kernel void mcc_accumulate_krypton_weights(
    device const GPUParticle* particles [[buffer(0)]],
    device float*             weights   [[buffer(1)]],
    constant uint&              n         [[buffer(2)]],
    uint                        gid       [[thread_position_in_grid]])
{
    if (gid >= n) return;
    const GPUParticle p = particles[gid];
    if (p.species < 1 || p.species > 6) return;
    if (p.weight <= 0.0f) return;
    const int charge_state = p.species - 1;
    atomic_fetch_add_explicit((device atomic<float>*)&weights[charge_state], p.weight,
                            memory_order_relaxed);
}

kernel void mcc_ion_drag(
    device GPUParticle*     particles [[buffer(0)]],
    constant MccParamsGPU&  params    [[buffer(1)]],
    constant uint&          n         [[buffer(2)]],
    uint                    gid       [[thread_position_in_grid]])
{
    if (gid >= n) return;
    GPUParticle p = particles[gid];
    if (p.species < 2 || p.species > 6) return;
    const float sigma = 1.0e-18f;
    const float speed = sqrt(max(0.0f, dot3f(p.vel_m_s, p.vel_m_s)));
    const float nu = params.neutral_density_m3 * sigma * max(50.0f, speed);
    const float damping = exp(-min(20.0f, nu * params.dt_s));
    const uint seed = params.rng_seed ^ (params.step_index * 2654435761u);
    const float3 thermal = velocity_from_energy_ev(
        0.05f, KRYPTON_ION_MASS, seed, gid, 90u, 91u);
    p.vel_m_s = p.vel_m_s * damping + thermal * (1.0f - damping);
    p.proper_vel_m_s = p.vel_m_s * sqrt(1.0f + len2_3f(p.vel_m_s) / (PHYSICAL_C * PHYSICAL_C));
    particles[gid] = p;
}

kernel void mcc_process_electrons(
    device GPUParticle*        particles [[buffer(0)]],
    constant MccParamsGPU&     params    [[buffer(1)]],
    constant uint&             n         [[buffer(2)]],
    device const float*        elastic_lut [[buffer(3)]],
    device const float*        excite_lut  [[buffer(4)]],
    device const float*        ion_lut     [[buffer(5)]],
    device const float*        krypton_weights [[buffer(6)]],
    device const float*        ion_thresholds [[buffer(7)]],
    device atomic_uint*        live_count [[buffer(8)]],
    device atomic_uint*        ion_events [[buffer(9)]],
    uint                       gid        [[thread_position_in_grid]])
{
    if (gid >= n) return;
    GPUParticle p = particles[gid];
    if (p.species != 0) return;
    if (p.weight <= 0.0f) return;

    const float gamma = sqrt(1.0f + len2_3f(p.proper_vel_m_s) / (PHYSICAL_C * PHYSICAL_C));
    const float energy_ev = max(0.0f, (gamma - 1.0f) * ELECTRON_MASS * PHYSICAL_C * PHYSICAL_C / ELEMENTARY_CHARGE);
    const float speed = sqrt(max(0.0f, dot3f(p.vel_m_s, p.vel_m_s)));

    const uint seed = params.rng_seed ^ (params.step_index * 2654435761u);

    if (params.ion_pass < 0) {
        const float elastic_xs = lut_sample(elastic_lut, energy_ev);
        const float excite_xs = lut_sample(excite_lut, energy_ev);
        const float elastic_rate = params.neutral_density_m3 * elastic_xs * speed;
        const float excite_rate = params.neutral_density_m3 * excite_xs * speed;
        const float total_rate = elastic_rate + excite_rate;
        if (total_rate <= 0.0f) return;

        const float u_hit = rand01(seed, gid, 0u);
        const float probability = 1.0f - exp(-total_rate * params.dt_s);
        if (u_hit >= clamp(probability, 0.0f, 0.95f)) return;

        float selector = rand01(seed, gid, 1u) * total_rate;
        if (selector < elastic_rate) {
            p.vel_m_s = velocity_from_energy_ev(energy_ev, ELECTRON_MASS, seed, gid, 2u, 3u);
            p.proper_vel_m_s = p.vel_m_s * gamma;
            particles[gid] = p;
            return;
        }
        const float remaining = max(0.02f, energy_ev - KR_EXCITATION_EV_F);
        p.vel_m_s = velocity_from_energy_ev(remaining, ELECTRON_MASS, seed, gid, 4u, 5u);
        p.proper_vel_m_s = p.vel_m_s * sqrt(1.0f + len2_3f(p.vel_m_s) / (PHYSICAL_C * PHYSICAL_C));
        particles[gid] = p;
        return;
    }

    const int c = params.ion_pass;
    if (c < 0 || c >= 5) return;
    const float threshold = ion_thresholds[c];
    if (energy_ev <= threshold) return;

    const float shifted_e = max(0.0f, energy_ev - threshold + 14.0f);
    const float xs = lut_sample(ion_lut, shifted_e);
    const float density = krypton_weights[c] * params.inv_volume_m3;
    const float channel_rate = density * xs * speed;
    if (channel_rate <= 0.0f) return;

    const float u_hit = rand01(seed, gid, 0u);
    const float probability = 1.0f - exp(-channel_rate * params.dt_s);
    if (u_hit >= clamp(probability, 0.0f, 0.95f)) return;

    const float event_weight = min(p.weight, krypton_weights[c]);
    if (event_weight <= 0.0f) return;

    const float excess = max(0.02f, energy_ev - threshold);
    const float secondary_cap = min(0.70f * excess, 3.0f * params.seed_electron_temperature_ev);
    const float secondary_energy = min(excess - 0.01f,
        0.02f + rand01(seed, gid, 6u + uint(c)) * max(0.01f, secondary_cap - 0.02f));
    const float primary_energy = max(0.01f, excess - secondary_energy);

    if (p.weight > event_weight) {
        p.weight -= event_weight;
    } else {
        p.weight = event_weight;
    }
    p.vel_m_s = velocity_from_energy_ev(primary_energy, ELECTRON_MASS, seed, gid, 10u + uint(c), 20u + uint(c));
    p.proper_vel_m_s = p.vel_m_s * sqrt(1.0f + len2_3f(p.vel_m_s) / (PHYSICAL_C * PHYSICAL_C));
    particles[gid] = p;

    const uint slot = atomic_fetch_add_explicit(live_count, 1u, memory_order_relaxed);
    if (slot < uint(params.max_particle_capacity)) {
        GPUParticle secondary;
        secondary.species = 0;
        secondary.weight = event_weight;
        secondary.pos_m = p.pos_m;
        secondary.vel_m_s = velocity_from_energy_ev(secondary_energy, ELECTRON_MASS, seed, gid, 30u + uint(c), 40u + uint(c));
        secondary.proper_vel_m_s = secondary.vel_m_s *
            sqrt(1.0f + len2_3f(secondary.vel_m_s) / (PHYSICAL_C * PHYSICAL_C));
        particles[slot] = secondary;
    }

    const uint slot2 = atomic_fetch_add_explicit(live_count, 1u, memory_order_relaxed);
    if (slot2 < uint(params.max_particle_capacity)) {
        GPUParticle ion;
        ion.species = 2 + c;
        ion.weight = event_weight;
        ion.pos_m = p.pos_m;
        ion.vel_m_s = velocity_from_energy_ev(0.05f, KRYPTON_ION_MASS, seed, gid, 50u + uint(c), 60u + uint(c));
        ion.proper_vel_m_s = ion.vel_m_s * sqrt(1.0f + len2_3f(ion.vel_m_s) / (PHYSICAL_C * PHYSICAL_C));
        particles[slot2] = ion;
    }

    atomic_fetch_add_explicit(ion_events, 1u, memory_order_relaxed);
}
