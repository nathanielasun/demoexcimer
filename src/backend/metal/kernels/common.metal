// Shared types and constants for all demopic Metal kernels.
//
// Apple Silicon GPUs (M-series) do not support fp64. Particle pos/vel are
// stored as float; the field magnitudes in this simulation (V/m, C/m^3) stay
// well within float precision.

#include <metal_stdlib>
using namespace metal;

struct GPUParticle {
    int   species;        // 0=e-, 1=Kr, 2=Kr+, ..., 6=Kr5+
    float weight;
    float2 pos_m;
    float3 vel_m_s;
    float3 proper_vel_m_s;
};

struct GridParams {
    int  cols;
    int  rows;
    float dx;            // cell width
    float dy;            // cell height
    float thickness_m;
    int  periodic;       // 0 = reflective, 1 = torus
};

struct PushParams {
    float mw_e0;
    float mw_freq_hz;
    float mw_angle;
    float mw_phase;
    float mw_ellipticity;
    float mw_wave_number;
    int   mw_polarization;
    int   mw_enabled;

    int   drive_mode;          // ElectricDriveMode
    int   magnetic_grid;     // 1 = sample Bx/By/Bz buffers
    int   include_self_absorbed;
    int   pad0;

    float beam_center_x;
    float beam_center_y;
    float beam_waist_m;

    float Bx, By, Bz;        // uniform fallback
    float t_s;
    float dt_s;
};

constant float PHYSICAL_C = 299792458.0f;
constant float ELEMENTARY_CHARGE = 1.602176634e-19f;
constant float ELECTRON_MASS = 9.1093837015e-31f;
constant float KRYPTON_ION_MASS = 1.391665e-25f;  // 83.798 * 1.66053906660e-27
constant float VACUUM_PERMITTIVITY = 8.8541878128e-12f;
constant float PI_F = 3.14159265358979f;

// Fixed-point scale for atomic charge deposition. rho stored as int32 in units
// of (charge_c / scale). Choose scale so a single electron deposit fits well
// inside int32 range and below the rho values we expect.
//   electron charge / node_volume ~= 1.6e-19 / 1e-21 = 1.6e2 C/m^3
//   scale 1e10 -> stored as ~1.6e12, fits in int32 (max 2.1e9)? No — too big.
//   scale 1e8  -> 1.6e10, still too big.
// We must use atomic_int with a smaller scale, e.g., 1e6 -> 1.6e8, fits.
// But many particles deposit per cell; budget ~10x -> 1.6e9 still fits.
constant float RHO_FIXED_SCALE = 1.0e6f;

inline bool is_neutral_kr(int species) {
    return species == 1;
}

// species: 0=e-, 1=Kr, 2=Kr+, ..., 6=Kr5+
inline float charge_for(int species) {
    if (species == 0) return -ELEMENTARY_CHARGE;
    if (species >= 2 && species <= 6) return float(species - 1) * ELEMENTARY_CHARGE;
    return 0.0f;
}
inline float mass_for(int species) {
    return species == 0 ? ELECTRON_MASS : KRYPTON_ION_MASS;
}

inline float clamp01_f(float v, float lo, float hi) {
    return max(lo, min(v, hi));
}

inline float dot3f(float3 a, float3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
inline float len2_3f(float3 v) { return dot3f(v, v); }

inline int wrap_index(int v, int n) {
    int r = v % n;
    return r < 0 ? r + n : r;
}

// Fractional grid coordinate in [0, n-1]; periodic wraps through the domain.
inline float grid_coord_from_pos(float pos_m, float cell_size, int n, bool periodic) {
    if (cell_size <= 0.0f || n <= 1) {
        return 0.0f;
    }
    const float extent = cell_size * float(n - 1);
    float g = pos_m / cell_size;
    if (periodic && extent > 0.0f) {
        g = fmod(g, float(n - 1));
        if (g < 0.0f) {
            g += float(n - 1);
        }
        return g;
    }
    return clamp01_f(g, 0.0f, float(n - 1));
}

struct CICStencil {
    int ix0;
    int iy0;
    int ix1;
    int iy1;
    float tx;
    float ty;
};

inline CICStencil cic_stencil(float gx, float gy, int cols, int rows, bool periodic) {
    CICStencil s{};
    if (periodic) {
        const int ix_f = int(floor(gx));
        const int iy_f = int(floor(gy));
        s.ix0 = wrap_index(ix_f, cols);
        s.iy0 = wrap_index(iy_f, rows);
        s.ix1 = wrap_index(ix_f + 1, cols);
        s.iy1 = wrap_index(iy_f + 1, rows);
        s.tx = gx - float(ix_f);
        s.ty = gy - float(iy_f);
        if (s.tx < 0.0f) s.tx += 1.0f;
        if (s.ty < 0.0f) s.ty += 1.0f;
        return s;
    }

    s.ix0 = max(0, min(cols - 2, int(floor(gx))));
    s.iy0 = max(0, min(rows - 2, int(floor(gy))));
    s.ix1 = s.ix0 + 1;
    s.iy1 = s.iy0 + 1;
    s.tx = gx - float(s.ix0);
    s.ty = gy - float(s.iy0);
    return s;
}
