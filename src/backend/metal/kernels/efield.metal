// Compute Ex, Ey from grid potential via central differences. One thread per
// grid cell.

#include "common.metal"

kernel void compute_efield(
    device const float*  phi   [[buffer(0)]],
    device float*        ex    [[buffer(1)]],
    device float*        ey    [[buffer(2)]],
    constant GridParams& grid  [[buffer(3)]],
    uint2                gid   [[thread_position_in_grid]])
{
    int ix = int(gid.x);
    int iy = int(gid.y);
    if (ix >= grid.cols || iy >= grid.rows) return;

    int ix_m, ix_p, iy_m, iy_p;
    float fx = 0.5f / grid.dx;
    float fy = 0.5f / grid.dy;

    if (grid.periodic) {
        ix_m = (ix + grid.cols - 1) % grid.cols;
        ix_p = (ix + 1) % grid.cols;
        iy_m = (iy + grid.rows - 1) % grid.rows;
        iy_p = (iy + 1) % grid.rows;
    } else {
        if (ix == 0) {
            ix_m = 0; ix_p = 1; fx = 1.0f / grid.dx;
        } else if (ix == grid.cols - 1) {
            ix_m = grid.cols - 2; ix_p = grid.cols - 1; fx = 1.0f / grid.dx;
        } else {
            ix_m = ix - 1; ix_p = ix + 1;
        }
        if (iy == 0) {
            iy_m = 0; iy_p = 1; fy = 1.0f / grid.dy;
        } else if (iy == grid.rows - 1) {
            iy_m = grid.rows - 2; iy_p = grid.rows - 1; fy = 1.0f / grid.dy;
        } else {
            iy_m = iy - 1; iy_p = iy + 1;
        }
    }

    const int idx = iy * grid.cols + ix;
    ex[idx] = -(phi[iy * grid.cols + ix_p] - phi[iy * grid.cols + ix_m]) * fx;
    ey[idx] = -(phi[iy_p * grid.cols + ix] - phi[iy_m * grid.cols + ix]) * fy;
}
