import type { Section } from "./index";
import { eq, eqBlock, code, callout, details, srcRef, ic, table } from "../render";

export const fields: Section = {
  id: "fields",
  title: "Fields — Grid, CIC, Poisson SOR",
  group: "Physics & Implementation",
  lead: "PoissonGrid stores ρ, φ, E on a structured 2D mesh. Charge is deposited by Cloud-in-Cell, the Poisson equation is solved by Successive Over-Relaxation, and E is taken from central differences.",
  render: () => `
    <h2>The PoissonGrid object</h2>
    <p>Defined in ${srcRef("include/demoexcimer/fields/poisson_grid.h")}. All four
    arrays are flat <code>std::vector&lt;double&gt;</code> in row-major order
    (<code>iy * cols + ix</code>):</p>

    ${code(`struct PoissonGrid {
    int    cols = 33, rows = 33;
    double width_m = 1e-6, height_m = 1e-6, thickness_m = 1e-6;
    std::vector<double> rho_c_m3;  // ρ, charge density (C/m³)
    std::vector<double> phi_v;     // φ, electric potential (V)
    std::vector<double> ex_v_m;    // Ex (V/m)
    std::vector<double> ey_v_m;    // Ey (V/m)
};`, "cpp")}

    <p>Grid spacings: ${eq("\\Delta x = W/(N_x - 1)")},
    ${eq("\\Delta y = H/(N_y - 1)")}.
    Node volume: ${eq("V_\\mathrm{node} = \\Delta x\\,\\Delta y\\,L_z")},
    where ${eq("L_z")} is the slab thickness (an out-of-plane normalization
    constant — the simulation is 2D in particle motion).</p>

    ${callout("Grid clamping",
      `<p>${ic("clamp_grid_extents")} enforces
      ${eq("3 \\le N_x, N_y \\le 16384")} and the total
      ${eq("N_x N_y \\le 16\\,777\\,216")} (16 M nodes). If the user requests
      more, the larger axis is reduced. This caps single-precision rho-fixed
      buffer growth on the Metal backend at ~64 MiB and avoids accidental
      out-of-memory configurations from the UI sliders.</p>`,
      "warn")}

    <h2>Cloud-in-Cell charge deposition</h2>

    <p>For a particle at ${eq("(x, y)")} with charge ${eq("q")} and weight
    ${eq("w")}, the deposited density is split across the four enclosing nodes
    using bilinear weights. Let
    ${eq("g_x = x/\\Delta x")},
    ${eq("g_y = y/\\Delta y")}, take the floor ${eq("(i_0, j_0)")} and the
    fractional offsets ${eq("t_x = g_x - i_0")},
    ${eq("t_y = g_y - j_0")}. Then with
    ${eq("s = q\\,w / V_\\mathrm{node}")}:</p>

    ${eqBlock("\\begin{aligned} \\rho_{i_0, j_0}   &\\mathrel{+}= s\\,(1-t_x)(1-t_y) \\\\ \\rho_{i_0+1, j_0} &\\mathrel{+}= s\\,t_x(1-t_y) \\\\ \\rho_{i_0, j_0+1} &\\mathrel{+}= s\\,(1-t_x)t_y \\\\ \\rho_{i_0+1, j_0+1} &\\mathrel{+}= s\\,t_x t_y \\end{aligned}")}

    <p>This corresponds to the shape function</p>

    ${eqBlock("S_\\mathrm{CIC}(\\mathbf{x}) \\;=\\; \\frac{1}{\\Delta x \\Delta y}\\,W_1\\!\\left(\\frac{x}{\\Delta x}\\right) W_1\\!\\left(\\frac{y}{\\Delta y}\\right), \\qquad W_1(u) = \\max(0,\\,1 - |u|)")}

    <p>so a particle contributes only to the two nearest nodes per axis.
    This is the textbook PIC linear b-spline (CIC = first-order assignment).</p>

    ${details("CIC code (CPU)",
      `<p>From ${srcRef("src/fields/poisson_grid.cpp")}:</p>
      ${code(`void PoissonGrid::deposit_charge_cic(const Vec2& pos_m, double charge_c) {
    if (rho_c_m3.empty()) return;
    const double gx = clamp_value(pos_m.x / dx(), 0.0, double(cols - 1));
    const double gy = clamp_value(pos_m.y / dy(), 0.0, double(rows - 1));
    const int ix0 = std::min(cols - 2, std::max(0, int(std::floor(gx))));
    const int iy0 = std::min(rows - 2, std::max(0, int(std::floor(gy))));
    const int ix1 = ix0 + 1;
    const int iy1 = iy0 + 1;
    const double tx = gx - double(ix0);
    const double ty = gy - double(iy0);
    const double scale = charge_c / node_volume();

    rho_c_m3[index(ix0, iy0)] += scale * (1.0 - tx) * (1.0 - ty);
    rho_c_m3[index(ix1, iy0)] += scale * tx         * (1.0 - ty);
    rho_c_m3[index(ix0, iy1)] += scale * (1.0 - tx) * ty;
    rho_c_m3[index(ix1, iy1)] += scale * tx         * ty;
}`, "cpp")}
      <p>The CPU version is serial — particles are processed in order, no
      atomics needed. The Metal version stores ρ in a fixed-point
      <code>atomic_int</code> buffer; see <a href="#backends">Backends</a>.</p>`)}

    ${callout("Conservation properties of CIC",
      `<p>The bilinear weights satisfy
      ${eq("\\sum_{\\text{4 nodes}} W = 1")} exactly in IEEE arithmetic
      <em>only when</em> ${eq("t_x, t_y \\in [0, 1)")}. The
      <code>clamp_value</code> at the boundary is intentional — particles
      sitting exactly at the grid edge contribute their full charge to the
      edge node. Total deposited charge is conserved to floating-point
      precision; the smoothing of ρ is what trades off resolution and
      noise.</p>`,
      "good")}

    <h2>Poisson equation</h2>

    <p>Once ρ is on the grid, demoexcimer solves</p>

    ${eqBlock("\\nabla^2 \\phi = -\\frac{\\rho}{\\varepsilon_0}")}

    <p>with a 5-point central-difference stencil. At interior node
    ${eq("(i,j)")} the discrete equation is</p>

    ${eqBlock("\\frac{\\phi_{i-1,j} - 2\\phi_{i,j} + \\phi_{i+1,j}}{\\Delta x^2} + \\frac{\\phi_{i,j-1} - 2\\phi_{i,j} + \\phi_{i,j+1}}{\\Delta y^2} = -\\frac{\\rho_{i,j}}{\\varepsilon_0}")}

    <p>Solving for ${eq("\\phi_{i,j}")} gives the Gauss-Seidel update</p>

    ${eqBlock("\\phi^{*}_{i,j} = \\frac{(\\phi_{i-1,j} + \\phi_{i+1,j})\\,\\Delta y^2 \\;+\\; (\\phi_{i,j-1} + \\phi_{i,j+1})\\,\\Delta x^2 \\;+\\; (\\rho_{i,j} / \\varepsilon_0)\\,\\Delta x^2 \\Delta y^2}{2(\\Delta x^2 + \\Delta y^2)}")}

    <h2>SOR — Successive Over-Relaxation</h2>

    <p>Successive Over-Relaxation accelerates the Gauss-Seidel iteration by
    over-shooting the new value:</p>

    ${eqBlock("\\phi^{n+1}_{i,j} \\;=\\; \\phi^{n}_{i,j} \\;+\\; \\omega\\,\\bigl( \\phi^{*}_{i,j} - \\phi^{n}_{i,j} \\bigr)")}

    <p>${eq("\\omega = 1")} reduces to plain Gauss-Seidel. The optimal value
    depends on grid extent; ${eq("\\omega = 1.72")} (the default) is a good
    choice for the ~30×30 typical grid.</p>

    ${details("Convergence intuition for SOR",
      `<p>For a Poisson problem on an ${eq("N \\times N")} grid, the optimal
      relaxation parameter satisfies</p>
      ${eqBlock("\\omega_\\mathrm{opt} = \\frac{2}{1 + \\sin(\\pi/N)}")}
      <p>giving an asymptotic convergence factor
      ${eq("\\rho_\\mathrm{SOR} = \\omega_\\mathrm{opt} - 1 \\approx 1 - 2\\pi/N")}
      versus
      ${eq("\\rho_\\mathrm{GS} \\approx 1 - \\pi^2/(2 N^2)")} for Gauss-Seidel.
      That is an ${eq("O(N)")} speedup. For ${eq("N = 33")},
      ${eq("\\omega_\\mathrm{opt} \\approx 1.83")} — the code's default of
      <code>1.72</code> is conservative (intentionally, to remain robust as the
      grid resizes). The runtime clamps to
      ${eq("\\omega \\in [1.0, 1.95]")}.</p>`)}

    <h2>Boundary conditions for the solver</h2>

    <p>Two modes, set by <code>boundary_mode</code>:</p>

    ${table(
      ["Mode", "φ at boundary", "ρ treatment"],
      [
        ["<code>0</code> — Reflective / open",
         eq("\\phi = 0") + " on all four edges (Dirichlet)",
         "Used as-is"],
        ["<code>1</code> — Torus / periodic",
         "Neighbor wrap (no Dirichlet pin)",
         "Mean ρ subtracted: " + eq("\\rho_\\mathrm{eff} = \\rho - \\bar\\rho")],
      ],
    )}

    ${callout("Why mean-ρ subtraction in periodic mode",
      `<p>A periodic Poisson problem
      ${eq("\\nabla^2 \\phi = -\\rho/\\varepsilon_0")} has no solution unless
      ${eq("\\int \\rho\\,d^2x = 0")}. demoexcimer enforces this by subtracting
      the mean of ρ before each iteration. Physically, this removes the
      uniform background charge that would otherwise grow without bound on a
      torus.</p>`)}

    ${callout("Switching reflective ↔ torus",
      `<p>Mean-ρ subtraction applies only in torus mode; reflective solves use
      Dirichlet ${eq("\\phi=0")} walls and full ρ. Reusing a reflective φ guess
      when torus mode subtracts ${eq("\\bar\\rho")} again corrupts the gathered
      self-field and downstream electron energies. ${ic("PoissonGrid::prepare_poisson_solve")}
      and ${ic("invalidate_poisson_solver_state")} zero φ and E when the boundary
      mode changes (including from the UI boundary picker).</p>`)}

    <h2>From φ to E — central differences</h2>

    <p>After SOR converges (or runs out of iterations) the electric field is
    computed once via</p>

    ${eqBlock("E_x \\big|_{i,j} = -\\frac{\\phi_{i+1,j} - \\phi_{i-1,j}}{2\\,\\Delta x}, \\qquad E_y \\big|_{i,j} = -\\frac{\\phi_{i,j+1} - \\phi_{i,j-1}}{2\\,\\Delta y}")}

    <p>At Dirichlet boundary nodes the stencil collapses to a forward / backward
    difference (factor 2 instead of factor ½):</p>

    ${code(`// non-periodic: at ix == 0 use (phi[1] - phi[0]) / dx
//                at ix == cols-1 use (phi[N-1] - phi[N-2]) / dx
//                interior: (phi[ix+1] - phi[ix-1]) / (2 dx)
// see compute_e_field in src/fields/poisson_grid.cpp`, "cpp")}

    <p>The same algorithm runs on the GPU in
    ${srcRef("src/backend/metal/kernels/efield.metal")}.</p>

    <h2>Field gather back to particles</h2>

    <p>To compute the force on a particle at ${eq("(x, y)")}, demoexcimer samples
    the grid by the same bilinear interpolation that deposited the charge —
    a property that, combined with the symmetric deposition, eliminates
    self-force on a stationary particle:</p>

    ${eqBlock("\\mathbf{E}(\\mathbf{x}_p) = \\sum_{(i,j) \\in \\text{4 nodes}} W_{i,j}(\\mathbf{x}_p)\\, \\mathbf{E}_{i,j}")}

    <p>with the same ${eq("W_{i,j} = (1-t_x)(1-t_y)")} bilinear weights.
    Implementation: ${ic("PoissonGrid::field_at(...)")} on CPU,
    ${ic("gather_field(...)")} in ${srcRef("src/backend/metal/kernels/push.metal")}.</p>

    ${callout("Self-force cancellation",
      `<p>Using identical shape functions for deposit and gather (Birdsall-style
      momentum-conserving PIC) guarantees that a single isolated charge feels
      no net force from its own deposited density. demoexcimer uses
      first-order CIC for both — this property holds. Asymmetric schemes
      (e.g. NGP deposit + linear gather) introduce a fictitious self-force
      and grid heating.</p>`,
      "good")}

    <h2>Convergence diagnostic</h2>

    <p>${ic("solve_potential")} tracks the maximum absolute change of φ over
    the last sweep and returns it as <code>poisson_delta_v</code>. Diagnostics
    display this so a user can see if the iteration count is sufficient.
    On the default ${eq("33 \\times 33")} grid with
    ${eq("\\omega = 1.72")}, 80 iterations typically converges to
    ${eq("|\\Delta\\phi| < 10^{-4}\\,\\mathrm{V}")} (relative to ~10⁰ V peak
    potentials in a default run).</p>
  `,
};
