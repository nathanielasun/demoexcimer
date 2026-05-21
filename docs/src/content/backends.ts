import type { Section } from "./index";
import { eq, eqBlock, code, callout, details, srcRef, table, ic } from "../render";

export const backends: Section = {
  id: "backends",
  title: "Backends — CPU & Metal",
  group: "Physics & Implementation",
  lead: "Per-step operations are dispatched through a virtual interface. The CPU backend is the reference; the Metal backend is a single-precision GPU variant for macOS that mirrors the same algorithms.",
  render: () => `
    <h2>CPU backend</h2>

    <p>${srcRef("src/backend/cpu/cpu_backend.cpp")} is the reference
    implementation. It is single-threaded, double-precision throughout, and is
    used by every smoke test and as the source of truth for diagnostics.</p>

    <p>${ic("bind()")} just stores pointers; ${ic("sync_to_device()")} and
    ${ic("sync_from_device()")} are no-ops. Each per-step op delegates to the
    relevant ${ic("PoissonGrid")} method, except ${ic("gather_and_push")} which
    runs an inline loop over the particle array.</p>

    ${details("gather_and_push (CPU)",
      code(`double CpuBackend::gather_and_push(double t_s, const FieldSystem& fields,
                                             double dt_s) {
    double absorbed_power_w = 0.0;
    for (auto& p : *particles_) {
        if (p.species == Species::NeutralKr) continue;
        const Vec3 drive_e = fields.electric_drive_at(p.pos_m, t_s);
        const Vec2 self_field = grid_->field_at(p.pos_m);
        const Vec3 electric{self_field.x + drive_e.x, self_field.y + drive_e.y, drive_e.z};
        const Vec3 B = fields.magnetic_at(p.pos_m, t_s);
        absorbed_power_w += absorbed_power_integrand(
            fields.drive().mode, drive_e, {self_field.x, self_field.y, 0.0}, p,
            fields.include_self_field_in_absorbed_power());
        higuera_cary_push(p, electric, B, dt_s);
    }
    // Drift in a second pass to keep deposition deterministic across MCC rebuilds.
    for (auto& p : *particles_) {
        if (p.species == Species::NeutralKr) continue;
        p.pos_m += Vec2{p.vel_m_s.x, p.vel_m_s.y} * dt_s;
    }
    return absorbed_power_w;
}`, "cpp"))}

    <h2>Metal backend</h2>

    <p>${srcRef("src/backend/metal/metal_backend.mm")} is Obj-C++ under
    <code>-fobjc-arc</code>. Five kernel files under
    <code>src/backend/metal/kernels/</code> are concatenated at build time
    (via CMake's <code>configure_file</code>) into a single C++ string
    literal embedded in the binary. At startup the driver calls
    <code>[device newLibraryWithSource:]</code> to compile, which takes
    ~10 ms.</p>

    ${table(
      ["Kernel file", "Provides", "Notes"],
      [
        [srcRef("common.metal"),  "Shared types (GPUParticle, GridParams, PushParams), constants, species/charge/mass helpers", "Prepended to every other kernel during build concatenation"],
        [srcRef("deposit.metal"), "<code>deposit_charge_cic</code> / <code>deposit_charge_cic_float</code>, <code>unscale_rho</code>, saturation counter", "Float atomic deposit when supported; else fixed-point int with <code>deposit_saturated_cells</code> diagnostic"],
        [srcRef("poisson.metal"), "<code>poisson_sor_color</code>, <code>poisson_sor_color_delta</code>, <code>rho_partial_sum</code>", "Two-color SOR; GPU max-Δ on last iteration; periodic mean-ρ only when <code>periodic</code> set"],
        [srcRef("efield.metal"),  "<code>compute_efield</code>", "Single 2D dispatch, central differences"],
        [srcRef("push.metal"),    "<code>gather_and_push</code>, <code>reduce_partial</code>", "Fused gather + microwave + Higuera-Cary + drift; GPU absorbed-power reduction"],
        [srcRef("boundaries.metal"), "<code>apply_boundaries</code>", "Reflective bounce or torus wrap on GPU"],
        [srcRef("mcc.metal"), "MCC weights, electron collisions, ion drag", "GPU ionization is disabled; Metal falls back to conservative host MCC until target Kr charge-state removal is implemented"],
      ],
    )}

    <h3>1. Charge deposition</h3>

    <p>At startup the backend probes <code>atomic&lt;float&gt;</code> adds on
    Apple Silicon; when they work, <code>deposit_charge_cic_float</code> is the
    default. Otherwise the legacy fixed-point path is used:</p>

    ${code(`// In each particle thread (deposit.metal):
const float v = q_per_vol * w * RHO_FIXED_SCALE;
const int q = clamp_fixed_charge(v);
atomic_saturating_add(&rho_fixed[idx], q);

// Later, one pass per cell (unscale_rho):
rho[idx] = float(q) / RHO_FIXED_SCALE;`, "cpp")}

    <p>Fixed-point scale ${eq("S = 10^{6}")} (see <code>common.metal</code>),
    saturating bounds ${eq("\\pm 2.147 \\times 10^{9}")}. Saturated cells
    increment <code>deposit_saturated_cells</code> (surfaced in diagnostics when
    &gt; 0).</p>

    ${callout("Saturating at extreme densities",
      `<p>If charge density times scale exceeds ${eq("2.147 \\times 10^9")} in
      an individual cell, the int deposit saturates. Check
      <code>diagnostics.deposit_saturated_cells</code> after a step.</p>`,
      "warn")}

    <h3>2. Red-Black SOR Poisson</h3>

    <p>Naive serial SOR has a sequential dependency
    (${eq("\\phi_{i,j}^{n+1}")} reads ${eq("\\phi_{i-1,j}^{n+1}")}), so it
    cannot be parallelized across cells. Red-black coloring splits the grid
    into ${eq("(i+j)")} even and ${eq("(i+j)")} odd nodes; updating all reds
    reads only blacks, and vice versa. Each iteration is two kernel dispatches:
    one for red, then one for black.</p>

    ${eqBlock("\\phi^{(n+\\tfrac{1}{2})}\\big|_\\mathrm{red} \\;=\\; \\phi^{(n)}_\\mathrm{red} + \\omega\\bigl(\\phi^{*}(\\phi^{(n)}_\\mathrm{black}) - \\phi^{(n)}_\\mathrm{red}\\bigr)")}
    ${eqBlock("\\phi^{(n+1)}\\big|_\\mathrm{black} \\;=\\; \\phi^{(n)}_\\mathrm{black} + \\omega\\bigl(\\phi^{*}(\\phi^{(n+\\tfrac{1}{2})}_\\mathrm{red}) - \\phi^{(n)}_\\mathrm{black}\\bigr)")}

    <p>${srcRef("src/backend/metal/kernels/poisson.metal")} runs this with
    ${ic("poisson_sor_color")} taking a <code>color</code> constant: even
    threads dispatch with ${eq("c = 0")} then ${eq("c = 1")}. The serial CPU
    version updates in raster order, so the two solvers do not produce
    bit-identical results — they converge to the same φ but along different
    trajectories.</p>

    ${details("Mean-ρ subtraction on GPU (periodic mode)",
      `<p>Two-stage reduction: each threadgroup sums its slice of ρ into a
      partial; the host sums the partials and divides by N. The result is
      uploaded as <code>PoissonParams::mean_rho</code> and subtracted inside
      <code>poisson_sor_color</code>. This is done once per call to
      <code>solve_poisson</code>, not once per iteration — ρ doesn't change
      mid-solve.</p>`)}

    <h3>3. E-field central difference</h3>

    <p>${srcRef("src/backend/metal/kernels/efield.metal")} is straightforward:
    one thread per cell, central differences with explicit edge-handling
    branches. The factor adjustment at the boundary
    (factor ${eq("1/\\Delta x")} instead of ${eq("1/(2\\Delta x)")}) matches
    the CPU version.</p>

    <h3>4. Fused gather + Higuera-Cary push</h3>

    <p>${srcRef("src/backend/metal/kernels/push.metal")} runs one thread per
    particle. Each thread:</p>

    <ol>
      <li>Reads its <code>GPUParticle</code> (48-byte struct, 16-aligned).</li>
      <li>Bilinearly gathers <code>Ex</code>/<code>Ey</code> at its position.</li>
      <li>Computes the analytic microwave at its position and time.</li>
      <li>Runs the Higuera-Cary update (the same equations as
        ${srcRef("src/pusher/pusher.cpp")}, but in <code>float</code>).</li>
      <li>Drifts the position in the same kernel.</li>
      <li>Writes an absorbed-power partial to <code>absorbed_partial[gid]</code>
        which is then reduced by ${ic("reduce_partial")}.</li>
    </ol>

    <p>NeutralKr threads early-out — they have no charge to gather E for.</p>

    <h3>Buffer layout</h3>

    ${code(`// Mirror layout for GPU consumption (must match common.metal):
struct alignas(16) GPUParticleHost {
    int   species;
    float weight;
    float pos_x, pos_y;
    float vel_x, vel_y, vel_z;
    float pad0;
    float pvel_x, pvel_y, pvel_z;
    float pad1;
};
static_assert(sizeof(GPUParticleHost) == 48, "GPUParticleHost size drift");`, "cpp")}

    ${callout("Single precision on Metal vs double on CPU",
      `<p>All Metal kernels use <code>float</code> (single precision); the host
      buffers are <code>float</code>; the CPU backend uses <code>double</code>
      everywhere. Results between backends will diverge after thousands of
      steps — about 7 decimal digits of agreement initially, narrowing as
      reductions stack. The HDF5 schema and on-screen diagnostics quote
      <code>double</code>, so what you see depends on which backend ran.</p>`,
      "warn")}

    <h3>Fallback if Metal compilation fails</h3>

    <p>The Metal factory <code>make_metal_backend()</code> returns
    <code>nullptr</code> if the device cannot compile the embedded source
    (e.g. running on a CI VM with a stub GPU). The factory wrapper in
    ${srcRef("src/backend/backend_factory.cpp")} silently returns
    <code>nullptr</code> when <code>DEMOEXCIMER_HAVE_METAL</code> isn't defined,
    and ${ic("Simulation::set_backend")} refuses to switch on null — leaving
    the CpuBackend in place.</p>

    <h3>Fused field pipeline and selective sync</h3>

    <p>On Metal, ${ic("run_field_pipeline")} runs deposit, periodic mean-ρ
    (if needed), all SOR iterations, and E-field in one command buffer with a
    single <code>waitUntilCompleted</code>. ${ic("sync_to_device")} /
    ${ic("sync_from_device")} accept a ${ic("HostDirty")} mask so particles
    can stay on the GPU between steps while grid fields sync only when the UI
    needs heatmaps.</p>

    <h2>Hot-swap protocol</h2>

    ${code(`void Simulation::set_backend(BackendKind kind) {
    if (backend_ && backend_kind_ == kind) return;
    if (backend_) backend_->sync_from_device();   // 1. pull device state back to host
    auto fresh = make_backend(kind);
    if (!fresh) return;                           // 2. refuse if construction failed
    backend_ = std::move(fresh);
    backend_kind_ = kind;
    backend_->bind(particles, grid);              // 3. bind new backend to host arrays
    backend_->sync_to_device();                   // 4. push host -> device for new one
}`, "cpp")}

    <p>The protocol is safe at any point between steps. During a step it is
    not safe; ${ic("set_backend")} should not be called from inside
    ${ic("Simulation::step")} — the UI guards against this by only invoking
    it from idle callbacks.</p>
  `,
};
