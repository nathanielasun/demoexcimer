import type { Section } from "./index";
import { eq, code, callout, details, srcRef, ic } from "../render";

export const stepLoop: Section = {
  id: "step-loop",
  title: "The Step Loop",
  group: "Physics & Implementation",
  lead: "What happens in one call to Simulation::step().",
  render: () => `
    <p>The driver function ${srcRef("src/simulation.cpp")}<code>::Simulation::step()</code>
    runs the canonical PIC sequence. Each step advances the simulation time by
    ${eq("\\Delta t")} (default ${eq("2 \\times 10^{-13}\\,\\mathrm{s}")}):</p>

    ${code(`void Simulation::step() {
    sanitize_physical_params();
    compute_fields();                      // (1) deposit, solve, E

    const double dt_s     = plasma_params.dt_s;
    const double field_time = time + 0.5 * dt_s; // (2) half-step time

    const double absorbed_power_w =
        backend_->gather_and_push(field_time, fields_, dt_s);
    fields_.apply_electron_beam_heating(particles, dt_s);
    // boundaries, then MCC (host or GPU when uniform neutral grid)
    // state_network_.advance() uses fresh electron mean energy
    last_invalid_species_normalizations_ = normalize_invalid_species();

    // (4) boundaries: GPU on Metal, host otherwise
    // (5) MCC: host path performs conservative Kr charge-state conversion
    last_absorbed_power_density_w_m3 = absorbed_power_w / volume_m3();

    time += dt_s;
    compute_fields();                      // (6) fresh fields for diagnostics
    compute_diagnostics();                 // (7) histograms, balances, etc.
    record_history();                      // (8) ring buffer of time series

    // Optional auto-stop on ion density threshold:
    if (stop_threshold > 0.0 &&
        diagnostics.ion_density_cm3 >= stop_threshold) {
        params.running = false;
    }
}`, "cpp")}

    <h2>Stage-by-stage</h2>

    ${details("(1) compute_fields — deposit charge, solve Poisson, take ∇φ",
      `<p>Inside <code>compute_fields()</code>:</p>
      ${code(`grid.configure(cols, rows, width_m, height_m, thickness_m); // re-allocate
backend_->bind(particles, grid);
backend_->sync_to_device();
backend_->deposit_charge_cic();
diagnostics.poisson_delta_v = backend_->solve_poisson(periodic, iters, omega);
backend_->compute_e_field(periodic);
backend_->sync_from_device();`, "cpp")}
      <p>The grid is re-configured every step. This is cheap (it only allocates if
      <code>cols × rows</code> changed) and lets the UI live-edit the resolution
      without restarting. ${ic("sync_to_device")} / ${ic("sync_from_device")} are
      no-ops on the CPU backend; on Metal they copy the particle and grid buffers
      across the host/device boundary.</p>`)}

    ${details("(2) Field time = t + Δt/2 — leapfrog-style half-step",
      `<p>The Higuera-Cary push uses the field at the half-step
      ${eq("t + \\Delta t/2")} because positions and velocities are staggered by
      half a step in the leapfrog scheme. This is what gives the pusher its
      second-order accuracy without storing two velocity copies.</p>`)}

    ${details("(3) Gather + push + drift",
      `<p>The single backend call <code>gather_and_push</code> performs:</p>
      <ol>
        <li>Bilinear gather of ${eq("\\mathbf{E}_{\\mathrm{self}}")} from the
            grid to each particle position.</li>
        <li>Adds the drive field from ${ic("FieldSystem")} / ${ic("electric_drive_at")}
            (plane wave, uniform AC, Gaussian beam, etc.).</li>
        <li>One Higuera-Cary update with self + drive ${eq("\\mathbf{E}")} and
            ${eq("\\mathbf{B}")} from uniform or grid-prescribed ${ic("MagneticGrid")}.</li>
        <li>Position drift ${eq("\\mathbf{x}_p \\mathrel{+}= \\mathbf{v}_p \\Delta t")}.</li>
        <li>Per-particle absorbed-power partial
            ${eq("q_s w_p\\, \\mathbf{E}_{\\mathrm{mw}} \\cdot \\mathbf{v}_p")},
            summed via reduction.</li>
      </ol>
      <p>NeutralKr macro-particles are skipped — they have zero charge and
      no field-driven motion.</p>`)}

    ${details("(4) Boundaries",
      `<p>Either reflective with a configurable elasticity
      <code>boundary_bounce</code> (proper velocity in the impacted axis is
      multiplied by <code>-boundary_bounce</code>) or periodic
      (<code>torus_boundaries_enabled()</code>). The Poisson solver picks up
      the same flag — periodic boundaries use a Neumann-like sweep with
      mean-charge subtracted to keep the system charge-neutral.</p>`)}

    ${details("(5) MCC",
      `<p>See <a href="#mcc">Monte-Carlo Collisions</a> for the full
      description. In short: for each electron, sample elastic / excitation /
      ionization events using ${eq("P = 1 - e^{-\\nu \\Delta t}")} with
      ${eq("\\nu = n_\\mathrm{Kr}\\sigma(E) v")}. Successful ionizations remove a
      neutral macro and insert a secondary electron at the event site.
      Charged Kr ions are subjected to an analytic ion-neutral drag.</p>`)}

    ${details("(6) compute_fields — again",
      `<p>Run a second time at the end of the step so that diagnostics and the
      renderer see the field consistent with the new particle positions.
      Effectively this is a half-step ahead of the velocities. The cost is the
      same as stage (1), which is the dominant single-step cost for large
      grids.</p>`)}

    ${callout("Why fields are computed twice per step",
      `<p>If you only compute fields at the start of the step, the per-step
      diagnostic output and on-screen visualization lag the actual physics by
      one step. Doing it twice makes the visualization match the state — at
      the cost of doubling field-solve work. For headless benchmarking with
      <code>--bench</code>, removing the second call would roughly halve the
      time on field-bound presets.</p>`,
      "warn")}

    <h2>Time-step stability constraints</h2>

    <p>demoexcimer does not enforce any of these — they are user responsibilities.
    See <a href="#limitations">Limitations</a>:</p>

    <ul>
      <li>Plasma frequency: ${eq("\\omega_{pe} \\Delta t \\lesssim 0.2")}, with
        ${eq("\\omega_{pe} = \\sqrt{n_e e^2 / (\\varepsilon_0 m_e)}")}.</li>
      <li>Gyrofrequency: ${eq("\\omega_{ce} \\Delta t \\lesssim 0.2")} when
        ${eq("B_z")} is nonzero.</li>
      <li>Microwave: ${eq("\\omega_\\mathrm{mw} \\Delta t \\lesssim 0.1")}
        (e.g. ${eq("\\Delta t \\lesssim 3.4\\times 10^{-11}\\,\\mathrm{s}")} at
        2.45 GHz; default ${eq("2\\times 10^{-13}\\,\\mathrm{s}")} is far below).</li>
      <li>Courant: ${eq("v\\,\\Delta t < \\Delta x")} — fast electrons must
        not skip cells in one step, otherwise the CIC deposit aliases.</li>
      <li>MCC: total collision probability per step ≪ 1
        (the code clamps it to 0.95 — silently undercounting at higher rates).</li>
    </ul>
  `,
};
