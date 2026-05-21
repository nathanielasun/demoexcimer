import type { Section } from "./index";
import { eq, eqBlock, code, details, srcRef, table, ic, callout } from "../render";

export const diagnostics: Section = {
  id: "diagnostics",
  title: "Diagnostics & IO",
  group: "Physics & Implementation",
  lead: "Per-step rollups, time-series history, and bulk exports (HDF5 timeshots and HTML/CSV statistics pages).",
  render: () => `
    <h2>Per-step diagnostics struct</h2>

    <p>${srcRef("include/demoexcimer/diag/diagnostics.h")} declares
    ${ic("Diagnostics")} — the structure populated by
    ${ic("Simulation::compute_diagnostics()")} at the end of every step. The
    most commonly inspected fields are:</p>

    ${table(
      ["Field", "Meaning"],
      [
        ["<code>electron_density_cm3</code>", "Total electron weight / volume, expressed in cm⁻³"],
        ["<code>ion_density_cm3</code>",      "Sum over Kr⁺ … Kr⁵⁺ weights / volume"],
        ["<code>neutral_density_m3</code>",   "Total NeutralKr weight / volume"],
        ["<code>electron_temperature_ev</code>", eq("T_e = \\tfrac{2}{3}\\,\\overline{E_\\mathrm{kin}}") + " — weighted mean electron KE × 2/3"],
        ["<code>mean_electron_energy_ev</code>", "Weight-averaged electron kinetic energy (eV)"],
        ["<code>ionization_rate_cm3_s</code>", "Per-step ionized weight / (V Δt), converted to cm⁻³·s⁻¹"],
        ["<code>absorbed_power_density_w_m3</code>", "Microwave power delivered, divided by simulation volume"],
        ["<code>poisson_delta_v</code>",      "Max |φⁿ⁺¹ − φⁿ| in the last SOR sweep — convergence diagnostic"],
        ["<code>charge_density_min/max_c_m3</code>", "Range of ρ on the grid"],
        ["<code>potential_min/max_v</code>",  "Range of φ on the grid"],
        ["<code>species.weighted[Species::*]</code>", "Total weight per species (electron, NeutralKr, Kr⁺ … Kr⁵⁺)"],
        ["<code>last_ionization_events_by_channel[Z]</code>", "Number of macro events Kr<sup>Z</sup>⁺ → Kr<sup>Z+1</sup>⁺ on the last step"],
        ["<code>cumulative_ionization_events_by_channel[Z]</code>", "Long-run sum of the above"],
      ],
    )}

    <h2>Electron temperature</h2>

    <p>From the energy-equipartition relation
    ${eq("\\langle E_\\mathrm{kin}\\rangle = \\tfrac{3}{2}k_B T")}, in eV
    units this collapses to</p>

    ${eqBlock("T_e [\\mathrm{eV}] \\;=\\; \\tfrac{2}{3}\\,\\langle E_\\mathrm{kin}\\rangle [\\mathrm{eV}]")}

    <p>where the average is weighted by macro-particle weight:</p>

    ${eqBlock("\\langle E_\\mathrm{kin}\\rangle = \\frac{\\sum_p w_p\\,E_p}{\\sum_p w_p}")}

    ${callout("Why 2/3 in 3D",
      `<p>The relation assumes the velocity distribution is isotropic in 3D.
      demoexcimer stores 3-velocities (because the v×B kick needs them) so this is
      consistent with the data, even though the position dimension is 2.</p>`)}

    <h2>Energy distributions</h2>

    <p>${ic("electron_energy_distribution")} and
    ${ic("ion_energy_distribution")} are computed by
    ${ic("make_distribution(samples, bin_count = 48)")} which returns a
    histogram plus summary statistics:</p>

    ${code(`struct DistributionStats {
    std::vector<double> samples;
    std::vector<HistogramBin> bins;   // [low, high, count]
    double min, max, mean, stddev;
};`, "cpp")}

    <p>Bin edges are linear over ${eq("[\\min E,\\,\\max E]")} with 48 bins.
    The UI plots these histograms live on the "electron energy" mode.</p>

    <h2>Charge balance check</h2>

    <p>Plasma quasi-neutrality: total electron weight should match the
    weighted sum of ion charge states. demoexcimer computes the residual:</p>

    ${eqBlock("\\Delta Q = N_{e^-} - \\sum_{Z = 1}^{5} Z\\,N_{\\mathrm{Kr}^{Z+}}")}

    ${code(`double charge_balance_error() const {
    return electron_weight
         - 1.0 * species[Species::KrIon1]
         - 2.0 * species[Species::KrIon2]
         - 3.0 * species[Species::KrIon3]
         - 4.0 * species[Species::KrIon4]
         - 5.0 * species[Species::KrIon5];
}`, "cpp")}

    <p>This should be exactly zero modulo floating-point round-off in a
    conservation-respecting model. The smoke test
    <code>--conservation-smoke</code> exercises this.</p>

    <h2>Time-series history</h2>

    <p>${ic("HistorySample")} records a snapshot per step. The history is a
    ring buffer capped at 1200 samples (about 2.4 ns at the default
    ${eq("\\Delta t = 2\\times 10^{-13}\\,\\mathrm{s}")}). Older samples are
    dropped, so for long simulation campaigns rely on the HDF5 export instead
    of the in-memory history.</p>

    <h2>Exports</h2>

    <h3>HDF5 time-shot capture</h3>

    <p>${ic("Simulation::export_hdf5_timeshots")} runs the simulation forward
    for a given <em>window</em>
    (${eq("\\Delta t_\\mathrm{window}")}), writing a snapshot every
    ${eq("\\Delta t_\\mathrm{sample}")}. Each snapshot contains:</p>

    <ul>
      <li>Per-particle (species, position, velocity, weight, kinetic energy)</li>
      <li>Grid arrays (rho, phi, Ex, Ey)</li>
      <li>Diagnostic aggregates</li>
    </ul>

    <p>An optional progress callback receives ${ic("Hdf5Progress")} per sample
    with elapsed wall time and ETA, used by the UI to drive a progress dialog.</p>

    ${details("Default capture parameters",
      `<p>${ic("plasma_params.hdf5_capture_window_s")} defaults to
      ${eq("5\\times 10^{-12}\\,\\mathrm{s}")} (25 default time steps), and
      ${ic("plasma_params.hdf5_sample_interval_s")} defaults to
      ${eq("5\\times 10^{-14}\\,\\mathrm{s}")} (every quarter step), giving
      ~100 snapshots per capture. Adjust both to suit your campaign.</p>`)}

    <h3>HTML/CSV statistics page</h3>

    <p>${ic("Simulation::export_statistics_page(html, csv, error)")} writes
    a self-contained HTML page summarizing the current state and history,
    plus a CSV table of the time-series ring buffer. See
    ${srcRef("src/io/html_export.cpp")}. Examples of generated pages live in
    the repo root as <code>bench_*.html</code>.</p>

    <h2>Smoke tests</h2>

    <p>${srcRef("src/main.cpp")} ships three end-to-end smoke tests that the
    binary itself can run:</p>

    ${table(
      ["Flag", "What it checks"],
      [
        ["<code>--conservation-smoke[=N]</code>", "Total Kr nuclei conserved across ionization; charge balance bounded"],
        ["<code>--threshold-smoke</code>",         "Per-channel ionization thresholds correct; sub-threshold electrons never ionize Kr"],
        ["<code>--bounded-growth-smoke[=N]</code>", "Particle array stays below a bound (initial + max_charge × krypton_macros)"],
      ],
    )}

    <p>These are not unit tests — they exercise the full step loop. Run after
    any change that touches MCC, the pusher, or species accounting.</p>
  `,
};
