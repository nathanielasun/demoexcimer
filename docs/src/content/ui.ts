import type { Section } from "./index";
import { srcRef, ic, table, callout } from "../render";

export const ui: Section = {
  id: "ui",
  title: "UI Layer (FLTK + OpenGL)",
  group: "Physics & Implementation",
  lead: "The viewer is a thin wrapper around excimer_core — a 1240×820 FLTK window with a left-side OpenGL canvas and a right-side parameter panel.",
  render: () => `
    <p>The UI is the only part of demoexcimer that may use raw <code>new</code>
    (FLTK requires it for widget construction). It lives entirely in
    ${srcRef("src/ui/app.cpp")} and ${srcRef("src/ui/view.cpp")}, with the
    ${ic("App")} class in ${srcRef("include/demoexcimer/ui/app.h")} owning the
    ${ic("Simulation")} and dispatching idle callbacks to advance it.</p>

    <h2>Components</h2>

    ${table(
      ["File", "Role"],
      [
        [srcRef("src/ui/view.cpp") + " (~635 lines)", "OpenGL canvas. Particle scatter rendering, grid heatmap, history line plots, energy histograms"],
        [srcRef("src/ui/app.cpp"), "FLTK window setup, control panel widgets, idle pump, export dialogs"],
        [srcRef("src/ui/labels.cpp"), "Human-readable names for polarization / boundary / plot modes"],
        [srcRef("src/ui/species_panel.cpp"), "Species inventory FLTK window (counts + layer state)"],
        [srcRef("include/demoexcimer/ui/view_params.h"), "Viewport-only draw fraction and layer toggles"],
      ],
    )}

    <h2>Control panel layout</h2>

    <p>The right-hand scroll panel is grouped by concern (top to bottom):</p>

    ${table(
      ["Section", "Contents"],
      [
        ["Run bar", "Start/Pause, Reset, Kick, Export (HTML + CSV statistics)"],
        ["Core model", "Seed count, boundary bounce, boundary mode, thermal kick"],
        ["View", "Plot overlay, viewport draw %, species layers, heatmap/E-field toggles, species inventory window"],
        ["Krypton plasma", "Time step, gas pressure/temperature, domain size, slab thickness, seed energy, superparticle weight, ion-density stop"],
        ["PIC grid", "Poisson grid cols/rows, SOR iterations and omega"],
        ["HDF5 export", "Capture window, sample interval, export button, progress"],
        ["Electric / magnetic field", "Microwave enable, polarization, field amplitudes and geometry, Bz"],
        ["Backend & benchmark", "CPU/Metal backend, headless benchmark preset"],
      ],
    )}

    <h2>What you can change live</h2>

    <p>All parameters in ${ic("SimParams")} (run flags, field configuration,
    boundary mode) and ${ic("PlasmaParams")} (gas, grid, time step) are
    editable while the simulation is running. The UI:</p>

    <ol>
      <li>Mutates the parameter struct directly.</li>
      <li>Calls ${ic("sanitize_physical_params")} on the next step (or immediately
      for PIC grid edits).</li>
      <li>${ic("compute_fields")} reconfigures the grid if cols/rows changed.</li>
    </ol>

    <p>The <strong>PIC grid</strong> section exposes ${ic("grid_cols")},
    ${ic("grid_rows")}, ${ic("poisson_iterations")}, and
    ${ic("poisson_sor_omega")}. Changing resolution or solver settings calls
    ${ic("sanitize_physical_params")}, ${ic("compute_fields")}, and
    ${ic("compute_diagnostics")} on Enter without a full ${ic("reset()")} —
    particles are kept; field arrays are reallocated and re-solved.</p>

    <p>Backend hot-swap (CPU ↔ Metal) is available from the panel and is safe
    between steps — see <a href="#backends">Backends → Hot-swap protocol</a>.</p>

    <h2>Viewport display (view-only)</h2>

    <p>Rendering options live in ${ic("ViewParams")} on the OpenGL
    ${ic("View")} — they never change ${ic("Simulation::particles")} or
    physics. Controls in the <strong>View</strong> panel:</p>

    <ul>
      <li><strong>Viewport draw %</strong> — stable subsample of superparticles
      for FPS (hash by index; not random flicker).</li>
      <li><strong>Species layers</strong> — per-species checkboxes (e⁻, Kr,
      Kr⁺…Kr⁵⁺) plus Show all / Hide all.</li>
      <li><strong>Charge heatmap / E-field overlay</strong> — toggle background
      layers without affecting Poisson.</li>
      <li><strong>Species counts…</strong> — opens a dedicated
      ${ic("SpeciesPanel")} window with weighted counts, macro counts, and
      layer visibility; the main HUD omits per-species N_* lines while it is
      open.</li>
    </ul>

    <h2>Plot modes</h2>

    ${table(
      ["Mode", "Display"],
      [
        ["overview",         "Particle scatter + grid heatmap"],
        ["electron energy",  "Energy histogram"],
        ["ion density history", "Time-series line plot"],
        ["ionization rate",  "Time-series of per-channel ionization rate"],
        ["charge and potential", "ρ and φ grid contours"],
        ["absorbed power",   "Time-series of microwave absorbed power density"],
        ["species populations", "Stacked per-species counts over time"],
      ],
    )}

    ${callout("UI is the only consumer of public Simulation members",
      `<p>${ic("particles")}, ${ic("history")}, ${ic("params")},
      ${ic("plasma_params")}, ${ic("diagnostics")}, ${ic("grid")},
      ${ic("time")} are all public on ${ic("Simulation")}. That is to keep
      the renderer simple — it reads everything directly without virtual
      dispatch or accessor noise. The trade-off is that callers can mutate
      anything; the convention is that only the UI mutates parameters,
      and only ${ic("Simulation::step")} mutates physics state.</p>`)}
  `,
};
