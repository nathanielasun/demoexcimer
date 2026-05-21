import type { Section } from "./index";
import { eq, eqBlock, callout, details, ic, table, srcRef } from "../render";

export const driveFields: Section = {
  id: "drive-fields",
  title: "Electric drive & magnetic field",
  group: "Physics & Implementation",
  lead: "How external E and B are applied in demoexcimer: drive modes, plane-wave vs beam, uniform Bz vs B(x,y), and coupling to the Higuera–Cary push.",
  render: () => `
    <h2>Field decomposition</h2>
    <p>At push time each charged macro-particle sees:</p>
    ${eqBlock("\\mathbf{E} = \\mathbf{E}_{\\mathrm{self}}(\\mathbf{x}) + \\mathbf{E}_{\\mathrm{drive}}(\\mathbf{x}, t), \\qquad \\mathbf{B} = \\mathbf{B}(\\mathbf{x}, t)")}
    <p>
      ${ic("E_self")} comes from the Poisson grid (${srcRef("src/fields/poisson_grid.cpp")}).
      ${ic("E_drive")} and ${ic("B")} are assembled by
      ${srcRef("include/demoexcimer/fields/field_system.h")} from
      ${ic("SimParams")} / ${ic("PlasmaParams")}.
    </p>

    <h2>Electric drive modes</h2>
    ${table(
      ["Mode", "E_drive", "Typical KrF use"],
      [
        ["Off", "0", "Chemistry / Poisson-only tests"],
        ["SelfFieldOnly", "0 (only E_self)", "Discharge-pumped gap"],
        ["PlaneWave", "E_0 cos Φ propagating plane wave", "RF preionization; k may be 0 or finite"],
        ["UniformAC", "Plane wave with k = 0 forced", "Small domain, spatially uniform AC"],
        ["GaussianBeam", "Plane wave × exp(−r_⊥²/w_0²)", "Localized pump channel"],
        ["ElectronBeamDeposition", "No oscillating E; heating kernel", "E-beam pumped KrF"],
      ],
    )}

    ${details("Plane-wave vs uniform AC",
      `<p>Both use the same analytic form in ${srcRef("src/fields/electric_drive.cpp")}:</p>
      ${eqBlock("\\Phi = 2\\pi f t - k(\\cos\\theta\\, x + \\sin\\theta\\, y) + \\phi_0")}
      <p><strong>UniformAC</strong> clamps ${eq("k = 0")} — strictly no spatial phase variation.
      <strong>PlaneWave</strong> allows finite ${eq("k")}; for micron domains at 2.45 GHz,
      ${eq("k \\approx 0")} is usually appropriate unless modeling wavelength-scale structure.</p>`)}

    ${details("Gaussian beam",
      `<p>${eq("\\mathbf{E}_{\\mathrm{beam}} = \\mathbf{E}_{\\mathrm{pw}} \\times \\exp(-r_\\perp^2 / w_0^2)")}.
      Parameters: <code>beam_center_x_m</code>, <code>beam_center_y_m</code>, <code>beam_waist_m</code>.</p>`)}

    ${details("Electron-beam deposition",
      `<p>Not an oscillating field. ${srcRef("src/fields/field_system.cpp")}
      <code>apply_electron_beam_heating</code> adds energy to electrons inside
      <code>ebeam_radius_m</code> from <code>ebeam_power_w</code>.</p>`)}

    <h2>Magnetic field</h2>
    <p><code>MagneticFieldKind::Uniform</code>: constant
    ${eq("(B_x, B_y, B_z)")} from ${ic("SimParams")}.</p>
    <p><code>MagneticFieldKind::GridPrescribed</code>: bilinear
    ${eq("B_x, B_y, B_z")} on the same grid as Poisson
    (${srcRef("src/fields/magnetic_grid.cpp")}). GPU push falls back to CPU when the grid B is active.</p>

    <h2>ECR diagnostics</h2>
    <p>When ${eq("B_z \\neq 0")}, diagnostics report:</p>
    <ul>
      <li>${eq("f_{ce} = |e| B / (2\\pi m_e)")} → <code>omega_ce_hz</code></li>
      <li>${eq("r_L")} from mean electron energy → <code>r_larmor_m</code></li>
      <li>${eq("\\Delta t / T_g")} → <code>dt_gyro_ratio</code> (should be ≪ 1 to resolve gyration)</li>
    </ul>

    <h2>Absorbed power</h2>
    <p>Per step, power uses the drive field only (default), or
    <code>include_self_field_in_absorbed_power</code> for discharge mode:</p>
    ${eqBlock("P_p = q_s w_s \\mathbf{E}_{\\mathrm{used}} \\cdot \\mathbf{v}_s")}

    ${callout("Presets",
      `<p><code>apply_drive_preset</code> in ${srcRef("src/core/drive_presets.cpp")}:
      <code>uniform_ac</code>, <code>discharge_krf</code>, <code>ebeam_krf</code>, <code>gaussian_beam</code>.</p>`)}
  `,
};
