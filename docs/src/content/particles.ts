import type { Section } from "./index";
import { eq, eqBlock, code, table, srcRef, ic, details, paramsTable, callout } from "../render";

export const particles: Section = {
  id: "particles",
  title: "Particles & Species",
  group: "Physics & Implementation",
  lead: "Macro-particles, the weighted superparticle scheme, and the seven tracked species.",
  render: () => `
    <h2>The Particle struct</h2>
    <p>Every simulated entity — electrons, neutrals, all charge states of krypton ions — is stored uniformly:</p>
    ${code(`struct Particle {
    Species species          = Species::Electron;
    Vec2    pos_m;            // 2D position
    Vec3    vel_m_s;          // ordinary 3-velocity (synced from proper)
    Vec3    proper_vel_m_s;   // u = γv — primary state
    double  weight     = 1.0; // physical-particle weight
    double  kinetic_energy_ev = 0.0; // cache, refreshed in MCC / diag
};`, "cpp")}

    <p>The pusher stores and integrates the relativistic
    <strong>proper velocity</strong> ${eq("\\mathbf{u} = \\gamma \\mathbf{v}")}
    rather than ${eq("\\mathbf{v}")} directly, so it stays well-behaved as
    ${eq("|\\mathbf{v}| \\to c")}. Ordinary velocity is recomputed via</p>
    ${eqBlock("\\gamma = \\sqrt{1 + \\frac{|\\mathbf{u}|^2}{c^2}}, \\qquad \\mathbf{v} = \\mathbf{u}/\\gamma")}

    ${callout("Why position is 2D but velocity is 3D",
      `<p>The Lorentz force ${eq("\\mathbf{v} \\times \\mathbf{B}_z\\hat z")}
      mixes the in-plane velocity into a perpendicular kick. To resolve gyration
      with a uniform out-of-plane ${eq("B_z")}, the velocity needs the
      ${eq("v_z")} component even when positions are confined to the plane.
      Out-of-plane drift in ${eq("z")} is simply discarded — see
      <a href="#limitations">Limitations</a>.</p>`)}

    <h2>Species</h2>
    ${code(`enum class Species {
    Electron  = 0,  // q = -e,  m = m_e
    NeutralKr = 1,  // q =  0,  m = m_Kr
    KrIon1    = 2,  // Kr+,    q = +e,
    KrIon2    = 3,  // Kr++,   q = +2e,
    KrIon3    = 4,  // Kr3+,   q = +3e,
    KrIon4    = 5,  // Kr4+,   q = +4e,
    KrIon5    = 6   // Kr5+,   q = +5e
};`, "cpp")}

    <p>The integer values are part of the wire format for Metal kernels
    (<code>GPUParticle::species</code>) and the HDF5 export schema. Do not
    renumber.</p>

    ${table(
      ["Species", "Symbol", "Charge", "Mass (kg)", "Ionization threshold to next (eV)"],
      [
        [ic("Electron"),  "e⁻",   "−e", "9.10938×10⁻³¹", "—"],
        [ic("NeutralKr"), "Kr",   " 0", "1.3915×10⁻²⁵",  "13.9996055"],
        [ic("KrIon1"),    "Kr⁺",  "+e", "1.3915×10⁻²⁵",  "24.35984"],
        [ic("KrIon2"),    "Kr²⁺", "+2e","1.3915×10⁻²⁵",  "36.950"],
        [ic("KrIon3"),    "Kr³⁺", "+3e","1.3915×10⁻²⁵",  "52.5"],
        [ic("KrIon4"),    "Kr⁴⁺", "+4e","1.3915×10⁻²⁵",  "64.7"],
        [ic("KrIon5"),    "Kr⁵⁺", "+5e","1.3915×10⁻²⁵",  "terminal"],
      ],
    )}

    <p>Thresholds come from NIST atomic data, embedded in ${srcRef("include/demoexcimer/core/constants.h")}
    as <code>KR_IONIZATION_EV_1 … _5</code>. Kr⁵⁺ is a terminal state — the
    code refuses to advance it further (<code>next_ionized_species(Kr5+) = Kr5+</code>).</p>

    <h2>The weighted superparticle scheme</h2>

    <p>Each macro-particle represents many physical particles. The
    <code>weight</code> field is a real number giving the count. A diagnostic
    such as electron density is then a weighted sum:</p>

    ${eqBlock("n_e(\\mathbf{x}, t) \\;=\\; \\frac{1}{V_{\\text{cell}}} \\sum_{p \\in e^-} w_p \\, S(\\mathbf{x} - \\mathbf{x}_p)")}

    <p>where ${eq("S")} is the cloud-in-cell shape function (see
    <a href="#fields">Fields</a>). Charge deposited per particle scales as
    ${eq("q_s \\cdot w_p")}, so the weight directly controls the strength of the
    self field.</p>

    ${details("Reset-time weight reconciliation",
      `<p>${srcRef("src/simulation.cpp")} resets the weight to satisfy the user's
      requested seed ion density:</p>
      ${code(`const double seed_ions_real = seed_ion_density_cm3 * 1.0e6 * V;
const double weight_from_density = seed_ions_real / seed_count;
const double weight = std::max(superparticle_weight, weight_from_density);`, "cpp")}
      <p>So <code>superparticle_weight</code> acts as a <strong>lower bound</strong>:
      if the user asks for more physical ions than <code>seed_count</code> macros
      can carry at the configured weight, the weight is automatically raised.
      Neutral Kr macros carry the gas-inventory excess ${eq("N_\\mathrm{Kr,gas} = pV/(k_B T) - N_\\mathrm{ion,real}")}.</p>`)}

    <h2>Parameter knobs</h2>
    <p>From ${srcRef("include/demoexcimer/core/params.h")} — these are the
    user-tunable dials exposed in the UI and on the command line.</p>
    ${paramsTable([
      { name: "seed_particle_count", value: "1024",     note: "Number of superparticles per initial species (electron, Kr⁺)" },
      { name: "dt_s",                value: "2×10⁻¹³ s",note: "Time step. Smaller for stronger fields or denser plasma" },
      { name: "domain_width_um",     value: "1.0",      note: "Width of the simulation box (μm)" },
      { name: "domain_height_um",    value: "1.0",      note: "Height (μm)" },
      { name: "slab_thickness_um",   value: "1.0",      note: "Out-of-plane extent (used only for volume normalization)" },
      { name: "pressure_pa",         value: "101325.0", note: "Background gas pressure (Pa); fixes initial neutral count via ideal gas law" },
      { name: "gas_temperature_k",   value: "300.0",    note: "Background and ion thermal temperature (K)" },
      { name: "seed_electron_temperature_ev", value: "2.5", note: "Initial electron energy: Maxwell-like via Γ(1.5, T̄/1.5)" },
      { name: "seed_ion_density_cm3",value: "1×10¹³",   note: "Target initial Kr⁺ density; reconciles macro-particle weight upward if needed" },
      { name: "superparticle_weight",value: "1.0",      note: "Lower bound on per-macro weight (see callout above)" },
      { name: "microwave_frequency_hz", value: "2.45×10⁹", note: "Drive frequency. 2.45 GHz is the ISM band; commonly used in plasma experiments" },
      { name: "microwave_e0_v_m",    value: "2.5×10⁶",  note: "Drive field amplitude (V/m)" },
      { name: "grid_cols / grid_rows", value: "33 / 33", note: "Poisson grid resolution. Clamped to [3, 16384] each, total ≤ 16M nodes" },
      { name: "poisson_iterations",  value: "80",       note: "SOR sweeps per field solve" },
      { name: "poisson_sor_omega",   value: "1.72",     note: "SOR relaxation. Clamped to [1.0, 1.95]" },
    ], { name: "Field", value: "Default", note: "Meaning" })}
  `,
};
