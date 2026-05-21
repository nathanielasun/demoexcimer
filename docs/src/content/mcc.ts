import type { Section } from "./index";
import { eq, eqBlock, code, callout, details, srcRef, ic } from "../render";

export const mcc: Section = {
  id: "mcc",
  title: "Monte-Carlo Collisions & Ionization",
  group: "Physics & Implementation",
  lead: "Electron–krypton elastic, excitation, and successive impact ionization. Plus ion–neutral drag for Kr⁺..Kr⁵⁺.",
  render: () => `
    <h2>The null-collision-free scheme</h2>

    <p>demoexcimer uses a direct, per-particle event sampler (sometimes called the
    "real" Monte-Carlo scheme, in contrast to Nanbu's null-collision method).
    For each electron at each step, the total collision rate against the
    neutral background is</p>

    ${eqBlock("\\nu_{\\mathrm{tot}}(E) \\;=\\; n_\\mathrm{Kr}^{(0)}\\,\\sigma_\\mathrm{el}(E)\\,v \\;+\\; n_\\mathrm{Kr}^{(0)}\\,\\sigma_\\mathrm{exc}(E)\\,v \\;+\\; \\sum_{Z=0}^{4} n_\\mathrm{Kr}^{(Z)}\\,\\sigma_\\mathrm{ion}^{(Z)}(E)\\,v")}

    <p>where ${eq("E = \\frac{1}{2} m_e v^2")} is the electron kinetic energy,
    ${eq("v")} its speed, and ${eq("n_\\mathrm{Kr}^{(Z)}")} the number density
    of Kr in charge state Z (Z = 0 is neutral). Probability of a collision in
    the step:</p>

    ${eqBlock("P_{\\mathrm{coll}} = 1 - e^{-\\nu_{\\mathrm{tot}}(E)\\,\\Delta t}")}

    <p>A uniform random sample ${eq("\\xi \\in [0, 1)")} decides whether the
    event fires; if it does, a second sample partitions among the channels by
    their rate contributions. See ${srcRef("src/simulation.cpp")}
    <code>::perform_mcc</code>.</p>

    ${callout("Probability is hard-clamped at 0.95",
      `<p>${ic("clamp_value(probability, 0.0, 0.95)")} caps the event
      probability. This protects against ${eq("\\nu \\Delta t \\gg 1")} (where
      the Poisson assumption breaks anyway), at the cost of silently
      under-sampling collisions in very dense or very long-${eq("\\Delta t")}
      configurations. See <a href="#limitations">Limitations</a>.</p>`,
      "warn")}

    <h2>Cross sections</h2>

    <p>${srcRef("src/mcc/cross_section.cpp")} ships three sparse tables of
    ${eq("(E_\\mathrm{eV},\\,\\sigma\\,[\\mathrm{m}^2])")} pairs, linearly
    interpolated by ${ic("CrossSectionTable::sample(energy_ev)")}. The tables
    are approximations; consult a reference like the LXcat database for
    fits to experimental data when accuracy matters.</p>

    ${details("Elastic — Kr electron momentum-transfer",
      code(`{
  { 0.0,   6.0e-20},
  { 0.2,   7.0e-20},
  { 1.0,   6.5e-20},
  { 5.0,   5.2e-20},
  {10.0,   4.2e-20},
  {20.0,   3.2e-20},
  {50.0,   2.2e-20},
  {100.0,  1.6e-20},
  {500.0,  8.0e-21}
}`, "cpp"))}

    ${details("Excitation — Kr electronic excitation (lumped, threshold 10.6 eV)",
      code(`{
  { 0.0,                  0.0},
  {KR_EXCITATION_EV,      0.0},  // = 10.6 eV
  {12.0,             2.0e-21},
  {15.0,             9.0e-21},
  {20.0,             1.5e-20},
  {50.0,             1.1e-20},
  {100.0,            7.0e-21},
  {500.0,            2.0e-21}
}`, "cpp"))}

    ${details("Ionization — Kr impact ionization, threshold 13.9996 eV",
      code(`{
  { 0.0,                       0.0},
  {KR_IONIZATION_EV,           0.0},  // = 13.9996055 eV
  {18.0,                  3.0e-21},
  {25.0,                  1.1e-20},
  {50.0,                  3.0e-20},
  {100.0,                 4.0e-20},
  {200.0,                 3.3e-20},
  {500.0,                 2.0e-20}
}`, "cpp"))}

    ${callout("Same shape for all successive ionizations",
      `<p>demoexcimer uses the Kr neutral ionization curve, with its energy axis
      shifted by ${eq("E \\to E - E_\\mathrm{th}^{(Z)} + E_\\mathrm{th}^{(0)}")},
      for every channel from Kr → Kr⁺ through Kr⁴⁺ → Kr⁵⁺:</p>
      ${code(`double shifted_ionization_cross_section(
    const CrossSectionTable& base, double E_eV, double threshold_eV) {
    if (E_eV <= threshold_eV) return 0.0;
    const double shifted = E_eV - threshold_eV + KR_IONIZATION_EV_1;
    return base.sample(shifted);
}`, "cpp")}
      <p>This is wrong in detail — successive ionization cross sections have
      different magnitudes and shapes — but it preserves the qualitative
      threshold behavior. Replace with channel-specific tables if you need
      quantitative Kr-ladder kinetics.</p>`,
      "warn")}

    <h2>Event channels</h2>

    <h3>Elastic scatter</h3>

    <p>Isotropic in 3D; the new velocity has the same energy:</p>

    ${eqBlock("\\mathbf{v}_\\mathrm{new} = |\\mathbf{v}_\\mathrm{old}|\\,\\hat{\\Omega}, \\quad \\hat\\Omega \\sim \\mathcal U(S^2)")}

    <p>Implemented by ${ic("scatter_electron_isotropic(p, E, rng)")}, which
    resamples the direction from a uniform unit-sphere distribution and rebuilds
    proper velocity.</p>

    ${callout("This is not a physical scatter — it's an isotropization",
      `<p>A true elastic momentum-transfer collision against a stationary,
      massive target retains nearly all of the electron's energy and randomizes
      the direction. demoexcimer implements exactly that limit
      (no recoil energy loss). For the cold (300 K) Kr background this is
      a good approximation since ${eq("m_e/m_\\mathrm{Kr} \\sim 10^{-5}")}.</p>`)}

    <h3>Excitation</h3>

    <p>The electron loses ${eq("E_\\mathrm{exc} = 10.6\\,\\mathrm{eV}")} (a lumped
    single-level approximation) and then isotropically scatters with the
    remaining energy:</p>

    ${eqBlock("E_\\mathrm{after} = \\max(0.02,\\; E_\\mathrm{before} - 10.6\\,\\mathrm{eV})")}

    <p>The excited Kr state is <em>not</em> tracked — demoexcimer discards the
    metastable population. See <a href="#limitations">Limitations</a>.</p>

    <h3>Impact ionization</h3>

    <p>This is the only channel that produces new particles. When the event
    fires on charge state Z, demoexcimer:</p>

    <ol>
      <li>Selects a target macro-particle of species
        ${eq("\\mathrm{Kr}^{Z+}")} weighted by ${ic("weight")} (so larger macros
        are more likely chosen).</li>
      <li>Advances it: <code>target.species = next_ionized_species(target.species)</code>.</li>
      <li>Computes the excess energy ${eq("\\Delta E = E - E_\\mathrm{th}^{(Z)}")}.</li>
      <li>Samples a secondary-electron energy ${eq("E_s")} uniformly in
        ${eq("[0.02, \\min(0.7\\Delta E, 3 T_e)]")}, the primary keeps
        ${eq("\\Delta E - E_s")}.</li>
      <li>Inserts a fresh electron macro-particle at the event position with
        weight equal to the target's weight and isotropic velocity at energy
        ${eq("E_s")}.</li>
      <li>Increments per-channel and cumulative counters.</li>
    </ol>

    ${details("Secondary-electron energy partition",
      `<p>The split is:</p>
      ${code(`const double excess_ev = std::max(0.02, primary.kinetic_energy_ev - threshold_ev);
const double secondary_cap = std::min(
    0.70 * excess_ev,
    3.0 * plasma_params.seed_electron_temperature_ev);
std::uniform_real_distribution<double> split{0.02, std::max(0.03, secondary_cap)};
const double secondary_energy_ev = std::min(excess_ev - 0.01, split(rng));
const double primary_energy_ev   = std::max(0.01, excess_ev - secondary_energy_ev);`, "cpp")}
      <p>This is a deliberately ad-hoc partition. The full physical
      distribution (Opal, Peterson & Beaty 1971) is approximately
      ${eq("dN/dE_s \\propto 1/[1 + (E_s / B)^2]")} with ${eq("B \\sim 15\\,\\mathrm{eV}")} for Kr.
      Use the implemented partition only to study qualitative behavior.</p>`,
      "warn")}

    <h3>Charge balance and inventory</h3>

    ${callout("Why ionization advances target species, not weight",
      `<p>An ionization event converts one weight unit of Kr⁰ into one weight
      unit of Kr⁺, conserving total Kr nuclei exactly. The new electron's
      weight matches the target weight, so total charge is also conserved
      (positive on Kr⁺ balanced by negative on the new e⁻). The cumulative
      counters in <code>cumulative_ionization_by_channel</code> let you verify
      this conservation against ${ic("Diagnostics::charge_balance_error()")}.</p>`,
      "good")}

    <h2>Ion–neutral drag — Kr⁺ to Kr⁵⁺</h2>

    <p>Charged Kr ions are too massive to gather an analytically meaningful
    drift from MCC sampling on every step. demoexcimer instead applies a
    coarse-grained momentum-transfer drag with a single constant cross section:</p>

    ${eqBlock("\\nu_\\mathrm{drag}(v) = n_\\mathrm{Kr}^{(0)}\\,\\sigma_\\mathrm{drag}\\,\\max(50\\,\\mathrm{m/s},\\,v)")}

    ${eqBlock("\\mathbf{v}_\\mathrm{new} = \\mathbf{v}_\\mathrm{old}\\,e^{-\\nu_\\mathrm{drag}\\Delta t} + \\mathbf{v}_\\mathrm{th}\\bigl(1 - e^{-\\nu_\\mathrm{drag}\\Delta t}\\bigr)")}

    <p>${eq("\\sigma_\\mathrm{drag} = 10^{-18}\\,\\mathrm{m}^2")} is a hardcoded
    constant; the floor at ${eq("v \\ge 50\\,\\mathrm{m/s}")} prevents
    ${eq("\\nu = 0")} for nearly stationary ions. ${eq("\\mathbf{v}_\\mathrm{th}")}
    is a freshly sampled 3D Maxwell-Boltzmann at the gas temperature. The
    exponent is capped at 20 to prevent overflow.</p>

    ${callout("Drag treats all ion charge states identically",
      `<p>The same ${eq("\\sigma_\\mathrm{drag}")} is used for Kr⁺ through Kr⁵⁺,
      independent of charge state, energy, or charge-exchange physics. In
      reality, charge-exchange dominates over momentum transfer for low-energy
      Kr⁺ + Kr⁰, and the cross section depends on the charge state. The
      current treatment is good enough to keep ions from running away when
      a strong field is applied; do not derive ion mobility or recombination
      from it.</p>`,
      "warn")}

    <h2>Random number streams</h2>

    <p>A single ${ic("std::mt19937")} lives on the Simulation, seeded
    deterministically to <code>0x5eed1234</code> on construction and reseeded
    on every ${ic("Simulation::reset()")}. This makes runs bit-reproducible
    on the CPU backend.</p>

    ${callout("Metal backend has its own randomness — and isn't reproducible",
      `<p>The Metal pusher does not roll dice (MCC is host-only), so the
      device-side computation is deterministic. But because of single-precision
      arithmetic, repeated reductions, and undefined floating-point summation
      order across threadgroups, CPU and Metal runs do diverge over many
      steps even from an identical seed.</p>`,
      "warn")}
  `,
};
