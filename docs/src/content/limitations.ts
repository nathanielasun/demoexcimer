import type { Section } from "./index";
import { eq, callout, details, srcRef, ic } from "../render";

export const limitations: Section = {
  id: "limitations",
  title: "Limitations",
  group: "Operations",
  lead: "Things demoexcimer does not do, or does only approximately. Read before drawing physical conclusions from runs.",
  render: () => `
    <h2>Physical model</h2>

    ${details("2D Cartesian only — no axisymmetric, no 1D, no 3D",
      `<p>Position is 2D; velocity is 3D (because of v × B), but out-of-plane
      drift is discarded. Cylindrical or axisymmetric configurations would
      need a different grid topology and deposition geometry.</p>`)}

    ${details("Electrostatic — Maxwell's curl equations are not solved",
      `<p>Only Poisson's equation. There is no self-consistent radiation,
      no displacement current, no plasma-wave coupling, no skin-effect in
      conductors. The microwave drive is added analytically as a prescribed
      plane wave, not propagated.</p>`)}

    ${details("Uniform Bz only — no spatial B variation, no Bx/By",
      `<p>${ic("params.magnetic_bz")} is a single scalar applied identically
      everywhere. Magnetic mirrors, cusps, gradient drifts, and any field
      with components in the plane are not supported.</p>`)}

    ${details("Single gas: krypton, hardcoded",
      `<p>Species, masses, and cross sections are all Kr-specific
      (${srcRef("include/demoexcimer/core/species.h")},
      ${srcRef("src/mcc/cross_section.cpp")}). Switching to argon or another
      gas requires editing the species enum, mass/charge tables, ionization
      thresholds, and rebuilding cross-section tables.</p>`)}

    ${details("Krypton ladder terminates at Kr⁵⁺",
      `<p>${ic("next_ionized_species(Kr5+) == Kr5+")} — no further ionization
      occurs. In a real experiment, electrons with energies above ~78 eV can
      ionize Kr⁵⁺ → Kr⁶⁺ and so on. demoexcimer's Kr⁵⁺ acts as an unphysical
      reservoir at high electron temperatures.</p>`)}

    ${details("Cross-section tables are coarse, linearly interpolated, lumped",
      `<p>Each table has 8–9 points (${srcRef("src/mcc/cross_section.cpp")}).
      Excitation is a single lumped 10.6 eV level — Kr's real spectrum has
      dozens of levels with different thresholds. Successive ionization
      cross sections all share the Kr⁰ table shape, with a threshold shift —
      they are not channel-specific.</p>`)}

    ${details("Ion–neutral interaction is a phenomenological drag, not MCC",
      `<p>Charged Kr ions are not subjected to a sampled momentum-transfer
      event. Instead they relax exponentially toward a thermal velocity with
      a single hardcoded
      ${eq("\\sigma = 10^{-18}\\,\\mathrm{m}^2")}, independent of charge state
      or relative energy. No charge-exchange physics, no resonant resonance
      peaks, no Z-dependent mobility.</p>`)}

    ${details("No recombination",
      `<p>Once Kr is ionized, the only way back to a lower charge state is
      to stop the run and reset. Three-body recombination and dissociative
      recombination are not modelled, so over very long runs the ionization
      ladder will only ratchet upward.</p>`)}

    ${details("No metastables, no excited-state population tracking",
      `<p>Excitation events deduct energy from the impacting electron and
      isotropize it. The excited Kr atom is otherwise ignored — no decay
      photon, no stepwise ionization from a metastable. Stepwise ionization
      pathways (which dominate in real low-temperature plasmas) are absent.</p>`)}

    <h2>Numerical scheme</h2>

    ${details("Time step is not auto-adapted",
      `<p>${ic("plasma_params.dt_s")} is fixed at the user-set value for the
      whole run. None of the standard PIC stability conditions
      (${eq("\\omega_{pe}\\Delta t")}, ${eq("\\omega_{ce}\\Delta t")},
      Courant, MCC ${eq("\\nu\\Delta t")}) are checked or enforced. Too-large
      a step silently produces wrong results.</p>`)}

    ${details("MCC probability clamped to 0.95",
      `<p>For ${eq("\\nu_\\mathrm{tot}\\Delta t > 3")}, the cap at 0.95
      saturates and the Poisson assumption underlying
      ${eq("P = 1 - e^{-\\nu\\Delta t}")} no longer holds.
      Configurations at very high pressure or very fast electrons (e.g. a
      strong-field heating scenario) will undercount events.</p>`,
      "warn")}

    ${details("SOR ω clamped to [1.0, 1.95]",
      `<p>Below 1.0 reverts to Jacobi-like under-relaxation (slower); above
      2.0 diverges. The clamp prevents pathologies, but for very large grids
      the optimal ${eq("\\omega")} approaches 2 from below and the cap
      slightly limits convergence rate.</p>`)}

    ${details("Grid is capped at 16M nodes total",
      `<p>${ic("kMaxGridNodes = 16 * 1024 * 1024")}. For larger grids the
      axis with more cells is shrunk back. The cap exists to keep the
      Metal-side fixed-point buffer under ~64 MiB and to keep CPU iteration
      counts sane (each SOR sweep is O(cols×rows)).</p>`)}

    ${details("Particle array is reservation-limited to ~4 G entries",
      `<p>${ic("checked_particle_reserve")} caps at <code>UINT32_MAX</code>
      to keep GPU buffer indices in 32 bits. In practice memory will run out
      long before that limit (each <code>GPUParticle</code> is 48 B).</p>`)}

    ${details("History buffer capped at 1200 samples",
      `<p>${ic("max_history = 1200")} in ${srcRef("src/simulation.cpp")}.
      Older samples are dropped. For long campaigns use the HDF5
      time-shot export instead.</p>`)}

    <h2>Backend-specific</h2>

    ${callout("Single-precision Metal vs double CPU",
      `<p>Metal kernels and buffers use ${ic("float")}; CPU uses ${ic("double")}.
      Long runs diverge between backends; cross-backend comparisons should be
      treated as bounded-error rather than bit-equal.</p>`,
      "warn")}

    ${details("Metal CIC deposit can saturate (int path)",
      `<p>When float atomic deposit is unavailable, fixed-point atomic-int
      deposit caps at ${eq("\\pm 2.147 \\times 10^9")} with
      ${ic("RHO_FIXED_SCALE = 10^{6}")}. Saturated cells increment
      <code>deposit_saturated_cells</code> in diagnostics.</p>`,
      "warn")}

    ${details("Metal red-black SOR diverges in update order from serial Gauss-Seidel",
      `<p>The CPU updates in raster order; Metal updates all reds then all
      blacks. Both converge to the same φ but along different iterate
      trajectories — they are not bit-identical even in matched precision.</p>`)}

    ${details("CPU backend is single-threaded",
      `<p>No OpenMP, no MPI, no work-stealing. For multi-core scaling on a
      headless workstation, the Metal backend is the only path. There is no
      Linux GPU backend.</p>`)}

    <h2>Boundaries</h2>

    ${details("Two modes only: torus periodic or reflective",
      `<p>No absorbing wall, no PML, no biased electrode boundary, no
      injection / extraction surface. <code>boundary_bounce</code> is the
      coefficient of restitution for the reflective mode and is allowed to
      be > 1, which is unphysical (energy injection) — the code does not
      forbid this.</p>`)}

    ${details("Field boundary condition is fixed by mode",
      `<p>Dirichlet ${eq("\\phi = 0")} on the box edges (reflective) or fully
      periodic (torus). No mixed BCs, no Neumann walls, no biased electrodes.
      This is the single biggest limitation for matching laboratory
      experiments.</p>`)}

    <h2>Initial conditions</h2>

    ${details("Electron seeding uses Gamma(1.5, T̄/1.5), not strict Maxwell-Boltzmann",
      `<p>${ic("sample_maxwellian_energy_ev")} draws from
      ${eq("\\Gamma(\\alpha = 1.5,\\,\\theta = \\bar E/1.5)")} and floors at
      0.01 eV. This is a Maxwell-Boltzmann KE distribution in 3D
      (${eq("\\chi^2_3")}-like). Floor and discrete-tail effects mean it is
      not exactly thermal at very low energies — fine for warm electrons,
      noticeable for sub-eV plasmas.</p>`)}

    ${details("Initial Kr⁺ velocities are thermal, not drift",
      `<p>Seed ions are sampled from a Maxwell-Boltzmann at the gas
      temperature. There is no initial drift, no ambipolar diffusion setup;
      the user is expected to relax the plasma for a few hundred steps before
      treating the state as steady.</p>`)}

    <h2>Diagnostics</h2>

    ${details("Tₑ assumes isotropy",
      `<p>${eq("T_e = \\tfrac{2}{3}\\langle E\\rangle")} only holds for an
      isotropic distribution. Under a strongly polarized microwave drive,
      the parallel temperature can substantially exceed the perpendicular —
      the scalar Tₑ averages over both and obscures this anisotropy.</p>`)}

    ${details("Absorbed-power diagnostic uses post-push v",
      `<p>The dot product ${eq("\\mathbf{E}_{\\mathrm{mw}}\\cdot\\mathbf{v}")} is
      computed against the velocity at field time ${eq("t + \\Delta t/2")} in
      a leapfrog-staggered sense, but with the velocity that exists at the
      moment of the kernel call. This is consistent within
      ${eq("O(\\Delta t)")} but not symplectic — over many cycles the absorbed
      power may drift by a small bias.</p>`)}
  `,
};
