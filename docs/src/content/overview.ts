import type { Section } from "./index";
import { eq, eqBlock, callout, details, ic, table, srcRef } from "../render";

export const overview: Section = {
  id: "overview",
  title: "Overview",
  group: "Getting Started",
  lead: "demoexcimer is a 2D electrostatic particle-in-cell (PIC) simulator for low-temperature krypton plasma, with a CPU reference backend and an Apple Metal GPU backend.",
  render: () => `
    <p>
      The code follows the standard explicit PIC loop: charged particles deposit
      onto a structured grid, the grid solves the Poisson equation for the
      self-consistent potential, the resulting electric field is interpolated
      back to particle positions, and a relativistic Higuera-Cary pusher
      advances each particle in time. Between pushes a Monte-Carlo Collision
      (MCC) module handles electron–krypton elastic scattering, excitation, and
      successive impact ionization (Kr⁰ → Kr⁵⁺).
    </p>

    <p>
      The physics is intentionally simplified to keep the code readable: a
      uniform out-of-plane magnetic field
      ${eq("B_z")}, no electromagnetic waves on the grid (a microwave drive is
      added analytically), single-precision GPU compute, and a hardcoded gas
      (krypton) with linearly interpolated cross-section tables. This is a
      teaching and exploration code, not a production research tool — read the
      <a href="#limitations">Limitations</a> section before drawing conclusions
      from results.
    </p>

    ${callout("Scope",
      `<p>2D Cartesian electrostatic PIC, single species of fluid background (Kr),
      explicit time integration, with an analytic plane-wave microwave drive
      ${eq("\\mathbf{E}_{\\mathrm{mw}}(\\mathbf{x}, t)")} superimposed onto the
      grid-solved self field ${eq("\\mathbf{E}_{\\mathrm{self}}")}.</p>`)}

    <h2>What the simulator computes</h2>

    <p>At each time step ${eq("\\Delta t")}, demoexcimer advances the system from
    ${eq("t \\to t + \\Delta t")} by approximating the coupled
    Vlasov–Poisson system</p>

    ${eqBlock("\\frac{\\partial f_s}{\\partial t} + \\mathbf{v} \\cdot \\nabla_\\mathbf{x} f_s + \\frac{q_s}{m_s}\\left( \\mathbf{E} + \\mathbf{v} \\times \\mathbf{B} \\right) \\cdot \\nabla_\\mathbf{v} f_s = \\left(\\frac{\\partial f_s}{\\partial t}\\right)_{\\!\\mathrm{coll}}")}

    ${eqBlock("\\nabla^2 \\phi = -\\frac{\\rho}{\\varepsilon_0}, \\qquad \\mathbf{E} = -\\nabla \\phi + \\mathbf{E}_{\\mathrm{mw}}(\\mathbf{x}, t)")}

    <p>where ${eq("f_s(\\mathbf{x}, \\mathbf{v}, t)")} is the distribution
    function for species ${eq("s \\in \\{e^-, \\mathrm{Kr}, \\mathrm{Kr}^+, \\ldots, \\mathrm{Kr}^{5+}\\}")},
    and the collision operator on the right-hand side is realized by a
    Monte-Carlo scheme on individual macro-particles.</p>

    <h2>Code at a glance</h2>

    ${table(
      ["Component", "Files", "Role"],
      [
        ["Simulation orchestration", srcRef("src/simulation.cpp") + " · " + srcRef("include/demoexcimer/simulation.h"), "Wires the step loop, MCC, boundaries, diagnostics"],
        ["Field solver", srcRef("src/fields/poisson_grid.cpp"), "CIC deposition, SOR Poisson, central-difference E-field"],
        ["Particle pusher", srcRef("src/pusher/pusher.cpp"), "Higuera-Cary relativistic update"],
        ["Cross sections", srcRef("src/mcc/cross_section.cpp"), "Tabulated Kr elastic / excitation / ionization"],
        ["CPU backend", srcRef("src/backend/cpu/cpu_backend.cpp"), "Reference implementation of the per-step ops"],
        ["Metal backend", srcRef("src/backend/metal/metal_backend.mm"), "GPU kernels — atomic CIC deposit, red-black SOR, fused gather+push"],
        ["UI", srcRef("src/ui/app.cpp") + " · " + srcRef("src/ui/view.cpp"), "FLTK + OpenGL viewer"],
        ["Benchmark / smoke tests", srcRef("src/bench/benchmark.cpp") + " · " + srcRef("src/main.cpp"), "Preset particle/grid sizes, ionization conservation tests"],
      ],
    )}

    ${details("Why \"demo\"?",
      `<p>The file size budget (~5,000 lines across all of ${ic("src/")} and
      ${ic("include/")}) and the deliberate simplifications (2D only, uniform
      ${eq("B_z")}, hardcoded gas) are chosen so a reader can hold the whole
      program in their head. The pieces match the textbook PIC loop one-to-one,
      so the code is meant to be read as a working complement to Birdsall &amp;
      Langdon (1985) or Tskhakaya et al. (2007).</p>`)}
  `,
};
