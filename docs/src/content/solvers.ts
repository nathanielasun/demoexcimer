import type { Section } from "./index";
import { eq, eqBlock, code, callout, details, srcRef, ic } from "../render";

export const solvers: Section = {
  id: "solvers",
  title: "Particle Pusher — Higuera-Cary",
  group: "Physics & Implementation",
  lead: "Relativistic, second-order, symplectic-like push that exactly preserves circular motion in a static B field — and unlike the standard Boris scheme, also stays accurate when E is comparable to v × B.",
  render: () => `
    <h2>The relativistic equation of motion</h2>

    <p>For a particle of charge ${eq("q")} and rest mass ${eq("m")}, the
    relativistic Lorentz equation in proper-velocity form is</p>

    ${eqBlock("\\frac{d\\mathbf{u}}{dt} \\;=\\; \\frac{q}{m}\\bigl(\\mathbf{E} + \\mathbf{v} \\times \\mathbf{B}\\bigr), \\qquad \\mathbf{u} = \\gamma \\mathbf{v}, \\qquad \\gamma = \\sqrt{1 + |\\mathbf{u}|^2 / c^2}")}

    <p>demoexcimer integrates this on a fixed time step ${eq("\\Delta t")} using
    the Higuera-Cary (2017) scheme, an improved variant of the classical
    Boris (1970) push. Like Boris it splits the update into a half-acceleration
    by E, a rotation by B, and another half-acceleration by E, but it computes
    the rotation γ in a way that stays consistent with the magnetic-only
    invariant ${eq("|\\mathbf{u}|^2 + (B\\cdot u)^2 / B^2")} even when E is
    large.</p>

    <h2>Step-by-step derivation as implemented</h2>

    <p>Code lives in ${srcRef("src/pusher/pusher.cpp")} and the equivalent
    GPU kernel in ${srcRef("src/backend/metal/kernels/push.metal")}. We walk
    through it line-by-line.</p>

    <h3>1. Half-step electric impulse</h3>

    ${eqBlock("\\mathbf{u}^{-} \\;=\\; \\mathbf{u}^{n} \\;+\\; \\tfrac{q\\,\\Delta t}{2 m}\\,\\mathbf{E}")}

    <p>This advances the proper velocity by half the field impulse. Let
    ${eq("\\mathbf{E}_{1/2} = \\tfrac{q\\Delta t}{2m}\\mathbf{E}")}.</p>

    ${code(`const double qm = q / m;
const double half_dt_qm = 0.5 * dt_s * qm;
const Vec3 electric_half = electric_v_m * half_dt_qm;
const Vec3 u_minus = p.proper_vel_m_s + electric_half;`, "cpp")}

    <h3>2. Higuera-Cary γ at the midpoint</h3>

    <p>Define the half-step magnetic vector ${eq("\\mathbf{b} = \\tfrac{q\\Delta t}{2m}\\mathbf{B}")}
    and the Lorentz factor at the post-E intermediate point</p>

    ${eqBlock("\\gamma^{-} = \\sqrt{1 + |\\mathbf{u}^{-}|^2 / c^2}")}

    <p>Then construct</p>

    ${eqBlock("\\sigma = (\\gamma^{-})^2 - |\\mathbf{b}|^2, \\qquad \\mathbf{b} \\cdot \\hat{\\mathbf{u}}^{-} = \\frac{\\mathbf{b} \\cdot \\mathbf{u}^{-}}{c}")}

    <p>and solve for the new γ at the rotation midpoint by</p>

    ${eqBlock("(\\gamma^{*})^{2} \\;=\\; \\tfrac{1}{2}\\!\\left[\\,\\sigma \\;+\\; \\sqrt{\\sigma^{2} \\;+\\; 4\\!\\left(|\\mathbf{b}|^{2} + (\\mathbf{b}\\cdot\\hat{\\mathbf{u}}^{-})^{2}\\right)}\\,\\right]")}

    <p>This is the heart of the Higuera-Cary improvement over Boris: instead of
    using ${eq("\\gamma^{-}")} directly to scale the rotation, it uses the
    consistent ${eq("\\gamma^{*}")} that satisfies the rotation invariant.
    For pure-B motion, ${eq("\\gamma^{*} = \\gamma^{-}")} and the schemes
    agree; with significant E, they diverge — and Higuera-Cary remains
    accurate where Boris does not.</p>

    ${code(`const Vec3 u_minus_over_c = u_minus / PHYSICAL_C;
const double gamma_minus = std::sqrt(1.0 + length2(u_minus_over_c));

const Vec3 b = magnetic_t * half_dt_qm;
const double b2 = length2(b);
const double b_dot_u = dot(b, u_minus_over_c);
const double gamma_minus2 = gamma_minus * gamma_minus;
const double sigma = gamma_minus2 - b2;
const double gamma_new2 = 0.5 * (
    sigma + std::sqrt(std::max(0.0, sigma * sigma
                              + 4.0 * (b2 + b_dot_u * b_dot_u)))
);
const double gamma_new = std::sqrt(std::max(gamma_new2, 1.0e-24));`, "cpp")}

    <h3>3. Boris-style rotation by B</h3>

    <p>With the corrected γ, define the rotation vector
    ${eq("\\mathbf{t} = \\mathbf{b} / \\gamma^{*}")} and the Cayley-style
    intermediate</p>

    ${eqBlock("\\mathbf{u}' = \\mathbf{u}^{-} + \\mathbf{u}^{-} \\times \\mathbf{t}, \\qquad \\mathbf{s} = \\frac{2\\,\\mathbf{t}}{1 + |\\mathbf{t}|^2}")}

    <p>Then apply</p>

    ${eqBlock("\\mathbf{u}^{+} = \\mathbf{u}^{-} + \\mathbf{u}' \\times \\mathbf{s}")}

    <p>This is a pure rotation: ${eq("|\\mathbf{u}^{+}| = |\\mathbf{u}^{-}|")}
    exactly (in real arithmetic). The Cayley form keeps it numerically
    stable for arbitrary ${eq("|\\mathbf{t}|")}.</p>

    ${code(`const Vec3 t_vec = b / gamma_new;
const Vec3 u_prime = u_minus + cross(u_minus, t_vec);
const Vec3 s_vec = t_vec * (2.0 / (1.0 + length2(t_vec)));
const Vec3 u_plus = u_minus + cross(u_prime, s_vec);`, "cpp")}

    <h3>4. Second half-step electric impulse</h3>

    ${eqBlock("\\mathbf{u}^{n+1} = \\mathbf{u}^{+} + \\mathbf{E}_{1/2}")}

    ${code(`p.proper_vel_m_s = u_plus + electric_half;
sync_velocity_from_proper(p);`, "cpp")}

    <p>And finally the position drift, applied separately in the gather-and-push
    kernel:</p>

    ${eqBlock("\\mathbf{x}^{n+1} = \\mathbf{x}^{n} + \\mathbf{v}^{n+1}\\,\\Delta t")}

    <h2>Why Higuera-Cary instead of Boris?</h2>

    ${callout("Failure mode of vanilla Boris",
      `<p>The classical Boris push uses ${eq("\\gamma^{-}")} for the rotation
      magnitude. For a particle moving perpendicular to a strong electric field
      (cyclotron motion in a crossed E + B), Boris gradually inflates the
      kinetic energy because ${eq("\\gamma^{-}")} doesn't account for the
      transient E impulse already applied. Higuera-Cary's
      ${eq("\\gamma^{*}")} fixes this — it solves a quadratic so the rotation
      preserves the right Lorentz invariant, regardless of E.</p>`)}

    <p>Properties relevant to demoexcimer:</p>
    <ul>
      <li><strong>Second-order accurate</strong> in ${eq("\\Delta t")}, same as Boris.</li>
      <li><strong>Exact gyration</strong> in a pure ${eq("\\mathbf{B}")} field — no spurious drift radius.</li>
      <li><strong>Robust under crossed E×B</strong>, which is the regime when
        the microwave drive (${eq("\\mathbf{E}_{\\mathrm{mw}}")}) and a uniform
        ${eq("B_z")} coexist (e.g. electron cyclotron resonance heating).</li>
      <li><strong>Time-reversible</strong> (up to floating-point), so the
        cumulative drift is bounded for long runs in a static field.</li>
    </ul>

    <h2>Velocity ↔ proper-velocity conversion</h2>

    <p>The pusher stores ${eq("\\mathbf{u}")} but reports
    ${eq("\\mathbf{v}")} for downstream code (deposition, microwave power):</p>

    ${eqBlock("\\mathbf{v} = \\mathbf{u} / \\sqrt{1 + |\\mathbf{u}|^2/c^2}")}

    <p>And the reverse, used when an event (ionization secondary, MCC scatter)
    sets a new velocity:</p>

    ${eqBlock("\\mathbf{u} = \\gamma \\mathbf{v}, \\qquad \\gamma = (1 - |\\mathbf{v}|^2/c^2)^{-1/2}")}

    <p>To avoid the singularity at ${eq("|\\mathbf{v}| = c")}, both functions
    clamp first: in <code>proper_from_velocity</code>, if
    ${eq("|\\mathbf{v}|^2 \\ge c^2")} the speed is rescaled to
    ${eq("0.999999\\,c")} and ${eq("\\beta^2")} is capped at
    ${eq("1 - 10^{-12}")}. demoexcimer does not simulate ultrarelativistic regimes.</p>

    <h2>Magnetic field in the push</h2>

    <p>The argument <code>magnetic_t</code> to <code>higuera_cary_push</code> is
    <strong>$\mathbf{B}$ in tesla</strong>, not the half-step vector
    ${eq("\\mathbf{b} = \\tfrac{q\\Delta t}{2m}\\mathbf{B}")} — the latter is
    formed inside the pusher.</p>

    ${eqBlock("\\mathbf{B}(\\mathbf{x}) \\leftarrow \\begin{cases} (B_x, B_y, B_z) & \\text{uniform} \\\\ \\text{bilinear}(B_x, B_y, B_z; \\mathbf{x}) & \\text{grid prescribed} \\end{cases}")}

    <p>
      Sampled per particle in ${srcRef("src/backend/cpu/cpu_backend.cpp")} via
      ${ic("FieldSystem::magnetic_at")}. For 2D positions, ${eq("v_z")} is still
      updated by ${eq("\\mathbf{v}\\times\\mathbf{B}")} but only
      ${eq("v_x, v_y")} advance ${eq("\\mathbf{x}")} — see
      <a href="#limitations">Limitations</a>.
    </p>

    <p>ECR heating: when ${eq("f_{\\mathrm{mw}} \\approx f_{ce} = |e|B_z/(2\\pi m_e)")},
    the drive can transfer energy efficiently. Check
      <code>diagnostics.omega_ce_hz</code> and <code>dt_gyro_ratio</code>.</p>

    <h2>Electric drive — see also <a href="#drive-fields">Drive modes</a></h2>

    <h2>Microwave / plane-wave drive — analytic, not on the grid</h2>

    <p>The plane-wave microwave is added at the gather step as a separate
    contribution to ${eq("\\mathbf{E}")}, computed at the particle's actual
    position (no grid interpolation):</p>

    ${eqBlock("\\mathbf{E}_{\\mathrm{mw}}(\\mathbf{x}, t) = E_0\\,\\bigl[ \\hat{\\mathbf{e}}_\\parallel \\cos\\Phi + \\eta\\,\\hat{\\mathbf{e}}_\\perp \\sin\\Phi \\bigr]")}

    ${eqBlock("\\Phi(\\mathbf{x}, t) = 2\\pi f_{\\mathrm{mw}}\\,t - k\\,(\\cos\\theta\\, x + \\sin\\theta\\, y) + \\phi_0")}

    <p>where</p>

    <ul>
      <li>${eq("\\hat{\\mathbf{e}}_\\parallel = (\\cos\\theta, \\sin\\theta, 0)")}, ${eq("\\hat{\\mathbf{e}}_\\perp = (-\\sin\\theta, \\cos\\theta, 0)")}</li>
      <li>${eq("\\theta = ")}<code>field_angle</code> — propagation/polarization axis</li>
      <li>${eq("k = ")}<code>field_wave_number</code> — set to 0 for spatially uniform drive</li>
      <li>${eq("\\eta = ")} polarization factor: <code>polarization=0</code> → linear (${eq("\\eta = 0")}), <code>1</code> → circular (${eq("\\eta = 1")}), <code>2</code> → elliptical (${eq("\\eta = ")}<code>field_ellipticity</code>)</li>
    </ul>

    ${details("Why analytic and not on the field grid?",
      `<p>demoexcimer is electrostatic — Maxwell's curl equations are not solved.
      A self-consistent microwave would need an FDTD or PWA solver and full
      vector fields on the grid. Treating the drive as a prescribed source
      (a "wiggler") is the textbook simplification for the regime where the
      microwave wavelength (~12 cm at 2.45 GHz) is enormous compared to the
      simulation domain (~1 μm by default), so the field is essentially
      uniform across the box and ${eq("k \\approx 0")}.</p>`)}

    <h2>Absorbed power diagnostic</h2>

    <p>Per particle, per step, the power absorbed from the microwave is</p>

    ${eqBlock("P_p = q_s\\,w_p\\,\\mathbf{E}_{\\mathrm{mw}}(\\mathbf{x}_p, t) \\cdot \\mathbf{v}_p")}

    <p>which is summed over all charged particles and then divided by the
    simulation volume to give
    <code>diagnostics.absorbed_power_density_w_m3</code>. The microwave's
    self field is excluded by construction — only the part of E that is
    being driven externally does net work over a cycle.</p>
  `,
};
