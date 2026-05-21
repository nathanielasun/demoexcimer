import type { Section } from "./index";
import { eq, srcRef } from "../render";

export const stateNetwork: Section = {
  id: "state-network",
  title: "State network (KrF chemistry)",
  group: "Physics & Implementation",
  lead: "Grid-resolved number densities for Kr*, KrF*, and gain proxy — coupled to PIC electrons and MCC.",
  render: () => `
    <p>
      Bound and excited states live on the same structured grid as Poisson, not as
      Lagrangian particles. Implementation:
      ${srcRef("include/demoexcimer/chemistry/state_network.h")},
      ${srcRef("src/chemistry/state_network.cpp")}.
    </p>
    <p>Enable with <code>plasma_params.state_network_enabled</code>. After MCC and push,
    ${srcRef("src/simulation.cpp")} builds per-cell ${eq("n_e")} and calls
      <code>state_network_.advance(dt)</code>.</p>
    <p>Lumped states include Kr metastable/resonant, Kr₂* precursor, KrF B/X manifolds.
    Excitation MCC feeds <code>Kr1_metastable</code> via <code>add_source</code>.
    Diagnostics: <code>gain_proxy_mean_m3</code> ≈ mean(${eq("n_B - n_X")}).</p>
  `,
};
