import type { Section } from "./index";
import { callout, table } from "../render";

export const roadmap: Section = {
  id: "roadmap",
  title: "KrF roadmap",
  group: "Getting Started",
  lead: "Phased plan for hybrid PIC + state-network KrF kinetics in demoexcimer.",
  render: () => `
    <p>
      This fork extends demoexcimer toward discharge-pumped KrF excimer physics:
      weighted PIC for electrons and ions, grid-resolved densities for neutrals,
      Kr excited states, and KrF* manifolds. Full engineering detail lives in
      <code>docs/plans/KRF_IMPLEMENTATION_PLAN.md</code> in the repository.
    </p>

    ${callout("Status",
      `<p>Planning fork — physics and build names still match demoexcimer until Phase 0
      (namespace rename) is implemented.</p>`)}

    <h2>Phases</h2>

    ${table(
      ["Phase", "Focus", "Outcome"],
      [
        ["0", "Rename & scaffold", "demoexcimer builds; same smokes as demoexcimer"],
        ["1", "Local MCC + neutral grid", "n_Kr0(x) drives collision rates"],
        ["2", "State network core", "Grid ODEs, HDF5 state fields"],
        ["3", "Kr electronic ladder", "e-impact excitation → Kr* densities"],
        ["4", "Excimer path + 248 nm", "KrF B/X, reduced gain diagnostic"],
        ["5", "Halogen chemistry", "Kr + F effective network"],
        ["6", "Specimen + transport", "Wall fluxes, advanced radiation"],
      ],
    )}

    <h2>Architecture principle</h2>

    <p>
      Charged species stay on particles; bound and excited states stay on the
      Poisson grid as number densities. See the forthcoming
      <a href="#state-network">State network</a> section (added in Phase 2 docs).
    </p>

    <p>
      Documentation updates are tracked in
      <code>docs/plans/DOCS_UPDATE_PLAN.md</code>.
    </p>
  `,
};
