import { overview }     from "./overview";
import { roadmap }      from "./roadmap";
import { architecture } from "./architecture";
import { particles }    from "./particles";
import { stepLoop }     from "./step-loop";
import { fields }       from "./fields";
import { driveFields }  from "./drive-fields";
import { stateNetwork } from "./state-network";
import { solvers }      from "./solvers";
import { mcc }          from "./mcc";
import { backends }     from "./backends";
import { diagnostics }  from "./diagnostics";
import { ui }           from "./ui";
import { building }     from "./building";
import { limitations }  from "./limitations";
import { maintaining }  from "./maintaining";

export interface Section {
  id: string;
  title: string;
  lead?: string;
  group?: string;
  render: () => string;
}

export const sections: Section[] = [
  overview,
  roadmap,
  architecture,
  particles,
  stateNetwork,
  stepLoop,
  fields,
  driveFields,
  solvers,
  mcc,
  backends,
  diagnostics,
  ui,
  building,
  limitations,
  maintaining,
];
