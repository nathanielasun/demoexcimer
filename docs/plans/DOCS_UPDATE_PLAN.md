# Documentation Update Plan — demoexcimer / KrF (parallel to implementation)

**Version:** 0.1  
**Docs stack:** Vite + TypeScript + KaTeX (`docs/src/content/*.ts`)  
**Rule:** Same commit as code when touching mapped paths (see `CLAUDE.md` maintenance table — update paths after Phase 0 rename).

---

## 1. Documentation goals

1. **Rebrand** the site from demopic → demoexcimer while crediting the demopic lineage.
2. **Document the hybrid architecture** (PIC charges + grid state network) as the central story — not “PIC only.”
3. **Maintain the source↔docs mapping table** as new modules appear.
4. **Publish physics assumptions** for KrF (lumped states, reduced radiation, no full RT) in Limitations before users trust gain plots.
5. Keep **`npm run typecheck && npm run build`** green after every docs PR.

---

## 2. Information architecture (target nav)

### 2.1 New sections (add to `docs/src/content/index.ts`)

| Section id | Title | Group | File |
|------------|-------|-------|------|
| `roadmap` | Roadmap & phases | Getting Started | `roadmap.ts` |
| `krf-chemistry` | KrF chemistry & states | Physics | `krf-chemistry.ts` |
| `state-network` | State network (grid ODEs) | Physics | `state-network.ts` |
| `radiation` | 248 nm & gain (reduced) | Physics | `radiation.ts` |
| `specimen` | Specimen & boundaries | Physics | `specimen.ts` |
| `data-tables` | Cross sections & YAML data | Reference | `data-tables.ts` |

### 2.2 Revised section order

```
Getting Started:  overview, roadmap, architecture
Physics:          particles, state-network, fields, solvers, mcc, krf-chemistry, radiation, specimen
Implementation:   step-loop, backends, diagnostics
Application:      ui, building, limitations, maintaining
Reference:        data-tables
```

### 2.3 `overview.ts` changes (Phase 0)

- Title/lead: **demoexcimer** — hybrid PIC + state-network for KrF kinetics.
- Replace “Kr⁰ → Kr⁵⁺ only” with layered scope diagram (ASCII or mermaid).
- Link to `roadmap` and upstream demopic note.

---

## 3. Phase-aligned docs deliverables

| Impl phase | Docs deliverable | Primary files |
|------------|------------------|---------------|
| **0** Rename | Rebrand overview, building, maintaining; fix all `srcRef` paths | `overview.ts`, `building.ts`, `maintaining.ts`, `architecture.ts` |
| **0** | New `roadmap.ts` — mirror `KRF_IMPLEMENTATION_PLAN.md` phases M0–M6 | `roadmap.ts`, `index.ts` |
| **1** Local MCC | Update `mcc.ts`: local `n_Kr0(x)`, neutral field, neutrality | `mcc.ts`, `limitations.ts` |
| **1** | `fields.ts`: optional neutral density overlay (if visualized) | `fields.ts` |
| **2** State network | **New** `state-network.ts`: ODEs, `StateNetwork`, step-loop hook | `state-network.ts`, `step-loop.ts` |
| **2** | `diagnostics.ts`: HDF5 `/state_network/` schema | `diagnostics.ts` |
| **3** Kr\* ladder | **New** `krf-chemistry.ts` § Kr electronic states | `krf-chemistry.ts`, `mcc.ts` |
| **3** | `particles.ts`: PIC vs grid species split | `particles.ts` |
| **4** Excimer | `krf-chemistry.ts` § Kr₂*, KrF*, B/X | `krf-chemistry.ts` |
| **4** | **New** `radiation.ts`: reduced gain, not full RT | `radiation.ts` |
| **4** | `ui.ts`: new plot modes | `ui.ts` |
| **5** F chemistry | `krf-chemistry.ts` § halogen; `data-tables.ts` | both |
| **6** Specimen | **New** `specimen.ts` | `specimen.ts` |
| **6** | `limitations.ts`: ablation/out-of-scope | `limitations.ts` |

---

## 4. New content module outlines

### 4.1 `roadmap.ts`

- Phase table (0–6) with links to impl plan markdown.
- Milestone checklist M0–M6.
- “What demoexcimer is / is not” callout.

### 4.2 `state-network.ts`

**Must include:**

- Continuity equation for \(n_j(\mathbf{x},t)\).
- Coupling diagram: PIC e⁻ → cell rates → `advance()`.
- Explicit vs subcycled vs implicit (planned).
- Why excited states are not particles.
- Code refs: `StateNetwork`, `ElectronRateContext`, `simulation.cpp` step order.

**Equations:**

\[
\frac{\partial n_j}{\partial t} = S_j^{\mathrm{MCC}} + S_j^{\mathrm{e-impact}} + S_j^{\mathrm{chem}} - L_j
\]

### 4.3 `krf-chemistry.ts`

**Must include:**

- Lumped state table (Kr0, Kr1, Kr2, Kr2exc, KrF_B, KrF_X, F…).
- Reaction network diagram (mermaid).
- Electron-impact vs pooling vs quenching.
- Mapping `StateId` ↔ HDF5 dataset names.
- Literature pointers (same as impl plan §19).

### 4.4 `radiation.ts`

**Must include:**

- B→X transition, 248 nm.
- Reduced model: effective stimulated emission / absorption terms.
- Gain \(G \propto n_B - n_X\); what is **not** simulated (cavity modes, ASE full RT).
- Future: 1D Beer–Lambert slice.

### 4.5 `specimen.ts`

**Must include:**

- Boundary vs volume states.
- MgF₂ window / electrode placeholders.
- Flux boundary conditions to gas grid.
- Out-of-scope: full ablation HD.

### 4.6 `data-tables.ts`

- `data/krf_states.yaml` schema.
- Cross-section CSV format in `data/cross_sections/`.
- How to add a reaction without renumbering `StateId` wire format (if exposed to GPU later).

---

## 5. Updates to existing modules

### 5.1 `architecture.ts`

- Add third column to data-flow diagram: **StateNetwork grid**.
- Submodule list: `src/chemistry/`.
- Dependency: PoissonGrid ← PIC ρ; StateNetwork ← n_e grid + MCC sources.

### 5.2 `step-loop.ts`

Replace linear PIC-only list with:

1. Push / deposit (PIC)
2. Build `n_e` grid
3. MCC (local) + chemistry sources
4. `state_network.advance`
5. Poisson
6. Diagnostics

Include pseudocode block matching impl plan §6.2.

### 5.3 `mcc.ts`

- Section **Local neutral density** (Phase 1).
- Section **Excitation → grid** vs **Ionization → PIC** (Phase 3).
- Deprecate wording “volume-averaged neutral density” with strikethrough + replacement.

### 5.4 `particles.ts`

- Table: PIC-tracked vs grid-tracked species.
- `weight` semantics unchanged for e⁻/ions.
- Clarify neutral macros (interim vs removed).

### 5.5 `diagnostics.ts`

- New scalars: `gain_proxy`, state integrals, `n_Kr1_mean`.
- HDF5 layout version 2.
- History sample struct fields.

### 5.6 `limitations.ts`

**Add prominent KrF limitations:**

- Lumped states; not NIST full level structure.
- Reduced radiation; no cavity RT.
- Quasi-neutral / no F⁻ PIC initially.
- Parameter tables not validated for production laser design.
- demopic-era simplifications that remain (Bz uniform, analytic mw, etc.).

### 5.7 `backends.ts`

- Note: state network CPU-first.
- Future Metal `advance_states` kernel — stub mention.

### 5.8 `ui.ts`

- New panels: gas mix, state network enable, plot mode heatmaps.
- Species panel PIC vs grid split.

### 5.9 `building.ts`

- Target `demoexcimer`, `excimer_core`.
- Tests directory / `ctest`.
- `data/` install path.

### 5.10 `maintaining.ts`

- Extend source→docs table:

| Source | Docs module |
|--------|-------------|
| `src/chemistry/`, `include/demoexcimer/chemistry/` | `state-network.ts`, `krf-chemistry.ts` |
| `data/` | `data-tables.ts` |
| `docs/plans/` | `roadmap.ts` (summary only) |

---

## 6. `CLAUDE.md` / agent doc updates (Phase 0)

- Rename project to demoexcimer.
- Add chemistry paths to maintenance table.
- Smoke test commands: `./build/demoexcimer --...`
- Link to `docs/plans/KRF_IMPLEMENTATION_PLAN.md`.

---

## 7. Site metadata & packaging

| Item | Action |
|------|--------|
| `docs/package.json` | `name`: `demoexcimer-docs` |
| `docs/index.html` title | demoexcimer |
| `docs/src/content/overview.ts` | Lead paragraph rebrand |
| Root `README.md` | Link to hosted docs (when deployed) |

---

## 8. Diagrams to produce (embedded in TS modules)

1. **Hybrid coupling** (mermaid): PIC ↔ Grid ↔ Poisson.
2. **KrF reaction network** (mermaid): Phase 4 full network; Phase 3 subgraph.
3. **Step loop sequence** (mermaid sequence diagram).
4. **Species representation table** (HTML table via `table()` helper).

Store raw mermaid in TS template strings (existing pattern in architecture).

---

## 9. Verification checklist (every docs PR)

```bash
cd docs
npm install          # if deps changed
npm run typecheck
npm run build
```

- [ ] New section registered in `index.ts`
- [ ] Internal anchor links work (`#state-network`, etc.)
- [ ] `srcRef()` paths match post-rename tree
- [ ] KaTeX equations render in `npm run dev` spot-check
- [ ] Limitations updated if physics assumption added

---

## 10. Docs sprint backlog (mirror impl sprint)

1. **Phase 0:** `overview.ts`, `roadmap.ts`, `building.ts`, `CLAUDE.md` table, `index.ts` register roadmap.
2. **Phase 1:** `mcc.ts` local neutral; `limitations.ts` note.
3. **Phase 2:** `state-network.ts` + `step-loop.ts` + `architecture.ts`.
4. **Phase 3:** `krf-chemistry.ts` (Kr\* section) + `particles.ts` split.
5. **Phase 4:** `radiation.ts` + `krf-chemistry.ts` (excimer) + `ui.ts`.
6. **Phase 5–6:** `data-tables.ts`, `specimen.ts`, final limitations pass.

---

## 11. Relationship to markdown plans

| Markdown (repo) | Web docs (TS) |
|-----------------|---------------|
| `docs/plans/KRF_IMPLEMENTATION_PLAN.md` | Summarized in `roadmap.ts` (user-facing, less detail) |
| `docs/plans/DOCS_UPDATE_PLAN.md` | Maintainer reference; link from `maintaining.ts` |

Keep markdown plans as **source of truth for engineering**; TS site as **teaching + API map**. When they diverge, update both in one PR.

---

## 12. Open docs questions

| ID | Question | Default |
|----|----------|---------|
| DOC1 | Host docs separately from demopic? | Same repo, `docs/` in demoexcimer |
| DOC2 | Auto-generate state table from YAML? | Phase 5 — script → `data-tables.ts` snippet |
| DOC3 | Bilingual / units | SI only; cm⁻³ in diagnostics labels matching UI |

---

*Sync with `KRF_IMPLEMENTATION_PLAN.md` when phases complete.*
