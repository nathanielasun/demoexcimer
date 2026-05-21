# KrF Excimer Laser Simulation — Implementation Plan (demoexcimer)

**Version:** 0.1 (planning)  
**Fork base:** demopic @ 2D electrostatic PIC + Kr MCC + Metal/CPU backends  
**Target:** Hybrid **PIC–fluid/state-network** model suitable for discharge-pumped KrF kinetics, 248 nm extraction metrics, and future specimen + multi-state Kr chemistry.

---

## 1. Executive summary

### 1.1 Physics goal

Simulate the coupled system that governs **KrF B→X gain** and discharge kinetics:

- **Electrons:** kinetic (PIC), self-consistent \(\mathbf{E}_\mathrm{self}\), optional analytic microwave/discharge drive.
- **Ions (Kr⁺…):** weighted PIC with conservative impact ionization (retain demopic `ionize_krypton` pattern).
- **Neutrals & bound states (Kr, Kr\*, Kr₂\*, KrF\*, F-species):** **Eulerian number densities** \(n_j(\mathbf{x},t)\) on the same structured grid as Poisson — **not** Lagrangian markers per excited atom.
- **Specimen (electrode/window/ablation):** boundary-coupled source terms + low-dimensional state ODEs near interfaces.
- **Radiation (248 nm):** reduced model (local source/sink on \(n_B, n_X\)) in early phases; optional 1D ray/Beer–Lambert later.

### 1.2 Architectural decision (from design review)

| Layer | Representation | Rationale |
|-------|----------------|-----------|
| e⁻, Kr⁺ | Weighted PIC | EEDF tails, space charge, J·E heating |
| Kr⁰, Kr\*, KrF\*, F-states | Grid densities | \(10^{18}\)–\(10^{25}\,\mathrm{m}^{-3}\) per state; stiff ODE networks |
| Chemistry coupling | e⁻ MCC / cell rates → state sources | Preserve event locality |
| Inventory | Separate charge vs atom bookkeeping | Kr nuclei, F atoms, specimen atoms |

**Do not** pursue production KrF chemistry as “direct particle counts” or “spawn all species from \(\rho\) grid” as the primary model.

---

## 2. Scope and non-goals

### 2.1 In scope (by phase)

- Pure-Kr and Kr+F** effective** networks (lumped states).
- 2D slab geometry (existing), periodic or reflective boundaries.
- Discharge-style **electrostatic** fields + external drive.
- Diagnostics: \(n_e\), \(T_e\) proxy, state populations, gain \(\propto n_B - n_X\), ionization/heating rates.
- CPU reference + Metal acceleration for PIC and grid operators.
- HDF5/HTML export of state grids and histories.

### 2.2 Out of scope (initial releases)

- Full 3D cavity, full EM FDTD on grid.
- Detailed vibrational–rotational manifolds (lump unless research requires).
- Production LBM/ablation hydrodynamics (interface module stub only).
- Certified cross-section accuracy (document provenance; use tables + refs).

---

## 3. Phase roadmap

```
Phase 0 ─ Rename & scaffold (demoexcimer identity, cmake, namespaces)
Phase 1 ─ Local MCC + neutral grid (n_Kr0(x), chemistry locality)
Phase 2 ─ State grid core (StateNetwork, ODE step, deposit hooks)
Phase 3 ─ Kr electronic ladder (Kr* states, e-impact excitation → grid)
Phase 4 ─ Excimer path (Kr2*, KrF*, B/X, quench, 248 nm reduced)
Phase 5 ─ Halogen partner (F, F2 effective) + full KrF network
Phase 6 ─ Specimen boundary module + advanced radiation/transport
```

Each phase ends with **smoke tests**, **docs module**, and **HDF5 schema version bump**.

---

## 4. Phase 0 — Fork identity and scaffolding

**Goal:** Build as `demoexcimer`, namespace `demoexcimer`, without changing physics yet.

### 4.1 Tasks

| Task | Files / notes |
|------|----------------|
| CMake `project(demoexcimer)` | `CMakeLists.txt`, targets `demoexcimer`, `excimer_core` (rename `pic_core`) |
| Include path `include/demoexcimer/` | Move from `include/demopic/`; sed namespace |
| Binary & smoke flags | `src/main.cpp` |
| Compile defs `DEMOEXCIMER_*` | Replace `DEMOPIC_*` where public |
| Metal embedded header path | `cmake/metal_sources.h.in` → `demoexcimer/backend/...` |
| README, plan docs | Already under `docs/plans/` |
| CI script aliases | `tools/check_no_new_delete.sh` paths |

### 4.2 Acceptance

- `cmake --build build && ./build/demoexcimer --conservation-smoke=500` passes (same physics as demopic).
- No remaining `demoexcimer` string in installable targets (docs may reference upstream).

### 4.3 Estimated effort

3–5 days (mechanical + fix includes).

---

## 5. Phase 1 — Local collision targets and neutral background grid

**Goal:** Remove volume-averaged MCC closure; ground-state Kr density is a field.

### 5.1 New types

```cpp
// include/demoexcimer/chemistry/neutral_field.h
struct NeutralDensityGrid {
    std::vector<double> n_kr0_m3;  // same topology as PoissonGrid
    void configure(int cols, int rows, double width_m, double height_m);
    void fill_uniform(double n0);
    void deposit_from_macros(const std::vector<Particle>&);  // optional consistency
    double sample_at(const Vec2& pos_m) const;  // bilinear
};
```

### 5.2 Simulation changes

- **`perform_mcc`:** Replace `krypton_weights[0] * inv_volume` with `neutral_field.sample_at(p.pos_m)` for elastic/excitation/ionization rates against Kr⁰.
- **Ionization target selection:** Prefer targets in same cell or 3×3 stencil (weighted roulette), fallback global.
- **Initialization:** Set `n_kr0` from `pressure_pa`, `gas_temperature_k` (ideal gas); demote or sync `NeutralKr` macros to sampling-only role (see 5.3).

### 5.3 Neutral macro-particle strategy (decision point)

| Option | Description | Recommendation |
|--------|-------------|----------------|
| A | Keep macros + grid; grid is source of truth | **Phase 1b:** macros for MCC target sampling only |
| B | Remove neutral macros entirely | Phase 2 once grid MCC stable |

### 5.4 Tests

- Uniform box: constant `n_kr0` → ionization rate matches old volume average.
- Gaussian neutral blob: ionization peaks in dense region (diagnostic map).
- Conservation smokes unchanged for charge.

### 5.5 Files touched

- `src/simulation.cpp` (`perform_mcc`, `reset`)
- `src/fields/neutral_field.cpp` (new)
- `include/demoexcimer/core/params.h` — `use_neutral_grid`, `neutral_from_macros`
- Metal: optional kernel `sample_neutral_field` or host-side sample first

**Effort:** 1–2 weeks.

---

## 6. Phase 2 — State network infrastructure

**Goal:** Generic grid-resolved chemistry engine decoupled from KrF details.

### 6.1 Core abstractions

```cpp
// include/demoexcimer/chemistry/state_index.h
enum class StateId : uint16_t { /* generated from tables */ };

struct StateDef {
    const char* name;
    double mass_kg;           // 0 for electronic excitations on parent atom
    int parent_atom;          // Kr, F, specimen
    double energy_ev;         // optional, for quenching thresholds
    bool is_radiating;
};

struct ReactionDef {
    StateId reactant;
    StateId product;
    enum class Kind { ElectronImpact, Radiative, Collisional, Pooling, Surface };
    // rate coefficient hook or cross-section id
};

class StateNetwork {
public:
    void configure(const StateNetworkSpec& spec);
    void resize_to_match(const PoissonGrid& grid);
    void clear_sources();
    void add_source(StateId j, std::size_t cell, double dn_dt);
    void advance(double dt, const ElectronRateContext& ctx);
    double density(StateId j, std::size_t cell) const;
    std::span<const double> field(StateId j) const;
};
```

- **`ElectronRateContext`:** per-cell \(n_e\), mean energy, optional EEDF bins (Phase 3+).
- **Time integration:** explicit Euler initially → Rosenbrock or CVODE stub for stiff networks (Phase 4).

### 6.2 Integration in step loop

Proposed order in `Simulation::step()`:

1. `backend_->gather_and_push(...)`  (unchanged)
2. `neutral_field.update_from_macros()` (if applicable)
3. **`state_network.zero_fluxes()`**
4. **`perform_mcc`** — may call `state_network.add_source` for excitation (Phase 3)
5. **`state_network.advance(dt, electron_context)`**
6. `compute_fields()` — Poisson uses PIC \(\rho\) only initially; optional **polarization** from bound charges later
7. `compute_diagnostics()`

### 6.3 Electron density on grid

Build `n_e_grid` each step from CIC deposit of electron macros (separate from charge deposit for Poisson if weight differs):

```cpp
void deposit_electron_density_cic(const std::vector<Particle>&, NeutralDensityGrid& n_e);
```

Use for state-network electron-impact rates.

### 6.4 HDF5

- New group `/state_network/<state_name>/` per field, time datasets.
- Schema version attribute `demoexcimer_schema=2`.

### 6.5 Tests

- Single-cell box: constant source → linear growth of `n_j`.
- Zero-source relaxation: radiative decay exp(-t/τ).
- Stiff two-state chain vs analytical solution.

**Effort:** 2–3 weeks.

---

## 7. Phase 3 — Krypton electronic ladder (pre-fluorine)

**Goal:** Electron-impact excitation populates Kr\* states on the grid; ions stay PIC.

### 7.1 Lumped state table (minimum viable)

| StateId | Symbol | Notes |
|---------|--------|-------|
| Kr0 | Ground | From `NeutralDensityGrid` |
| Kr1 | Metastable lump (4p⁵5s) | Long τ |
| Kr2 | Resonant lump | Fast decay → Kr1 or photon |
| Kr_plus | Kr⁺ density (sync check) | Compare to PIC ion deposit |
| e | — | PIC only |

**Reactions (electron-impact):**

- e + Kr0 → e + Kr1 (σ_exc1)
- e + Kr0 → e + Kr2 (σ_exc2)
- e + Kr0 → e + Kr⁺ + e (existing ionization → PIC + `n_Kr_plus` increment for diagnostics)

**Radiative / collisional (grid-only):**

- Kr2 → Kr1 + hν (effective)
- Kr1 + Kr0 → Kr2 (pooling precursor) — optional stub

### 7.2 MCC changes

- Split current **excitation** branch in `perform_mcc`:
  - Draw channel (elastic / exc1 / exc2 / ionization) using **local** `n_kr0`, `n_kr1`, …
  - On excitation: `state_network.add_source(Kr1 or Kr2, cell, w_event / V_cell / dt)` — **do not** spawn Kr\* particles.
- Keep ionization as **weight transfer** + PIC markers.

### 7.3 Cross sections

- Extend `src/mcc/cross_section.cpp` tables: `kr_excitation_metastable_table()`, etc.
- Document data source in `data/cross_sections/README.md` (Biagetti, Puech, Hayashi — to be filled).

### 7.4 Diagnostics

- `mean_Kr1_density`, `Kr1_fraction`, `excitation_rate_by_state`.
- UI heatmaps for `n_Kr1` (new plot mode).

**Effort:** 2–4 weeks.

---

## 8. Phase 4 — Excimer path and 248 nm (reduced)

**Goal:** Kr₂\* and KrF\* states, B/X manifold, gain proxy.

### 8.1 Additional states

| StateId | Role |
|---------|------|
| Kr2exc | Kr₂\* precursor |
| KrF_ground | Ground complex |
| KrF_B | Upper laser level |
| KrF_X | Lower level |

### 8.2 Reaction blocks

1. **Pooling:** Kr1 + Kr1 → Kr2exc (rate `k_pool[Kr1]`)
2. **Formation:** Kr2exc + F → KrF_B (when Phase 5 F present; stub with effective `n_F`)
3. **Stimulation/absorption (reduced):**  
   \( \partial n_B / \partial t \big|_\gamma = -G_\mathrm{eff}\, n_B + \ldots \)  
   \(G_\mathrm{eff} \propto (n_B - n_X)\) — configurable, not full RT.
4. **Quenching:** KrF_B → KrF_X + heat (collisional `k_q[n_kr0]`)

### 8.3 Parameters (`PlasmaParams` extension)

```cpp
double krf_quench_rate_m3_s = 0.0;
double stimulated_emission_coeff = 0.0;  // effective 1/s or m³/s
double kr_pooling_rate_m6_s = 0.0;
```

### 8.4 Validation targets (not CI gates initially)

- Order-of-magnitude inversion density vs literature scaling with E/N, pressure.
- Pulse energy vs pump power trend (qualitative).

**Effort:** 3–5 weeks.

---

## 9. Phase 5 — Halogen partner chemistry (Kr + F effective)

**Goal:** Minimal KrF discharge chemistry without full vibrational manifolds.

### 9.1 Additional states

F, F\*, F₂ (effective), HF (optional sink), electron attachment channel to F⁻ (if negative ions allowed — **defer** to Phase 5b).

### 9.2 Coupling

- Gas composition: `f_kr`, `f_f2` partial pressures in `PlasmaParams`.
- `n_F` grid from ideal gas mix.
- Electron-impact dissociation/attachment rates from tabulated σ(E).

### 9.3 Charge complexity

- F⁻ on grid as density vs PIC negative ions — **start with densities only** (quasi-neutral plasma assumption in bulk).

**Effort:** 3–4 weeks.

---

## 10. Phase 6 — Specimen module and advanced transport

### 10.1 Specimen boundary model

```cpp
struct SpecimenBoundary {
    enum class Material { MgF2_window, Electrode_Al, Custom };
    std::vector<StateId> surface_states;
    void apply_surface_rates(StateNetwork&, const PoissonGrid&, double dt);
};
```

- Flux of ablated/neutral species from surface (preset or linked to simple desorption model).
- **Specimen excited states:** 0D or 1D layer of cells adjacent to boundary (`n_specimen_j`).

### 10.2 Radiation transport upgrade

- 1D slice along optic axis: I(z) Beer–Lambert with gain \( \propto n_B - n_X \).
- Optional Doppler-broadened line shape parameter.

### 10.3 Ablation plume (optional)

- Coupled region: PIC electrons + fluid states, high neutral density.

**Effort:** 4+ weeks (research-dependent).

---

## 11. Module map (target tree)

```
demoexcimer/
├── include/demoexcimer/
│   ├── core/           params, species (extend), particle
│   ├── chemistry/
│   │   ├── state_index.h
│   │   ├── state_network.h
│   │   ├── neutral_field.h
│   │   ├── krf_spec.h          # KrF network tables
│   │   └── specimen_boundary.h
│   ├── fields/         poisson_grid, electron_density
│   ├── mcc/            cross_section (+ F, Kr* tables)
│   ├── diag/           + state diagnostics
│   └── simulation.h
├── src/
│   ├── chemistry/
│   │   ├── state_network.cpp
│   │   ├── krf_reactions.cpp
│   │   └── neutral_field.cpp
│   ├── simulation.cpp  # orchestration
│   └── ...
├── data/
│   ├── cross_sections/   # CSV/JSON tables
│   └── krf_states.yaml   # machine-readable state/reaction list
└── docs/plans/           # this file
```

---

## 12. GPU / Metal strategy

| Component | Phase | Approach |
|-----------|-------|----------|
| PIC deposit/push/Poisson | 0 | Keep existing Metal kernels |
| MCC | 1–3 | Host local sampling first; Metal later with cell-indexed neutral field texture/buffer |
| State network advance | 2+ | **CPU reference**; parallel cell-wise kernel in Phase 4 if profiling demands |
| Electron density deposit | 2 | New `deposit_ne_density.metal` mirroring CIC |

**Rule:** CPU remains reference for new chemistry until parity tests pass.

---

## 13. Parameters and configuration

### 13.1 New `PlasmaParams` groups

```cpp
struct GasMixParams {
    double pressure_pa;
    double temperature_k;
    double kr_mole_fraction;
    double f2_mole_fraction;  // Phase 5
};

struct StateNetworkParams {
    bool enabled;
    std::string network_spec_path;  // default data/krf_states.yaml
    int ode_substeps_per_pic_step;
};

struct RadiationParams {
    bool enabled;
    double lambda_nm;  // 248.0
    double stimulated_emission_coeff;
};
```

### 13.2 Presets

- `presets/krf_discharge_2torr.yaml` — literature-scaled placeholder rates.
- `presets/kr_only_validation.yaml` — Phase 3 testing.

---

## 14. Testing strategy

| Test | Command / type | Phase |
|------|----------------|-------|
| Charge conservation | `--conservation-smoke` | 0+ |
| Bounded growth | `--bounded-growth-smoke` | 0+ |
| Neutral grid locality | `--neutral-locality-smoke` (new) | 1 |
| State ODE linear | unit test `state_network_test` | 2 |
| Excitation budget | energy accounting over 1k steps | 3 |
| KrF gain sign | `n_B > n_X` under pumped preset | 4 |
| Metal parity | existing main.cpp compare | per kernel change |

Add `ctest` entries in CMake for unit tests (new `tests/` directory).

---

## 15. UI and observability

### 15.1 New plot modes (`view.cpp`)

- State density heatmaps (Kr1, KrF_B, KrF_X).
- Gain map \((n_B - n_X)\).
- Lineout along x through center.

### 15.2 Species panel

- Split **PIC species** vs **grid states** tables.
- Charge vs atom inventory for Kr.

---

## 16. Risks and mitigations

| Risk | Mitigation |
|------|------------|
| Stiff chemistry explodes with PIC Δt | Subcycle `ode_substeps`; implicit stepper in Phase 4 |
| Double-counting Kr⁺ (PIC + grid) | Kr⁺ grid diagnostic-only until merge policy defined |
| Metal MCC + state sources diverge | CPU-only chemistry until parity |
| Parameter uncertainty | YAML tables + sensitivity sweeps; document in limitations |
| Scope creep (full RT, 3D) | Phase gates; ship Phase 3 Kr* before KrF_B |

---

## 17. Milestones and deliverables

| Milestone | Deliverable | User-visible outcome |
|-----------|-------------|----------------------|
| M0 | demoexcimer builds | Fork runs |
| M1 | Local MCC | Spatial ionization follows neutral blob |
| M2 | State network | Grid fields in HDF5 |
| M3 | Kr\* ladder | Excitation vs ionization competition |
| M4 | KrF B/X | Gain metric in UI |
| M5 | F chemistry | KrF mixture |
| M6 | Specimen | Wall flux + surface states |

---

## 18. Implementation order (first sprint backlog)

1. Phase 0 rename (cmake, namespace, binary).
2. `NeutralDensityGrid` + local `perform_mcc` sampling.
3. `deposit_electron_density_cic` + per-cell `ElectronRateContext`.
4. `StateNetwork` skeleton with 2 dummy states + HDF5 write.
5. Excitation MCC → `add_source(Kr1)`.
6. Docs: `state-network.ts`, `krf-chemistry.ts` (see DOCS_UPDATE_PLAN.md).
7. Smoke: `--neutral-locality-smoke`.

---

## 19. References (to cite in docs)

- Lawrenson et al., KrF laser kinetics reviews.
- Swart et al. / Rokhlenko — electron impact on rare gases.
- Johnston — excimer laser physics (Ch. on KrF).
- Biagi / Hayashi / Phelps databases for σ(E).

(Exact bibliography to be completed in `docs/src/content/krf-chemistry.ts`.)

---

## 20. Open decisions log

| ID | Question | Default | Decide by |
|----|----------|---------|-----------|
| D1 | Remove neutral macros? | Phase 2, option B | End Phase 1 |
| D2 | Kr⁺ on grid vs PIC-only | PIC-only, grid diagnostic | Phase 3 |
| D3 | Implicit ODE vs subcycling | Subcycling first | Phase 4 profiling |
| D4 | Namespace rename `excimer_core` vs `pic_core` | `excimer_core` | Phase 0 |

---

*Maintainer: update this plan when phases complete or scope changes. Sync with `DOCS_UPDATE_PLAN.md`.*
