# demoexcimer — Agent Instructions

`AGENTS.md` is a symlink to this file (cross-vendor convention).

**demoexcimer** is a fork of demopic aimed at **KrF excimer-laser** kinetics
(hybrid PIC + grid state network). Until Phase 0 rename lands, build targets and
namespaces may still read `demoexcimer` / `excimer_core`.

**Planning (read first for KrF work):**

- `docs/plans/KRF_IMPLEMENTATION_PLAN.md` — engineering phases 0–6
- `docs/plans/DOCS_UPDATE_PLAN.md` — parallel documentation deliverables

Upstream reference: `../demopic`.

demoexcimer is a 2D electrostatic particle-in-cell krypton plasma simulator (demopic baseline). The
canonical entry points to the codebase: `src/simulation.cpp` (orchestration),
`src/fields/poisson_grid.cpp` (CIC + SOR Poisson), `src/pusher/pusher.cpp`
(Higuera-Cary), and the CPU/Metal backends under `src/backend/`.

## Hard rules

1. **No bare `new` / `delete`** outside `src/ui/` (FLTK widgets) and
   `src/backend/metal/` (Obj-C++ method selectors). Enforced by
   `tools/check_no_new_delete.sh` and the CMake target `check-raii`. Use
   `std::vector`, `std::unique_ptr`, or stack allocation everywhere else.

2. **CMake source list is authoritative.** Adding or renaming a `.cpp`
   requires editing `CMakeLists.txt`. New `.metal` files must also be added
   to the `METAL_KERNEL_FILES` list — they are concatenated and embedded
   at build time.

3. **Species enum integer values are wire format.** The integer codes in
   `enum class Species` (`include/demopic/core/species.h`) appear in Metal
   GPU buffers (`GPUParticle::species`) and HDF5 column layouts. Do not
   renumber.

4. **C++17, double precision on the CPU.** Metal kernels are single
   precision. Cross-backend results will diverge over many steps —
   do not assume bit-equality between backends.

5. **CPU backend is the reference.** Diagnostics, smoke tests, and HDF5
   export targets are validated against the CPU path. When a Metal kernel's
   output disagrees, the CPU is right and the kernel needs fixing — not
   the other way around.

6. **Smoke tests are not optional.** After any change to MCC, the pusher,
   or species accounting, run the three smoke tests from `src/main.cpp`:
   ```bash
   ./build/demoexcimer --conservation-smoke=500
   ./build/demoexcimer --threshold-smoke
   ./build/demoexcimer --bounded-growth-smoke=250
   ```

## Documentation maintenance — required

The `/docs` directory contains a TypeScript single-page presenter
([Vite + KaTeX][1]) that documents the architecture, physics, and
implementation. **It must stay in sync with the source.**

When a change lands in any of the paths below, the corresponding section in
`docs/src/content/` must be updated in the same commit (or an explicit
follow-up before the change is shipped).

| Source path touched | Update this docs module |
| --- | --- |
| `src/fields/`, `include/demopic/fields/` | `docs/src/content/fields.ts` |
| `src/pusher/`, `src/backend/*/kernels/push.metal` | `docs/src/content/solvers.ts` |
| `src/backend/`, any `*.metal`, `metal_backend.mm` | `docs/src/content/backends.ts` |
| `src/mcc/`, `perform_mcc` / `ionize_krypton` in `src/simulation.cpp` | `docs/src/content/mcc.ts` |
| `src/diag/`, `include/demopic/diag/`, `src/io/` | `docs/src/content/diagnostics.ts` |
| `include/demopic/core/{constants,species,params}.h` | `docs/src/content/particles.ts` |
| `src/simulation.cpp` step loop (orchestration), boundary mode | `docs/src/content/step-loop.ts` |
| `CMakeLists.txt`, `include/demopic/bench/bench_cases.h` | `docs/src/content/building.ts` |
| `src/ui/`, `include/demopic/ui/` | `docs/src/content/ui.ts` |
| Any new cap, clamp, hardcoded assumption, or known-wrong simplification | `docs/src/content/limitations.ts` |

If your change adds a new top-level concept (a new physics module, a new
backend, a new IO format), add a new content module under `docs/src/content/`
and register it in `docs/src/content/index.ts`.

### Verification

The docs build is the gate. After updating, run:

```bash
cd docs
npm install                  # first time only
npm run typecheck            # TypeScript strict
npm run build                # tsc --noEmit + Vite production build
```

`npm run dev` opens a hot-reloading preview at `http://localhost:5180`.

### When in conflict

C++ source is the single source of truth. Numerical constants, equations,
parameter defaults, and behavior described in the docs must match the
current source — if they disagree, fix the docs, not the code.

## Style notes

- **Comments**: prefer comments that explain *why*, not *what*. Two existing
  comments use the word "legacy" — these are intentional back-compat
  aliases (`KR_IONIZATION_EV` for the first ionization channel,
  `last_ionization_events` as the channel-summed counter). Don't remove
  them; if you change the underlying field, audit the legacy alias too.
- **Public Simulation members**: the UI reads `particles`, `history`,
  `params`, `plasma_params`, `diagnostics`, `grid`, `time` directly. Keep
  this convention: UI mutates parameters, `Simulation::step` mutates
  physics state. Don't introduce accessor noise for the renderer.
- **Random number streams**: the CPU MCC uses the per-Simulation RNG seeded
  to `0x5eed1234` on construction and on every `reset()`. This is what
  makes the smoke tests deterministic. Don't introduce per-call `random_device`
  seeding inside the step loop.

## Build essentials

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/demoexcimer                       # interactive UI
./build/demoexcimer --bench=small         # headless benchmark
cmake --build build --target check-raii   # RAII gate
```

Dependencies: HDF5 (C), FLTK, OpenGL, plus Metal/Foundation/QuartzCore on
macOS for the GPU backend.

[1]: https://vitejs.dev/
