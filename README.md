# demoexcimer

Fork of [demopic](../demopic) for **KrF excimer-laser** plasma kinetics: hybrid **weighted PIC** (electrons, ions) plus **grid-resolved state chemistry** (Kr excited states, KrF\*, halogen partners, specimen states).

## Status

**demoexcimer** builds as a renamed fork with hybrid PIC + grid state chemistry, multiple electric drive modes, magnetic grid support, and KrF state network (optional). Authoritative roadmaps:

| Document | Purpose |
|----------|---------|
| [docs/plans/KRF_IMPLEMENTATION_PLAN.md](docs/plans/KRF_IMPLEMENTATION_PLAN.md) | Engineering phases, modules, APIs, tests |
| [docs/plans/DOCS_UPDATE_PLAN.md](docs/plans/DOCS_UPDATE_PLAN.md) | Parallel updates to the Vite/KaTeX docs site |

## Build (unchanged from demopic until rename)

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/demoexcimer --conservation-smoke=500
```

## Relationship to demopic

- **Upstream reference:** `../demopic` — bugfixes and generic PIC improvements should merge there first when possible.
- **demoexcimer-only:** state networks, KrF chemistry, radiation, specimen coupling, KrF-specific diagnostics and UI.

## Agent instructions

See `CLAUDE.md` / `AGENTS.md` (demopic conventions apply until Phase 0 renames the namespace and binary).
