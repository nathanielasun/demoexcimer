# demopic docs

Static TypeScript single-page documentation for the demopic 2D PIC plasma
simulator. KaTeX for equation rendering, collapsible sections via the native
`<details>` element, dark/light theme toggle.

## Quick start

```bash
cd docs
npm install
npm run dev        # http://localhost:5180
```

## Build

```bash
npm run typecheck  # tsc --noEmit
npm run build      # produces dist/, ready for any static host
npm run preview    # local preview of the production build
```

The production build sets `base: "./"`, so `dist/index.html` works when opened
directly from disk as well as when served.

## Layout

```
docs/
├── package.json        npm + scripts
├── tsconfig.json       strict TypeScript
├── vite.config.ts      base "./", port 5180
├── index.html          shell (sidebar + main)
└── src/
    ├── main.ts         entry — wires routing, theme, scroll-spy
    ├── styles.css      design tokens + layout
    ├── render.ts       HTML helpers: eq, code, details, callout, table, srcRef
    └── content/
        ├── index.ts        section registration
        ├── overview.ts
        ├── architecture.ts
        ├── particles.ts
        ├── step-loop.ts
        ├── fields.ts       ⭐ Poisson grid, CIC, SOR — equations included
        ├── solvers.ts      ⭐ Higuera-Cary pusher — full derivation
        ├── mcc.ts          collisions + ionization
        ├── backends.ts     CPU vs Metal
        ├── diagnostics.ts
        ├── ui.ts
        ├── building.ts
        ├── limitations.ts  ⭐ what demopic does NOT do
        └── maintaining.ts  source → docs section mapping
```

## Updating the docs

When you change demopic source, find the corresponding entry in
`docs/src/content/maintaining.ts` and update the matching content module.
The build will fail on TypeScript errors or unresolved imports —
`npm run build` is the gate.

See the project-level `CLAUDE.md` (symlinked from `AGENTS.md`) for the
authoritative instructions to AI agents working in this repo.
