import type { Section } from "./index";
import { code, callout, srcRef, ic, table } from "../render";

export const maintaining: Section = {
  id: "maintaining",
  title: "Maintaining these Docs",
  group: "Operations",
  lead: "When source changes, the corresponding section in /docs must be updated. Mapping below.",
  render: () => `
    <p>${srcRef("CLAUDE.md")} (with ${srcRef("AGENTS.md")} as a symlink) is the
    durable instruction file for any agent or contributor working in this
    repository. Its core directive: <strong>after every program update that
    touches the source paths below, update the corresponding section in
    ${ic("docs/src/content/")}.</strong></p>

    <h2>Mapping: source change → docs section</h2>

    ${table(
      ["If you touch …", "Update this content module"],
      [
        ["<code>src/fields/</code> or <code>include/demoexcimer/fields/</code>", srcRef("docs/src/content/fields.ts")],
        ["<code>src/pusher/</code> or <code>src/backend/*/kernels/push.metal</code>", srcRef("docs/src/content/solvers.ts")],
        ["<code>src/backend/</code>, <code>*.metal</code>, <code>metal_backend.mm</code>", srcRef("docs/src/content/backends.ts")],
        ["<code>src/mcc/</code> or perform_mcc/ionize_krypton in <code>src/simulation.cpp</code>", srcRef("docs/src/content/mcc.ts")],
        ["<code>src/diag/</code>, <code>include/demoexcimer/diag/</code>, IO exports", srcRef("docs/src/content/diagnostics.ts")],
        ["<code>include/demoexcimer/core/{constants,species,params}.h</code>", srcRef("docs/src/content/particles.ts")],
        ["<code>src/simulation.cpp</code> step loop or top-level orchestration", srcRef("docs/src/content/step-loop.ts") + " or " + srcRef("docs/src/content/overview.ts")],
        ["<code>CMakeLists.txt</code> or <code>include/demoexcimer/bench/bench_cases.h</code>", srcRef("docs/src/content/building.ts")],
        ["<code>src/ui/</code>", srcRef("docs/src/content/ui.ts")],
        ["Any new architectural limit (cap, clamp, hard assumption)", srcRef("docs/src/content/limitations.ts")],
      ],
    )}

    <h2>Checklist for a docs update</h2>

    <ol>
      <li>Identify the affected content module(s) using the table above.</li>
      <li>Update the prose, code blocks, equations, and tables to match the
        new behavior. Code snippets in <code>code(\\\`...\\\`, "cpp")</code> must
        match the current source verbatim.</li>
      <li>If the change adds a new permanent limitation, append a
        ${ic("details(...)")} block to ${srcRef("docs/src/content/limitations.ts")}.</li>
      <li>If the change touches a numerical constant, double-check every
        equation and table that quotes it.</li>
      <li>Run the docs build to verify no TypeScript or KaTeX errors:</li>
    </ol>

    ${code(`cd docs
npm install        # first time only
npm run typecheck  # TypeScript only
npm run build      # tsc --noEmit + Vite production build
npm run dev        # live preview at http://localhost:5180`, "bash")}

    ${callout("Single source of truth",
      `<p>Equations and parameter defaults are duplicated between the C++
      source and these docs. When in conflict, the C++ source is authoritative
      — the docs must be updated to match, not the other way around.</p>`)}

    <h2>Authoring conventions</h2>

    <ul>
      <li>Use ${ic("eq(\"...\")")} for inline equations, ${ic("eqBlock(\"...\")")} for
        display equations. Both use KaTeX — no MathJax-only macros.</li>
      <li>Use ${ic("code(content, \"cpp\")")} (or <code>metal</code> / <code>bash</code>)
        for code blocks. Cells in tables can carry inline code via ${ic("ic(\"...\")")}.</li>
      <li>Use ${ic("details(summary, body)")} for collapsibles; long derivations,
        full code dumps, optional reading.</li>
      <li>Use ${ic("callout(label, body, kind)")} for warnings (<code>warn</code>),
        invariants (<code>good</code>), or neutral notes (default).</li>
      <li>Reference source paths via ${ic("srcRef(\"src/...\")")} — they render
        as a small pill that visually distinguishes the link from prose.</li>
      <li>Section IDs (used in anchors) are stable. Do not rename a section
        ${ic("id")} without updating any cross-references.</li>
    </ul>

    <h2>Where the docs are hosted</h2>

    <p>The docs are static — <code>npm run build</code> produces a
    <code>dist/</code> directory that can be served by any static host (or
    opened directly from disk as <code>file://...index.html</code>, thanks to
    Vite's <code>base: "./"</code>). The build does not embed any
    user-specific state — it is safe to publish.</p>
  `,
};
