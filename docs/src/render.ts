// Small DSL of HTML-producing helpers used by every content module. Output is
// a string of trusted HTML composed at build/load time — no user input flows
// through, so no escaping is performed for content authors. KaTeX rendering is
// done up-front with katex.renderToString to keep the runtime path pure DOM.
import katex from "katex";

const KATEX_OPTS_INLINE = { throwOnError: false, strict: "ignore" as const };
const KATEX_OPTS_DISPLAY = { ...KATEX_OPTS_INLINE, displayMode: true };

/** Inline equation: \( ... \) */
export function eq(latex: string): string {
  return katex.renderToString(latex, KATEX_OPTS_INLINE);
}

/** Display equation: $$ ... $$ in its own block, left-aligned. */
export function eqBlock(latex: string): string {
  return `<div class="eq-block">${katex.renderToString(latex, KATEX_OPTS_DISPLAY)}</div>`;
}

/** Numbered display equation with a small ID anchor on the right. */
export function eqLabeled(latex: string, label: string): string {
  return `<div class="eq-block" id="eq-${label}">
    ${katex.renderToString(latex, KATEX_OPTS_DISPLAY)}
  </div>`;
}

/** Fenced code block. Lang appears as a header tag in the rendered block. */
export function code(content: string, lang = "cpp"): string {
  return `<pre data-lang="${lang}"><code>${escapeHtml(content)}</code></pre>`;
}

/** Inline code. */
export function ic(content: string): string {
  return `<code>${escapeHtml(content)}</code>`;
}

/** Tag pill (path, warn, good). */
export function tag(text: string, kind: "path" | "warn" | "good" | "" = ""): string {
  return `<span class="tag${kind ? " " + kind : ""}">${escapeHtml(text)}</span>`;
}

/** A small clickable-looking pill that points to a source file. Not a link —
 *  this is documentation, the user is expected to open it in their editor. */
export function srcRef(path: string): string {
  return `<span class="src-ref">${escapeHtml(path)}</span>`;
}

/** Collapsible disclosure block. Pass a string `"warn"`/`"good"` to style the
 *  border, or an options object to set both `kind` and `open`. */
export function details(
  summary: string,
  body: string,
  opts: boolean | "warn" | "good" | { open?: boolean; kind?: "warn" | "good" } = {},
): string {
  let open = false;
  let kind: "warn" | "good" | "" = "";
  if (typeof opts === "boolean") {
    open = opts;
  } else if (typeof opts === "string") {
    kind = opts;
  } else {
    open = opts.open ?? false;
    kind = opts.kind ?? "";
  }
  const cls = kind ? ` class="${kind}"` : "";
  return `<details${open ? " open" : ""}${cls}>
    <summary>${summary}</summary>
    <div class="details-body">${body}</div>
  </details>`;
}

/** Callout box. kind = "" (note), "warn", "good". */
export function callout(label: string, body: string, kind: "" | "warn" | "good" = ""): string {
  return `<aside class="callout${kind ? " " + kind : ""}">
    <span class="callout-label">${escapeHtml(label)}</span>
    ${body}
  </aside>`;
}

/** Two-column key/value table. */
export interface Row { name: string; value: string; note?: string; }
export function paramsTable(rows: Row[], opts: { name?: string; value?: string; note?: string } = {}): string {
  const head = opts.name || opts.value || opts.note
    ? `<thead><tr><th>${opts.name ?? "Name"}</th><th>${opts.value ?? "Default"}</th>${opts.note ? `<th>${opts.note}</th>` : ""}</tr></thead>`
    : "";
  const body = rows.map(r => `
    <tr>
      <td><code>${escapeHtml(r.name)}</code></td>
      <td class="default">${escapeHtml(r.value)}</td>
      ${r.note !== undefined ? `<td>${r.note}</td>` : ""}
    </tr>`).join("");
  return `<table class="params-table">${head}<tbody>${body}</tbody></table>`;
}

/** Free-form table. headers/rows are raw HTML (so cells can contain code, eq, etc.). */
export function table(headers: string[], rows: string[][]): string {
  const head = `<thead><tr>${headers.map(h => `<th>${h}</th>`).join("")}</tr></thead>`;
  const body = `<tbody>${rows.map(r => `<tr>${r.map(c => `<td>${c}</td>`).join("")}</tr>`).join("")}</tbody>`;
  return `<table>${head}${body}</table>`;
}

function escapeHtml(s: string): string {
  return s
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}
