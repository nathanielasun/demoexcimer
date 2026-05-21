// Entry point. Renders the section list into the sidebar, wires hash-based
// routing, and reveals the first matching section on load. KaTeX is rendered
// up-front in render.ts so this file is pure DOM plumbing.

import "katex/dist/katex.min.css";
import "./styles.css";

import { sections, type Section } from "./content/index";

const navEl = document.getElementById("nav") as HTMLElement;
const contentEl = document.getElementById("content") as HTMLElement;
const themeToggle = document.getElementById("theme-toggle") as HTMLButtonElement;

function renderAll(): void {
  contentEl.innerHTML = sections.map(renderSection).join("");
}

function renderSection(s: Section): string {
  return `<section id="${s.id}" class="section" data-section="${s.id}">
    <h1>${s.title}</h1>
    ${s.lead ? `<p class="lead">${s.lead}</p>` : ""}
    ${s.render()}
  </section>`;
}

function renderNav(): void {
  const groups = new Map<string, Section[]>();
  for (const s of sections) {
    const g = s.group ?? "Reference";
    if (!groups.has(g)) groups.set(g, []);
    groups.get(g)!.push(s);
  }
  const html: string[] = [];
  for (const [group, items] of groups) {
    html.push(`<div class="nav-group">${group}</div>`);
    for (const s of items) {
      html.push(`<a href="#${s.id}" data-target="${s.id}">${s.title}</a>`);
    }
  }
  navEl.innerHTML = html.join("");
}

function setActive(id: string): void {
  navEl.querySelectorAll<HTMLAnchorElement>("a").forEach(a => {
    a.classList.toggle("active", a.dataset.target === id);
  });
}

function syncActiveFromScroll(): void {
  // Pick the section whose top is closest to but past the offset line.
  const offset = 90;
  let bestId: string | null = null;
  for (const s of sections) {
    const el = document.getElementById(s.id);
    if (!el) continue;
    const top = el.getBoundingClientRect().top;
    if (top - offset <= 0) bestId = s.id;
    else break;
  }
  if (bestId) setActive(bestId);
}

function initialHashRoute(): void {
  const id = location.hash.slice(1);
  if (!id) {
    setActive(sections[0]?.id ?? "");
    return;
  }
  const el = document.getElementById(id);
  if (el) {
    el.scrollIntoView({ block: "start" });
    setActive(id);
  }
}

function initTheme(): void {
  const stored = localStorage.getItem("demoexcimer-docs-theme");
  const prefersDark = window.matchMedia("(prefers-color-scheme: dark)").matches;
  const initial = stored ?? (prefersDark ? "dark" : "light");
  document.documentElement.setAttribute("data-theme", initial);
}

function toggleTheme(): void {
  const cur = document.documentElement.getAttribute("data-theme") === "dark" ? "light" : "dark";
  document.documentElement.setAttribute("data-theme", cur);
  localStorage.setItem("demoexcimer-docs-theme", cur);
}

initTheme();
renderNav();
renderAll();
initialHashRoute();
syncActiveFromScroll();

themeToggle.addEventListener("click", toggleTheme);

window.addEventListener("hashchange", () => {
  const id = location.hash.slice(1);
  if (id) setActive(id);
});

document.addEventListener("scroll", () => {
  // Inexpensive — sections is small.
  requestAnimationFrame(syncActiveFromScroll);
}, { passive: true });
