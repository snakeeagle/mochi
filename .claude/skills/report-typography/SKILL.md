---
name: report-typography
description: Apply the mochi report rules whenever writing or editing a report, deck, Markdown document, HTML page, or figure text for the user — Times New Roman/Arial only, every symbol typeset as LaTeX math from docs/notation.md (no O_h / ecc_x underscore names). Use before producing .pptx, docs/*.md, artifacts, or figure labels.
---

# Report typography and notation

Standing user requirement (2026-09-17): reports were hard to read because symbols appeared as
code identifiers (`O_h`, `e_y`, `phi_k`) in mixed fonts. Every deliverable the user reads
follows these rules. `docs/plotting_conventions.md` §5 is the human-facing statement.

## Rules

1. **Font**: Times New Roman throughout (Korean falls back to Batang / 바탕). Arial is the
   only accepted alternative. Code identifiers may remain as code but set in Arial; never
   monospace with underscores inside running prose.
2. **Symbols**: take them from `docs/notation.md` (read it first; extend it if a symbol is
   missing rather than inventing one). Typeset as mathematics:
   - variables italic, descriptive subscripts upright: $e_x$, $\varphi_k$, $\mathbf{F}_\mathrm{gas}$, $\varphi_\mathrm{ref}$
   - vectors bold ($\mathbf{e}_h$), points plain ($O_h$, $O_p$)
   - state which body a force acts on ($\mathbf{F}_{c,k}$ on the piece; $-\mathbf{F}_{c,k}$ on the rotor)
   - $\beta$ is the groove angle; the Greenwood-Tripp summit radius is $\beta_a$ in reports.
3. **Never** write `O_h`, `ecc_x`, `phi_k`, `F_gas`, `h_gap` in prose, tables, slide text or
   figure labels. Module and column names (`build_cycle_trace`, `h_gap_um`) are allowed only
   when the sentence is about the code or the file, and then as code in Arial.

## How to typeset, by medium

- **Markdown (`docs/*.md`)**: `$...$` inline, `$$...$$` display. Tables: LaTeX inside cells.
- **HTML artifact**: load MathJax from cdnjs (`https://cdnjs.cloudflare.com/ajax/libs/mathjax/3.2.2/es5/tex-svg.js`, SVG output needs no CSS or fonts) with
  `window.MathJax = { tex: { inlineMath: [["$","$"]], displayMath: [["$$","$$"]] }, options: { skipHtmlTags: ["script","style","pre","code","svg"] } }`;
  `body { font-family: "Times New Roman", Times, "Batang", serif; }`.
  Inside inline SVG (MathJax does not reach it) convert `X_sub` to
  `<tspan font-style="italic">X</tspan><tspan dy="3.2" font-size="8.5">sub</tspan><tspan dy="-3.2">&#8203;</tspan>`
  (subscript italic only when it is a single variable letter).
- **PowerPoint (`python-pptx`)**: set every run's `font.name = "Times New Roman"`; put
  equations in as Unicode (`O`, subscript via `run.font._element` `baseline="-25000"`) or
  paste LaTeX into the equation editor (Alt+=, LaTeX mode). Do not leave `O_h` in a text box.
- **Matplotlib figures**: `plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]`,
  `rcParams["mathtext.fontset"] = "stix"`, labels as mathtext `r"$h_c(\beta)$ (µm)"`.

## Checklist before handing over

- [ ] grep the deliverable for `_[a-z]` inside prose/labels — each hit is a symbol to convert or a code name to mark as code.
- [ ] one font family (plus Arial for code); no monospace in prose.
- [ ] every symbol appears in `docs/notation.md` with the same meaning.
