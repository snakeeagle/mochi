# Figure / plotting conventions

Rules for every image under `results/`, produced by
`scripts/generate_results.py`. These are standing **user requirements** — keep
them in every session. (See also the one-line reminder in AGENTS.md → *`results/`
figures*.)

## 1. One plot per figure

Each figure file is a **single plot (a single Matplotlib axes)** — never a
multi-panel montage (`plt.subplots(1, 3, ...)`, side-by-side panels A/B/C, etc.).
If a topic needs several views, produce **several files**, one plot each. The
`FIGURES` registry comment already states "one single-axes figure per file"; do
not regress to montages.

## 2. Group same-topic figures in a folder

Related figures share one `results/<topic>/` folder (e.g. `bush_film/`,
`bearing_load/`, `assembly/`). A new topic gets a new folder; the filename names
the specific view within the topic.

## 3. Annotations must not obscure the graph

- Legends go **outside** the axes (use the `_legend_above` helper) or in a
  genuinely empty corner — never over the data.
- Value labels / callouts sit in empty regions with a short leader arrow to the
  point; they must not cover curves, markers, or each other.
- Reserve margin: widen `xlim`/`ylim` or place text boxes outside the data area
  so nothing overlaps. If a label has nowhere clear to go, the figure is trying
  to show too much — split it (rule 1).

## 4. Grid / convergence tests → grid-count vs relative-error graph

Any grid- or mesh-convergence study is presented as a **grid count (x) vs relative
error (y)** graph, with:

- **one figure per quantity/channel** — never several channels/films on one axes;
  split them (e.g. a separate convergence figure for each oil film / friction
  channel);
- **monochrome (black)** line and markers — the message is the convergence *trend*,
  not a categorical colour;
- error against the finest grid (`|value - value_finest| / |value_finest|`), log
  y-axis (log-log when the grid spans decades);
- report the converged value and the grid where the relative error drops below the
  target (e.g. 1 %).

Group the figures in a `results/convergence/` folder and keep the numeric table in a
summary file (`docs/*_convergence.md` or a `.txt`).

## Rationale

The gallery is read one image at a time. Multi-panel montages and annotations
that sit on top of the curves have been flagged repeatedly. Figures are
regenerated from `generate_results.py`, never hand-edited, so these rules live in
the renderers.

## 5. Report typography and notation

Applies to every report the user reads — `.pptx` decks, Markdown under `docs/`,
HTML pages, and text inside figures (titles, axis labels, callouts).

- **One font family.** Times New Roman for everything (Korean falls back to
  Batang); Arial is the accepted alternative when a deck theme is sans. Code
  identifiers may stay as code, set in Arial, never in monospace inside prose.
- **Symbols are mathematics, not identifiers.** Write $O_h$, $\mathbf{e}_h =
  O_p - O_h$, $\delta\varphi_r$ — never `O_h`, `ecc_x`, `phi_k`. Variable
  subscripts italic, descriptive subscripts upright. The full symbol table is
  `docs/notation.md`; use its symbols and add to it rather than inventing new ones.
- **How to typeset.** Markdown: `$...$` / `$$...$$` LaTeX. HTML: MathJax
  `tex-svg.js` (cdnjs) with `$...$`; inside inline SVG use italic `<tspan>` plus a
  `dy` subscript `<tspan>`. PowerPoint: the equation editor (Alt+=) accepts LaTeX,
  or Unicode subscripts for short labels; set the theme font to Times New Roman.
  Matplotlib: `rcParams["font.family"] = "Times New Roman"` (with a Hangul
  fallback) and mathtext `$...$` in labels.
- **Why.** Underscore names and ad-hoc symbols were repeatedly found hard to read
  in decks and Markdown (2026-09-17). The rule is enforced by the
  `report-typography` skill (`.claude/skills/report-typography/`).

## 6. Bush film axes: flat in $s$, curved in $\beta$ (2026-12-03)

Every plot or exported table of a bush film along the film uses one coordinate per face:

- **Flat face: $s$** — distance along the vane from the centre of the whole straight flat
  ($L_f$ = 11.942 mm), $+$ toward the chamber, the same on both pieces. The wetted pad is
  $s \in [w_\mathrm{wet} - L_f(\theta)/2,\ w_\mathrm{wet} + L_f(\theta)/2]$ and the dry strip
  $[-L_f/2,\ -L_f/2 + 2w_\mathrm{wet}]$ (`frames.wetted_pad`). Never a coordinate centred on the
  wetted pad.
- **Curved face: $\beta$** — angle from the piece's face centre $\beta_{c,k}$, $+$ toward the
  chamber side on both pieces, $\beta_\mathrm{bush} = \mathrm{side}_k(\beta - \beta_{c,k})$ in
  degrees (export column `beta_mouthpos_deg`). Not an arc length $R\beta$ in mm, and not an angle about the land
  or the arc centre without the mirror.

Both origins are fixed to the piece, so a moving film end (the land edges move with the rotor
swing; the wetted pad shortens near BDC) shows as motion on a fixed axis.
`PHYSICS.md` §8.2, `docs/notation.md` ($s$, $\beta_\mathrm{mp}$).
