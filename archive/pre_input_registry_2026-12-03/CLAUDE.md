# CLAUDE.md

Read `AGENTS.md` first — it is the repository operating guide (setup, checks, git
discipline, physics and Python standards, documentation duties).

## Inputs, coordinates and force directions — standing rules (2026-12-03)

Two specs govern every change to model inputs, kinematics, loads and scripts. **Read the
relevant one in full before starting** such work, even if the task looks small:

| Before you … | Read |
|---|---|
| change a material, mass, geometry, oil, contact or friction value; add or edit an operating case; change grids; add a script; read or write results | `docs/INPUT_REGISTRY_SPEC.md` |
| touch kinematics, gaps, slip velocities, film/contact/gas/seal/journal loads in `src/` or `scripts/`; add a load term; fix a sign; write or change a physics test | `docs/DIRECTION_AUDIT_SPEC.md` |

Rules that hold at every stage (details and reasons are in the specs):

1. **Order.** Registry stage 0 → stage 1 → (audit stages 1–2 ∥ registry stage 2) → audit
   stage 3 → fixes one at a time. Do not start a stage before the previous one is merged.
   Stages that only move code or values must give **bitwise-identical** results
   (`scripts/check_code_move_equivalence.py`), then `_SAME_PHYSICS_AS` is updated.
2. **Inputs.** Once `inputs/` exists it is the single source of truth: edit values there only,
   bump `registry.toml` version, add a `CHANGELOG.md` entry, run
   `python tools/check_inputs.py --lock`. Never put numbers (properties, geometry in SI or mm,
   pressures, viscosity, E′, μ, σ) into `src/` or `scripts/`. Never build R22 parameters from
   defaults (`AsperityParams()` etc.). A deliberate deviation is a declared override with a
   reason; `--allow-stale` only when the user asks, and it is recorded in the result.
3. **Coordinates.** World frame, θ clockwise, φ/φ_k/β counter-clockwise, side IN = +1
   (`docs/notation.md`). Once `mochi.common.frames` exists, crank pin, groove centre, face
   angle, approach, tilt, gaps, wet offset and slip are imported from it, never re-written.
   Slip is always "surface A relative to surface B" by argument name. Until then, do not add
   new copies; list any you must touch in your report.
4. **Loads.** Every load says which body receives it. A new load term goes into the load
   ledger where it is added to the equations. A surface segment gets pressure from exactly
   one source (film, linear gas, uniform gas, asperity) — check the segment partition before
   adding a pressure.
5. **Audit tests.** A failing audit test is reported, not fixed on the spot. Do not loosen a
   tolerance, delete a test or remove an `xfail` without the user's confirmation; fixes are
   one per commit with before/after numbers (SEER A, PC2, 3600 rpm) and a `CHANGES.md`
   "Fixed" entry naming the cause class (1) coordinates, (2) friction/stress direction,
   (3) duplicated load.
6. **Scripts.** Every `scripts/*.py` is listed in `scripts/INDEX.md`; finished one-offs move to
   `archive/scripts/<group>/` with a reason in its README. Run
   `python tools/check_inputs.py --scan-scripts` before finishing script work once it exists.

### Progress (update this table when a stage is merged)

| Spec | Stage | Status |
|---|---|---|
| INPUT_REGISTRY | 0 script clean-up | not started |
| INPUT_REGISTRY | 1 move values to `inputs/` | not started |
| INPUT_REGISTRY | 2 stamps and preflight | not started |
| DIRECTION_AUDIT | 1 `frames` module | not started |
| DIRECTION_AUDIT | 2 load ledger | not started |
| DIRECTION_AUDIT | 3 tests T0–T5, failure report | not started |
| both | fixes (registry 3 / audit 4) | not started |

## Reports, decks, figures — standing requirements

- Deliver as local files in the repo (`docs/*.md`, `docs/figures/*.svg|png`,
  `.pptx`). Do not publish web artifacts unless the user asks for a link.

- Every deliverable the user reads (`.pptx`, `docs/*.md`, HTML artifacts, figure
  text) uses **Times New Roman** (Arial acceptable) and typesets symbols as
  **LaTeX mathematics** taken from `docs/notation.md` — never underscore
  identifiers like `O_h`, `ecc_x`, `phi_k` in prose or labels. Invoke the
  `report-typography` skill before producing any of these; rules in
  `docs/plotting_conventions.md` §5.
- `results/` figures: one plot per file, topic folders, annotations must not
  cover the graph (`docs/plotting_conventions.md` §1–4).
- Research numbers go out as Tecplot `.dat` alongside any PNG
  (`docs/data_export.md`); the PNG is illustration only.
