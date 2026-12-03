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
   (`docs/notation.md`). Crank pin, groove centre, face angle, approach, tilt, gaps, wet
   offset and slip are imported from `mochi.common.frames` (since 2026-12-03), never
   re-written. Slip is always "surface A relative to surface B" by argument name
   (`frames.slip(of=..., relative_to=...)`).
4. **Loads.** Every load says which body receives it. A new load term is recorded in the load
   ledger (`frames.LoadTerm`) where it is added to the equations, and its coordinate/gap
   formulas come from `frames`. A surface segment gets pressure from exactly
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
7. **Record physics changes in `PHYSICS.md`.** Every stage or fix that changes — or moves the
   definition of — a governing equation, coordinate axis, sign convention or quantity
   definition writes it into `PHYSICS.md` in the same piece of work (a dated subsection, e.g.
   §8.1 for registry stage 2), and adds each new symbol to `docs/notation.md`. If nothing
   physical changed, say so there explicitly (e.g. "bitwise-identical, 80 arrays").
   `PHYSICS.md` and `docs/notation.md` are CRLF: edit with the Edit tool or Python raw strings
   (plain strings turned `\b`, `\a`, `\n`, `\r` in LaTeX into control characters once).
8. **Direction words (user, 2026-12-03).** Say **챔버 쪽 / 챔버 방향** (English: chamber side,
   toward the chamber) for the end of the groove that opens to the piece's chamber, and
   **크랭크 쪽 / 크랭크 방향** (crank side, toward the crank) for the end that opens to the
   crank space — in prose, comments, docstrings, labels and slide text, names of spaces and
   features included (크랭크 쪽 압력, 크랭크 쪽 채널, 챔버 쪽 개구; crank-side pressure,
   crank-side channel, chamber-side opening). Never 마우스 / 리세스 / mouth / recess in new
   text. Code identifiers, export columns, dict and TOML keys keep their old names
   (`recess_pressure_pa`, `beta_mouthpos_deg`, `mouth_in`, `GROOVE_MOUTH_HALF_RAD`), and so
   do the symbols $\beta_\mathrm{mouth}$, $p_\mathrm{rec}$. "Discharge recess" (토출 리세스,
   a cylinder cut-out) and "bearing recess" are other things and keep their names.

### Progress (update this table when a stage is merged)

| Spec | Stage | Status |
|---|---|---|
| INPUT_REGISTRY | 0 script clean-up | done 2026-12-03 (82 → `archive/scripts/`, `scripts/INDEX.md`) |
| INPUT_REGISTRY | 1 move values to `inputs/` | done 2026-12-03 (bitwise-identical; fingerprint `c36fb23462f9` → `e49c0fee2131`; lock `bc3d3710f28f`) |
| INPUT_REGISTRY | 2 stamps and preflight | done 2026-12-03 (bitwise-identical; fingerprint `8fe7ddfc72f4` → `e49c0fee2131`; lock `c92c7502ea6a`; tests run preflight in `record` mode except `@pytest.mark.preflight`) |
| DIRECTION_AUDIT | 1 `frames` module | done 2026-12-03 (bitwise-identical, 80 + 89 arrays; every `src` site and all `scripts/` (d) sites moved onto `frames` or allowed with a reason — 0 open, 26 allowed; fingerprint alias in `_SAME_PHYSICS_AS`) |
| DIRECTION_AUDIT | 2 load ledger | done 2026-12-03 (both models; per-body sums ≤ 3e-16 rel; `tests/test_load_ledger.py`) |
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
