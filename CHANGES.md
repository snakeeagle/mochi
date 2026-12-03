# Changes

Substantive changes are recorded here with their reason. Keep entries concise
and append new work under `Unreleased`; Git remains the detailed history.

## Unreleased

### Changed — direction words: chamber side / crank side (2026-12-03, user decision)

- **Why.** "Mouth" and "recess" kept being misread. The ends of the groove are now named after
  where they open: **챔버 쪽 / chamber side** (to the piece's chamber) and **크랭크 쪽 / crank
  side** (to the crank space), also in the names of spaces and features (크랭크 쪽 압력 /
  crank-side pressure, 크랭크 쪽 채널 / crank-side channel, 챔버 쪽 개구 / chamber-side
  opening). Rule: `CLAUDE.md` rule 8, `docs/notation.md` §8.
- **What.** Prose, comments, docstrings, messages and plot labels in `src/`, `scripts/`,
  `bench/`, `tests/`, `docs/`, `inputs/` (comments and notes) and the top-level documents:
  106 files, 717 lines. Not touched: identifiers, export columns, dict and TOML keys
  (`recess_pressure_pa`, `beta_mouthpos_deg`, `mouth_in`, `GROOVE_MOUTH_HALF_RAD`), the symbols
  $\beta_\mathrm{mouth}$ and $p_\mathrm{rec}$, inline code and math, `archive/`, `results/`,
  `field_kit/`, test fixtures and decks. "Discharge recess" (토출 리세스, a cylinder cut-out)
  and "bearing recess" are other features and keep their names.
- **Check.** No formula changed: the 80 arrays are bitwise identical to
  `tests/data/equivalence_reference_2026-12-03_flat_s.npz`; the new source digest
  `c446675e3f7c` is aliased to `a086c6778deb` in `_SAME_PHYSICS_AS`, so the fingerprint stays
  `9ba1a7703a05` and caches stay valid. Ruff counts per rule unchanged (lines re-wrapped where
  the longer words passed 100 columns).

### Changed — one flat coordinate $s$, from the centre of the whole flat (2026-12-03, user decision)

- **Why.** The flat solvers measured $s$ from the wetted-pad centre and took a shifted approach
  $\delta - w\gamma$, while exports, figures and `notation.md` used the flat centre; every
  consumer had to remember the shift and a $-\mathrm{side}\,wN$ moment transfer (two hand-written
  copies in `film9/dynamics.py`, more in scripts).
- `films.flat_slider_film(..., pad_centre_m=0.0)`, `_flat_film_on_piece(..., pad_centre=)`,
  `_flat_asperity_contact(..., pad_centre=)`: the pad is `pad_centre ∓ L/2`, `position_m` and the
  moment are about $s = 0$. The 9-DOF passes the flat-centre approach and `pad_centre = w`; the
  G–T flat nodes sit at $s = w \mp L/2$. `frames.flat_gap(s, c, δ, γ)` lost its `wet` argument;
  `frames.wetted_approach` removed, `frames.wetted_pad` added. Probe payload: `approach` at the
  flat centre plus `pad_centre`; old records replay with `pad_centre = 0`.
- Same equation: loads at fixed states bitwise identical where $w = 0$, ≤ 3.2e-14 relative where
  the flat is dry; G–T static frames ≤ 6e-16 m. The short 9-DOF orbit moves by up to 3.9e-2
  (OUT curved film) — a one-ulp tilt change in the old code moves it by 5.5e-2 (rounding
  amplified by the orbit, PHYSICS.md §8.2). No `_SAME_PHYSICS_AS` alias: the fingerprint is now
  `9ba1a7703a05` and caches made before are stale. The bitwise guard
  (`tests/test_inputs_equivalence.py`) was re-based on the new code at the user's request:
  `tests/data/equivalence_reference_2026-12-03_flat_s.npz` (80 arrays, reproduced 80/80 by a
  second run); the stage-1 reference is kept for the record.
- Scripts: every probe replay passes `pad_centre=record.get("pad_centre", 0.0)`
  (`bush6_reference_9dof`, `cavitation_reynolds_check`, `export_cavitation_study`,
  `film_flow_field`, `film_mass_error`, `fluctuation_diag`, `inertia_map_q`,
  `measure_load_sharing`); the flat-coordinate shift in `export_cavitation_study` /
  `film_flow_field` applies to old records only; the double $w$ transfer removed from the live
  spies `film_pressure_snapshot`, `film_force_share`; `bush6_validate`, `fluctuation_analysis`,
  `generate_results` (`render_film_clearance_bush_flat`, `_data_flat_map`, which keeps its
  $+\varphi_k$ tilt pending the user) on flat-centre $s$.
- `docs/plotting_conventions.md` §6: flat films plotted in $s$ (flat centre), curved in $\beta$
  (face centre, chamber-side opening $+$, degrees). Figures not yet regenerated.
- `notation.md` $s$, $w_\mathrm{wet}$; PHYSICS.md §8.2.

### Added — coordinate module `common/frames.py` and the load ledger (2026-12-03, direction audit stages 1–2)

- **Why.** Direction errors kept coming back with each new model (journal spin 2026-10-08, IN
  mirror 2026-10-10, `pad_moves` 2026-10-12, seal friction sign 2026-11-23, Poiseuille reaction
  and groove-arc gas double count 2026-11-26) because the same kinematics were copied into
  every model and script (`docs/DIRECTION_AUDIT_SPEC.md` §1–2).
- `src/mochi/common/frames.py`: `BodyState`, `KinematicState`, `LoadEnvironment`; crank pin,
  rotor axes, groove centre, piece datum, face angle/axes, flat approach/tilt, wet offset,
  curved/flat gap, point velocity, `slip(of=, relative_to=)`, node slips, `mirror`, `rotate`,
  `translate_velocity`; `LoadTerm`, `reaction`, `body_totals`. Imports no other module.
- Moved onto it: `film9/dynamics.py` (`evaluate`, initial condition, post-processing),
  `gt7/bush_contact6.py` (`roller_pose`, `piece_reference`, `piece_loads`, `rotor_terms`),
  `common/contact.py`, `common/journal.py`, `film9/animation.py`, and — not in the spec's
  list — `common/chamber.py` (3) and `geometry.prescribed_state`.
- Loads at any state: `film9_load_model(...)` (`environment`, `kinematic_state`,
  `evaluate_state`), `Bush6Model.environment / kinematic_state / loads / pose_of`. The flat face
  is measured relative to the vane and the rotor gas in the cylinder's axes, which reduces
  exactly to the old expressions for the fixed vane and cylinder.
- Ledger: `integrate_rotor_bush_orbit(..., ledger=callback)`, `Bush6Model.ledger(...)`;
  `SliderFilmForce.couette_force_n / poiseuille_force_n` (the two halves of `shear_force_n`,
  which is computed as before). Per-body sums equal the applied loads to ≤ 3e-16 relative
  (`tests/test_load_ledger.py`).
- Results unchanged: 80 arrays (`check_code_move_equivalence.py`) and 89 arrays (journal-only
  and sealing-contact orbits, `prescribed_state`, cycle trace) bitwise identical;
  `_SAME_PHYSICS_AS["3d9a19eca78b"] = "e49c0fee2131"`; no cache invalidated.
- Found, not changed (PHYSICS.md §8.2): 9-DOF flat slide speed omits $\dot\varphi_k d_f$ that
  G–T keeps; 9-DOF journal/seal speeds are prescribed, G–T journal sign is the state's;
  `contact.integrate_sealing_contact` still has the pre-2026-11-23 seal friction sign;
  `generate_results._data_flat_map` writes the flat tilt as $+\varphi_k$ (opposite to `src` on
  the IN piece).
- Scripts: 47 sites in 12 files moved onto `frames` (`bush6_compare`, `bush6_contact`,
  `bush6_reference_9dof`, `bush6_validate`, `chamber_pressure_gif`, `export_cavitation_study`,
  `film_pressure_snapshot`, `fluctuation_analysis`, `generate_results`, `oil_pocket_dynamic`,
  `predict_speed_sweep`, `reconstruct_curved_clearance`). 8 drawing-only entries (21 hits) in
  `inputs/scan_allow.toml`. The pre-conversion copies of the 14 scanned files are kept in
  `tests/fixtures/scan_6_6_2/` (excluded from ruff) so the detector test keeps its anchors.
  `generate_results.render_film_clearance_bush_flat` now includes the wet-offset term
  $w_\mathrm{wet}\gamma_{f,k}$ in the flat gap; the figure does not change (the plotted angles
  72–92° have $w_\mathrm{wet} = 0$; elsewhere the missing term is ≤ 0.04 µm).
  The last 13 hits on 12 lines, by user decision: the slider-crank height in
  `exp_phase_check`, `gap_error_budget` is `frames.groove_height_on_vane` with $e$, $l_g$ from
  `inputs/` (was 4.5, 25.0 written in; same values), and the unused copy in `exp_bush_y_check`
  is deleted; the vectorised pin/groove in `fluctuation_analysis.eccentricity` and
  `generate_results._orbit_frames` call `frames` per sample and the journal gap in
  `render_film_clearance_journal` is `frames.curved_gap` (outputs bitwise identical, checked
  against the old functions); the independent recomputations in `bush6_validate` V3 (film force
  ×2 and the flat-moment transfer, a detector hit on `-side * f_m`) and
  `cavitation_reynolds_check.curved_forces` are allowed (3 entries). (d): 0 open, 26 allowed;
  `test_scripts_have_no_open_kinematics` passes, and the (a) detector checks now read the
  §6.6.2 copies in `tests/fixtures/scan_6_6_2/` like the (d) ones.
- `frames.flat_moment_to_world(side, M)` = $-\mathrm{side}\,M$ replaces the three hand-written
  pad-local → world flat moment mirrors (`film9/dynamics.py` film and asperity, `gt7`
  `linear_flat_gas`), the conjugate of `flat_tilt`; `frames.groove_height_on_vane`. 80 arrays
  bitwise identical; `_SAME_PHYSICS_AS["a78afe8b7ff9"] = "e49c0fee2131"`.
- Checked: the dry flat strip (beyond the vane tip, up to 0.471 mm) is in the piece force and
  moment in both models as crank-side-pressure gas (PHYSICS.md §8.2).
- Docs: PHYSICS.md §8.2, `docs/notation.md` §2b and header line, ARCHITECTURE.md, AGENTS.md,
  CLAUDE.md.

### Added — input stamps, preflight, `--results`, `--scan-scripts` (2026-12-03, registry stage 2)

- **Why.** With the values outside `src`, an edited input would not move the source-hash
  fingerprint, and a script could still hand a model its own numbers unnoticed
  (`docs/INPUT_REGISTRY_SPEC.md` §5–6).
- `src/mochi/common/preflight.py`: per model, the input values a run uses (from its actual
  arguments) and the registry's for a case; `check` (before computing), `declare`,
  `stamp_status`, `verify_results`, `guard_results`. `inputs.py`: `Resolved`, `resolve`,
  `verify_run`, `verify_results`, `add_cli_args`, `StaleInputError` message (§6.4),
  `physics_digest`; `scan_allow.toml` left out of the content digest (lock rewritten).
- `integrate_rotor_bush_orbit` and `Bush6Model` take `inputs_declared`, `declare_reason`,
  `allow_stale`, `label`; the result carries `inputs_stamp`. Film-probe records carry `params`
  (per-face G-T parameters, viscosity, inputs version) for offline re-solves.
- `physics_fingerprint` folds in the input digest; `_INPUTS_IN_SOURCE` keeps it at
  `e49c0fee2131` for today's inputs. Stage-2 code again bitwise-identical (80 arrays),
  `_SAME_PHYSICS_AS["8fe7ddfc72f4"] = "e49c0fee2131"`; no cache invalidated. The import walker
  now also reaches `gt7/bush_contact6.py` (via `preflight`).
- Stamps written by `film9.io.run_cases` rows (and `load_cache` checks them),
  `run_clearance_study.py` (dig cases declared; cached-case check also compares the case),
  `bush6_contact.py` (sensitivity settings declared). Readers guarded:
  `analyse_clearance_study`, `make_clearance_deck`, `bush6_compare`, `bush6_report`,
  `bush6_deck_figs` (stop on unstamped results unless `--allow-stale`).
- `tools/check_inputs.py --results`, `--scan-scripts [--strict]` (`tools/scan_scripts.py`,
  allow list `inputs/scan_allow.toml`). `scripts/apply_rig_condition.py` →
  `archive/scripts/E_input_registry/`.
- Tests: `tests/conftest.py` (preflight `record` for the tests written before the registry,
  `enforce` under `@pytest.mark.preflight`), `test_inputs_preflight.py`,
  `test_scan_scripts.py`.
- Docs: `PHYSICS.md` §8.1 (where each input is defined, case-pressure and derived-value
  definitions, preflight comparison, fingerprint definition; governing equations, axes and
  signs unchanged), §4.8 constant pointers now name `inputs/`; `docs/notation.md` §7a.

### Added — input registry `inputs/`, values moved out of `src` (2026-12-03, stage 1)

- **Why.** Inputs were spread over `src` constants, `rig_conditions.py` and script-local
  copies, so each new model re-typed values and scripts drifted from the model
  (`docs/INPUT_REGISTRY_SPEC.md` §1). Now one folder holds them and `src` only reads.
- `inputs/` (`README.md`, `CHANGELOG.md`, `registry.toml`, `materials`, `parts`, `geometry`,
  `lubricant`, `contact`, `numerics`, `cases/{chamber_default,seer_a,pc2,test_2026-10-23,
  seer_a_r290_pressures}.toml`, `registry.lock`); loader `src/mochi/common/inputs.py`
  (unit-suffix and `check_*` checks, derived $E'$, masses, viscosity; content digest);
  `tools/check_inputs.py` (folder check, `--lock`). The `src` constant names are unchanged;
  `rig_conditions.py` is a compatibility view; `run_clearance_study.CONDITIONS` / `GRID` read
  the registry.
- **No number changed.** 173 module constants are bitwise the same, and a 1-revolution
  유막 9 자유도 orbit plus six G-T static frames (80 arrays) match the pre-move backup
  (`archive/pre_input_registry_2026-12-03/`) to the last bit. `film9/io.py`
  `_SAME_PHYSICS_AS["c36fb23462f9"] = "e49c0fee2131"`, so every cache stays valid.
- The fingerprint's import walker now also follows `from mochi.common import inputs`
  (it only read `node.module`), so `inputs.py` is hashed. Until stage 2 the fingerprint
  does not see the TOML values themselves.
- `scripts/apply_rig_condition.py` refuses to rewrite `chamber.py` (removed in stage 2); the
  default case is `default_case` in `inputs/registry.toml`.
- Tests: `test_inputs_loader.py`, `test_inputs_digest.py`, `test_inputs_equivalence.py`
  (`slow`, reference `tests/data/input_registry_stage1_before.npz`); `slow` marker registered.
- Left in `src` on purpose: `DISCHARGE_VALVE_RISE_FRACTION` (model assumption), the generic
  steel–steel constants used by `reference.py`, algorithm tolerances.

### Changed — 82 finished scripts archived (2026-12-03, input-registry stage 0)

- **Why.** 82 of the 168 `scripts/` were finished one-offs (deck patches, fix-check
  comparisons, the October integrator study, the image pipeline before `ws_*`). The coming
  `tools/check_inputs.py --scan-scripts` would otherwise drown real violations in them
  (`docs/INPUT_REGISTRY_SPEC.md` 7, stage 0; user decision).
- **What.** Moved, contents untouched, to `archive/scripts/A_deck` (18), `B_fix_checks` (11),
  `C_integrator` (14), `D_image_early` (39); reasons and how to re-run in
  `archive/scripts/README.md`. Nothing that stays imports or calls them by path (checked over
  `scripts/`, `tests/`, `src/`, `bench/`, `tools/`, `field_kit/`). New `scripts/INDEX.md`
  lists the 86 that stay. Doc paths that tell how to run a moved script now point into
  `archive/scripts/` (`docs/DRAFT_REVIEW_v4.md`, `docs/EXP_IMAGE_ANALYSIS_SUMMARY.md`,
  `docs/explicit_integrator_study_2026-10.md`, `docs/notation.md`, `R22_CONDITIONS.md`,
  `tools/bush_align/README.md`); older `CHANGES.md` entries are history and keep the old paths.
  `pyproject.toml`: ruff `extend-exclude = ["archive/scripts"]`.
- **Checks.** Each of the 86 remaining scripts parses and imports exactly as before (70 import,
  10 fail as before on a missing `cv2` or `C:\Users\user\ws_tmp\er_wmap.pkl`, 6 not imported
  because they compute at module level). Ruff: no new findings in `scripts/`, `src/`, `tests/`.
  `pytest`: 697 passed, 5 failed (before: 774 passed, 10 failed). The 82 fewer cases are
  `test_orbit_configuration::test_no_production_caller_respells_the_model_flags`, which runs
  once per `scripts/*.py` and passed for every archived file; the 5 fewer failures are the
  tests re-based to R22 above. The 5 failures are the same ones as before.
  The pre-move tree is kept in `archive/pre_input_registry_2026-12-03/` (this folder is not
  under git).

### Changed — five tests re-based from the R410A rig to the R22 port pressures (2026-12-03, user)

- **Why.** Five tests had failed since the R22 switch (2026-10-21, `R22_CONDITIONS.md` §6.2)
  because their expected values were set on the R410A rig (0.82 / 3.24 MPa, crank-side pressure 4.0 MPa,
  n 1.07). Each was checked: the model is right and the bound was the R410A one. The new
  bounds hold for every R22 case on record (default 6.3 / 15.2 / 16.0 kgf/cm²A, SEER A,
  Pressure condition 2). No source file changed.
- `test_bush_film` default boundary conditions: crank side `4.0e6` → `RECESS_PRESSURE_PA`.
- `test_chambers` delivery continuity at the valve opening: the opening is found by bisection
  over the whole stroke, not in a fixed 3.7–4.1 rad window. That window was set around the
  R410A opening (220.6°); R22 opens at 186.9° (SEER A 190.3°, PC 2 213.0°), so the scan began
  inside the open phase. At the true opening the pressure is continuous to 7.6e-4
  (tolerance unchanged, 2e-3).
- `test_chambers` valve-angle shift from the compression-start reading: 0.5° → 0.6° (default
  0.503°, SEER A 0.486°, PC 2 0.383°; R410A 0.352°). A lower pressure ratio opens the valve
  earlier, where the shift is larger.
- `test_indicated_work` scale: 15–35 J / 450–1050 W → 8–25 J / 240–750 W (default 11.8 J,
  354 W at 30 Hz, hand estimate ~12.5 J; SEER A 13.4 J; PC 2 18.3 J; R410A 24.4 J).
- `test_rotor_bush_dynamics` flat boundary friction vs Couette shear: 10× → 5×. On the test's
  coarse orbit the ratio is 8.6 at the default (boundary 11.8 W, mean flat asperity load
  219 N), SEER A 10.1, PC 2 24.7; R410A pressures give 23.4 (669 N). The lower gas load presses
  the piece less onto the vane, so boundary friction falls while Couette barely moves.
- Left failing as before: `test_seal_contact_is_engaged_and_physical`, `test_reference_harness`
  ×2 (they pin outcomes from before the 2026-10-08/09 journal fixes; the seal force is 84.8 N
  even at R410A pressures, so this is not an R22 effect) and `test_field_kit_sync` ×2 (kit
  copy of 2026-10-29).

### Changed — G-T quasi-static two-pass solve moved into src (2026-12-01)

- **Why.** The two passes of the quasi-static (A) solve -- pass 1 with the datum velocities,
  then the friction direction from pass 1's own rates -- lived in `scripts/bush6_contact.py`,
  so `src/` showed only one pass, and `scripts/bush6_validate.py` carried its own copy without
  the step that keeps non-`ok` frames out of the rates.
- **What.** `mochi.gt7.bush_contact6.solve_static_orbit_two_pass` (returns `TwoPassOrbit`:
  both passes, the rates, the pass difference). Both scripts call it. Spec 3.1 now says what
  the code does: crank-angle central differences x omega, not a Fourier derivative, and the
  non-`ok` frames interpolated before differencing.
- **Effect.** Case runs unchanged: PC 2 M1-A re-solved with the old inline code and with the
  function gives bitwise-identical pass 1, rates, pass 2, statuses and residuals, and both match
  the stored `results/bush6_contact/pc2/M1-A/state.npz` to the bit (nothing was written). `bush6_validate.v5` now interpolates non-`ok` pass-1 frames
  before differencing, so its rates can change where pass 1 has such frames.
  `bush_contact6.py` is outside the physics fingerprint, so no cache is invalidated.

### Changed — src/mochi split by bush model (2026-11-27)

- **Why.** The 유막 9 자유도 model and the G-T contact model (G-T 6/7/9 자유도) sat side by side
  in one flat package, and the G-T model imported its rigid-body helpers from the film model's
  `dynamics.py`. Splitting lets each be read (and later changed) on its own.
- **Layout.** `mochi.common` (geometry, chamber, oil, films, journal, contact, rigid_body,
  rig_conditions, verification), `mochi.film9` (dynamics, reference, io, animation),
  `mochi.gt7` (bush_contact6); `cli.py`, `gui.py` stay at the top. The mass data, inertia / CM
  constants, groove openings, friction regularisation, reference kinematics, piece contour, gas
  grid and `rigid_body_accelerations` were cut verbatim from `dynamics.py` into
  `common/rigid_body.py`. Every `mochi.<module>` import and reference in `src/`, `scripts/`,
  `tests/`, `bench/`, `tools/`, `archive/legacy_models/` and the current-state `.md` files was
  rewritten; no compatibility aliases at the old paths. Older entries here keep the old names.
- **Same physics, caches kept.** A 1-revolution production-flag orbit and six G-T M1 static
  frames are bitwise identical before and after (`scripts/check_code_move_equivalence.py`).
  The source digest changed only because the bytes moved, so `film9/io._SAME_PHYSICS_AS` maps
  it (`07438ea38c38`) onto the pre-split `e49c0fee2131`; `_package_sources` now walks the
  subpackages.
- **Not rebuilt.** `field_kit/lib` keeps its own (older, flat) copy of the package; it was
  already out of date before the split (`bench/field.py`, `bench/pipeline/edges.py`).

### Fixed — groove-arc gas pressure on the rotor (2026-11-26)

- **Cause.** `chamber._wetted_rotor_force` gave the rotor's groove arc (264.3° of material) the
  bore-angle rule of the rest of the contour: half suction, half compression about the vane line.
  Its "covered by a bush piece" skip (`SwingBush.occupies`) never fired, because the groove circle
  lies outside the piece outline by the curved clearance (28.5 µm > the 20 µm shift). So the
  9-DOF model counted the wetted land twice (film reaction + chamber gas), and both models put
  chamber gas instead of the crank-side pressure on the groove bottom.
- **Fix.** `groove_arc_regions` splits the arc at the prescribed pose into the two wetted lands
  $\Gamma_w$ (rotor land ∩ piece face, 170.7–173.0° together), the channel side $\Gamma_{ch}$
  (crank-side pressure) and the chamber sides $\Gamma_m$ (that piece's chamber), the same mapping the
  pieces' face strips use. `groove_arc_gas_load` integrates it exactly. `true_gas_load` /
  `_prescribe_gas` take `recess_pressure_pa` and `land_mode` with no default: the 9-DOF model
  passes `"film"` (land carried by the film reaction, plus its $R_gH-R_pH_f$ closure share), the
  contact models and the stand-alone rotor models (`journal`, `contact`) pass `"linear"`. The old
  rule is gone; `SwingBush.occupies` is documented as volume-only.
- **Checks** (`scripts/groove_gas_validate.py`, `results/groove_gas_fix/validation.json`): G1
  closed system, contact model, 8e-13 N; G2 9-DOF rotor 1.8e-4 N at a gas-grid node (pieces
  1.6 mN = film quadrature, falls with $n_\beta$; the old double count would leave 28 N); G3
  partition exact; G4 groove moment 4.93 N·m and off-land force 966 N match the offline
  4.9 N·m / 960 N, the off-land moment is 0.45 N·m against the ≤ 0.2 criterion (the piece face
  clips one land's channel end by up to 2.2° when the rotor swings, which the offline estimate
  did not); G5 mirror 9e-14. Live 9-DOF land vs prescribed-pose land: ≤ 0.042°, ≤ 0.49 N.
- **Size** (Pressure condition 2, 3600 rpm, compression range 180–350°): groove-arc moment
  10.7 → 4.5 N·m (contact models) / −0.1 N·m (9-DOF, film carries the land); rotor gas moment
  peak 15.5 → 3.8 N·m (9-DOF). The linear land also carries the 7.4 MPa trapped-pocket pressure
  within ±10° of seal-over (±19.8 N·m there).
- Tests: `tests/test_groove_arc_gas.py` (new); callers in tests updated for the required
  arguments; `test_true_force_is_below_the_circular_closed_form` →
  `..._is_the_circular_form_plus_the_recess_groove` (the crank-side groove bottom now lifts the
  true load above the OD-disc form in delivery: 1074 vs 1070 N at 235°, before 793 N);
  `test_seal_radial_balance_and_attribution` no longer asserts the mean radial bush reaction is
  inward (it is now +0.84 N: the land pressure reaches the rotor inside that term).
  `test_orbit_is_periodic` and `test_the_gas_boundary_needs_the_contact_to_carry_it` now pass.
- Results before 2026-11-26 carry this error. Re-run: `results/bush6_contact` (old in
  `_archive_pre_groove_fix/`). Not re-run: `results/clearance_study`, `jet_direction`,
  `film_mass_error`, `oil_pocket*`, `inertia_map_q`, `fluctuation_diag`,
  `roller_moment_balance`, `oil_temperature_sensitivity`, `seal_sign_fix`,
  `roller_poiseuille_fix`, `mass_cm_update` (7.1). Comparison: `results/groove_gas_fix/`.

### Changed — contact-model seal normal force N_c = 0 (2026-11-26, user decision)

- `bush_contact6`: the seal normal force (slide $F_\mathrm{seal}$) is `Bush6Config.seal_normal_n`
  = 0 instead of $m_r\omega^2 e$. With $O_b = O_c$ prescribed it is statically indeterminate; the
  centrifugal load goes to the journal reaction (standard rolling-piston assumption: Yanagisawa
  et al., Purdue ICEC, 1982; Kim et al., Int. J. Refrig., 2025). Seal friction follows to 0.
  Upper-bound sensitivity case `M1-A_Nc_upper` (172.5 N). The 9-DOF model is unchanged.

### Changed — per-pair contact moduli from materials (2026-11-26)

- `mochi.contact`: `gt_reduced_modulus_pa`, `hertz_reduced_modulus_pa`; E′ curved (SKH51–SKD11)
  114.2 GPa, flat (SKH51–STS 440C) 110.7 GPa, seal (SKD11–STS 440C, Hertz) 223.7 GPa;
  `BUSH_CURVED_ASPERITY`, `BUSH_FLAT_ASPERITY`; `SEAL_PALMGREN_COEFF` = 3.96e-5 (Palmgren
  coefficient scaled by the E′ ratio). Generic steel values (115 GPa, 3.84e-5, 230.8 GPa) kept
  for `reference.py`.
- 9-DOF: `asperity_params` (curved) and new `flat_asperity_params` (sensitivity overrides only);
  seal force with `SEAL_PALMGREN_COEFF`. Contact model: `Bush6Config.asperity_curved/_flat`,
  `pressure_law(h, face)`. Stand-alone seal model: Palmgren and EHL use the pair values.
- New `tests/test_contact_moduli.py`. Before/after: `results/mass_cm_update/compare_moduli.csv`.

### Fixed — the rotor groove's share of the curved-film Poiseuille shear (2026-11-26)

- The rotor groove took the curved film's force on the piece with the opposite sign in full,
  shear included. That is right for the pressure, the Couette shear and the asperity contact,
  but not for the Poiseuille shear $-\tfrac{h}{2}\,\partial p/\partial x$, which drags both
  walls the same way (the end gas pushing on the film supplies the difference). The groove now
  takes $-(\mathbf F_c - \mathbf F_P) + \mathbf F_P$, force and moment
  (`src/mochi/dynamics.py`); `ArcFilmForce` reports the Poiseuille part
  (`poiseuille_force_x_n`, `poiseuille_force_y_n`, `poiseuille_moment_nm`).
- Size: about $h\,\Delta p\,H \approx 2$ N per piece at a 30 µm land. Before/after 9-DOF runs
  (SEER A, Pressure condition 2, 3600 rpm, δ = 0, grids 162/242;
  `results/roller_poiseuille_fix/`): minimum separations change ≤ 0.03 µm,
  $\delta\varphi_r$ ≤ 0.001 mrad, $\varepsilon_j$ < 0.0001, seal load < 1 %, bush loss ≤ 0.2 %.
  The force grows with the mean gap, so it matters more in the dug-bush cases.
- New test in `tests/test_poiseuille_shear.py`; PHYSICS §4.14 updated. Physics fingerprint
  changes (`58d7b5530c42`).

### Changed — rotor CM offset from CAD (2026-11-26)

- The roller centre of mass is now the CAD value, 0.074 mm from the bore centre $O_b$
  (`ROTOR_CM_OFFSET_N_M = -0.074e-3`, `ROTOR_CM_OFFSET_TAU_M = 0.0` in `mochi.dynamics`).
  It replaces the simplified-section integral (−2.13 mm along $\hat n$), which lacks the
  crank-side-channel steps and lightening of the real part. CAD gives no direction, so $-\hat n$
  (the direction of the section estimate) is assumed. No switch: the 9-DOF model
  (`integrate_rotor_bush_orbit`) and the contact model (`bush_contact6`) both use the
  constants. `rotor_centre_of_mass_offset_m` stays as a geometry check only.
- `mochi.journal.CRANK_CM_RADIUS_M = 0.925e-3` (CAD crank CM from the axis) is recorded but
  not used by any model.
- Expected effect at 3600 rpm (PHYSICS §4.8): rotor moment coupling 0.37 → 0.013 N·m,
  translational coupling $m_r\alpha r$ 15 → 0.5 N, $m_r\dot\varphi^2 r$ 2.7 → 0.09 N.
- Before/after 9-DOF runs (SEER A, Pressure condition 2, 3600 rpm, δ = 0, grids 162/242,
  production; `results/mass_cm_update/`): minimum separations change ≤ 0.14 µm,
  $\varepsilon_j$ ≤ 0.0004, $\delta\varphi_r$ ≤ 0.004 mrad (0.5 % of its peak, 3.6 % of its
  half range at SEER A), bush loss −2.1 % / +0.8 %, journal loss < 0.02 %. The seal load
  moves most: SEER A mean 13.9 → 12.1 N, peak 106 → 97 N.
- Tests: `test_mass_properties.py` (CAD rotor offset, piece CM 5.635 mm, 9-DOF wiring) and
  `test_bush6_contact.py` (contact-model wiring). PHYSICS §4.8, §4.14 and `docs/notation.md`
  §6 updated. The physics fingerprint changes, so cached results are recomputed on next use.

### Changed — material-based default masses and inertia (2026-11-26)

- Materials confirmed by the user: roller SKD11 (7700 kg/m³), swing bush SKH51 (8130 kg/m³).
  The CAD mass/inertia values were taken at the CAD default steel density (7850 kg/m³) and
  are now rescaled by the density ratio only (no surface integral; PHYSICS §4.8):
  $m_r$ 0.275 → 0.2697 kg, $I_r$ 2.11e-4 → 2.070e-4 kg·m², $m_p$ 6.341 → 6.567 g
  ($I_p$ follows, ≈ 2.8e-7 kg·m²).
- `src/mochi/journal.py`: `CAD_DEFAULT_DENSITY_KG_M3`, `ROTOR_MATERIAL_DENSITY_KG_M3`,
  `ROTOR_CAD_MASS_KG`; `ROTOR_MASS_KG` is now derived. `src/mochi/dynamics.py`:
  `ROTOR_DENSITY_KG_M3` 7200 → 7700, `BUSH_DENSITY_KG_M3` 7850 → 8130,
  `ROTOR_CAD_POLAR_INERTIA_KG_M2`, `BUSH_PIECE_CAD_MASS_KG`; the defaults are derived from them.
- `scripts/bush6_validate.py` V4 uses `BUSH_PIECE_MASS_KG` instead of a hard-coded 6.341 g.
  `tests/test_mass_properties.py`: cast-iron test renamed for SKD11 (same bounds).
- PHYSICS §4.8 rewritten; §4.13, §4.14 and `docs/notation.md` §6 values updated.
- Effect at 3600 rpm: $m_r e\omega^2$ 175.9 → 172.5 N, piece inertial load 4.06 → 4.20 N.
  The physics fingerprint changes, so cached orbits are recomputed on the next run. Results
  before this date (clearance study, `results/bush6_contact/`) and the `field_kit/lib` copy
  keep the unscaled CAD values.

### Fixed — rotor–cylinder seal friction sign in the 9-DOF model (2026-11-23)

- `src/mochi/dynamics.py`: the seal friction on the rotor was $+\mu N_c\,\mathrm{sgn}(v)\hat t$
  (it pushed the rotor along its slide and did positive work at every crank angle); now
  $-\mu N_c\,\mathrm{sgn}(v)\hat t$, $M_{seal} = -R_r\mu N_c\,\mathrm{sgn}(v)$, as PHYSICS §4.14
  always stated. Found during the 6-DOF study (§4.16); fixed at the user's request.
- Effect at 3600 rpm (SEER A, PC2; `scripts/seal_sign_fix_run.py`, `seal_sign_fix_compare.py`,
  `results/seal_sign_fix/`): small, because the coupled seal load is small at this speed —
  $\delta\varphi_r$ ≤ 0.009 mrad, flat gaps ≤ 0.01 µm, PC2 suction curved gap ≤ 0.16 µm,
  classification agreement ≥ 99.3 %. Earlier cached results (clearance study, speed sweep,
  `results/bush6_contact/`) and the `field_kit/lib` copy keep the old sign.

### Added — film-less 6-DOF bush contact model (simplification study, 2026-11-22)

- `src/mochi/bush_contact6.py` (spec `docs/BUSH_6DOF_CONTACT_MODEL_SPEC.md`, PHYSICS §4.16):
  the two bush pieces as rigid bodies on Greenwood–Tripp point contacts, no 1D Reynolds
  film; linear gas on the former film segments; rotor models M0 / M1 / M2; quasi-static (A)
  and BDF dynamics (B) with Hunt–Crossley contact damping. Existing solver code untouched.
- `scripts/bush6_reference_9dof.py`: the δ = 0 clearance-study cases re-run with a film probe
  (output identical to the cached orbits) to get the 9-DOF pressure and gap fields.
- `scripts/bush6_contact.py` (cases, `validate`), `scripts/bush6_validate.py` (V1–V8),
  `scripts/bush6_compare.py` (9-DOF and PC2-experiment comparison, figures, gap fields),
  `scripts/bush6_gap_gif.py`, `scripts/bush6_fbd_figs.py`; `tests/test_bush6_contact.py`.
- `docs/notation.md` §5b. Results in `results/bush6_contact/` (report `report.md`).
- Found, not changed: the §4.14 seal friction pushes the rotor along its slide (sign), see
  PHYSICS §4.16.

### Added — merged jet-study deck; plate depth relabelled delta in figures (2026-11-12)

- `docs/ppts/R22_jet_study_merged.pptx` (user request, plan §5): 23 main + 30 appendix slides.
  It joins the oil-pocket and clearance decks and adds new slides on the 2026-11-10 results.
  Copied slides keep their hand-edited bodies, with links and cross-references renumbered.
  Build files are in `docs/ppts/R22_jet_study_merged_build/` (spec → lab builder → body
  transplant → text fixes).
- `scripts/merged_deck_figures.py` → `results/merged_deck/`: four new figures with `.dat` files.
  - Discharge curved-film chamber-end flow split at the true crank angle.
  - R_c against delta.
  - Direction-trust shares in the jet windows, two figures.
- Figure labels now say $\delta$ instead of $\Delta_p$ in `analyse_clearance_study.py`,
  `make_clearance_deck.grid_figures` and `fluctuation_analysis._trend`. The figures were
  regenerated and their data are unchanged. The old clearance deck's embedded images are untouched.

### Added — oil-pocket compressibility with film leak; film mass-error map (2026-11-10)

- `scripts/oil_pocket_compress.py` (`docs/OIL_POCKET_COMPRESSIBILITY_CHECK_SPEC.md`, plan 4.2):
  A2 pocket model plus the curved-film crank-end leak from the stored diagnosis runs, both
  conditions, delta 0 / 50 / 80 / 100 um, 72 ODE integrations; 80 um frames replayed through
  `inertia_map_q.replay_run` (no integration). Output `results/oil_pocket_compress/`.
- `scripts/film_mass_error.py` (plan 4.1): stored states replayed once through the solver, end
  flows split into pressure / shear / squeeze / cavitation parts, film error E per crank angle,
  trust maps, JFO list. Finding: on the curved films the stored `_mass_error` is dominated by a
  bookkeeping mismatch (face-midpoint h^3 against the trapezoid h^-3 conductance of
  `poiseuille_bias_pressure`), not by the Gumbel clamp; the clamp part is reported separately.
  Output `results/film_mass_error/`.
- `docs/notation.md` §4c: symbols of the two studies. No solver code changed.

### Added — deck on the Daikin-type swing (Tanaka rig) model (2026-10-13)

- `scripts/make_daikin_model_deck.py` (user request) → `docs/decks/daikin_swing_model.pptx`
  (10 slides, lab template, MathType equations): the `mochi.reference` machine behind the main
  deck's p.27 comparison — geometry, sourced dimensions (T02 Table 3, J08 Fig.2, J08 standard
  case), estimated / fitted / derived values, kinematics, the polytropic chamber-pressure model
  (discharge from $\theta\approx221^\circ$), chamber pressure at 45° steps, blade and roller gas
  loads, and the six fixes between the 2026-08-14 harness (p.27 figure) and `BEST_FIT`.
- Figures `results/reference_rig/{geometry,kinematics,pressure,loads}/`; data
  `results/data/reference_rig/{kinematics,chamber_pressure,gas_load}.dat`.
- `docs/notation.md` §9: symbols for the reference machine (blade width $w_b$, since T02's $a$
  clashes with the pivot distance).

### Changed — deck: clearance GIFs at 3600 / 5400 / 7200 rpm, old p.22 removed (2026-10-13)

- `resulting_file_hand_editting.pptx` (user request): old p.22 (outlet-bush minimum clearance
  and eccentricity plots) deleted; three copies of the 1800 rpm clearance slide (now p.22) added
  as pp.23–25 for 3600, 5400 and 7200 rpm, same layout (bush position + four film profiles).
  Page references that moved were updated (p.35 "22쪽", p.50 "p.32", p.54 "32쪽").
- `docs/decks/swing_bush_work/figs/make_deck_figs_rpm.py`: integrates the production orbit at
  each speed with a `film_probe` (route of `scripts/export_cavitation_study.py`, production
  floor only), physics `64f5a1a39759`; writes `results/cache/speed_sweep_films/orbit_<rpm>rpm.npz`,
  `results/data/speed_sweep/film_profile/<kind>_<side>_<rpm>rpm.dat` and `figs/v6_rpm/<rpm>/`.
  The cached `results/cache/speed_sweep` orbits (bench, field kit) are untouched.
- Second pass (user request): p.22 (1800 rpm) GIFs replaced by the current-code run, so pp.22–25
  share physics `64f5a1a39759`; curved-film axis labelled $\beta$ (the slides define it as
  $\beta_\mathrm{bush}$); each speed keeps its own axis range. p.26 work/power figures and table
  rebuilt from the same orbits (job `p26` → `results/stage5/speed_sweep_current/`,
  `results/data/stage5/speed_sweep_current/`): OUT curved minimum separation −0.23 to −0.24 µm,
  flat 0.87–0.99 µm, $\Lambda<1$ contact 10–220° (1800) to 16–242° (7200), OUT eccentricity
  27–65 µm (1800) to 11–71 µm (7200); loss per cycle 2.2 / 2.2 / 2.7 / 3.4 J. p.44: contact
  interval 24–170° and $h_c$ minimum −0.23 µm with the reference now "26페이지".
- p.18 flow chart (user request): the Newton diamond now holds SciPy BDF's convergence test
  $\rho\,\lVert\Delta\mathbf{s}^{(m)}\rVert/(1-\rho)<\mathrm{tol}_N$ (MathType); a bottom-left
  "뉴턴 수렴 판정" block defines $\mathbf{d}=\mathbf{s}^{(m)}_{n+1}-\mathbf{s}^*_{n+1}$,
  $\rho=\lVert\Delta\mathbf{s}^{(m)}\rVert/\lVert\Delta\mathbf{s}^{(m-1)}\rVert$, the scaled RMS norm
  and $\mathrm{tol}_N\approx0.003$ ($\sqrt{r_\mathrm{tol}}$, $r_\mathrm{tol}=10^{-5}$).
- p.27 (user request): three limit bullets under the existing text, no heading — curved
  eccentricity ratio $\varepsilon=e/c$ reaches the 0.99 ceiling (approach / tilt ceilings never
  bind); Tanaka et al. (2002) model the bush–cylinder arc as mixed lubrication and report no arc
  $\varepsilon$; their measured contact is on the suction bush's lower edge against the blade
  (flat), 280°–10°.

### Added — crank angle from the roller geometry, field kit, deck review (2026-10-13)

- **Encoder-free crank angle** (`bench/pipeline/crank.py`, user request). Silhouette of the dark
  open space beside the roller vs the CAD at candidate angles (glare-saturated pixels left out,
  a robust line through the frames rejects fooled frames) seeds the tracker (RMS 1.2°); the
  final angle is the direction of the measured roller centre about the centre of its own track
  (`frame`), or a constant-speed line through all frames (`constant`). Frame 0 is registered at
  the model state of that angle and the registration's angle and scale are re-solved from the
  roller track without re-tracking ($D_k\circ\mathrm{reg}$). Bench, 1800 rpm orbit, 72 frames,
  4 seeds averaged, same chain with the encoder angle in brackets: crank angle RMS 0.028°
  (`frame`) / 0.016° (`constant`); scale error +0.12–0.14 % (+0.06 %), so $y_s, y_d, e_{cy}$
  RMS 6.8–7.1 µm (3.3–3.6), $\delta\varphi_r$ 59 µrad (17), $x_s, x_d$ 0.12–0.20 µm (0.10–0.11),
  four minimum clearances 0.16–0.41 µm (0.14–1.97). With a 0.5° once-per-revolution speed
  ripple `constant` fails ($e_{cx}$ 36 µm, $\delta\varphi_r$ 1460 µrad), `frame` holds — the
  default. `frame` reports the orbit-tangent part of $e_c$ as zero. Not in the deck (user).
  `scripts/run_crank_bench.py`, `scripts/crank_bench_report.py`, `results/bench/crank/`,
  `results/data/bench/crank_*.dat`.
- **Shared post-processing** `bench/pipeline/analyse.py`: the bench (`bench/sequence.py`) and the
  field kit call the same function. The encoder path through it differs from the cached
  2026-10-12 orbit sweep by < 1 µm on the pieces (rotor identical) — code drift since then, not
  the refactor (checked: the tracker's frame freeing changes nothing).
- **Field kit** `field_kit/` (user request, for the test trip): `run_analysis.bat` turns a BMP
  folder into crank angle, 9 DOF and four clearances (`.csv` + Tecplot `.dat`), `self_test.bat`
  on a bundled synthetic revolution (crank 0.036°, OK), `install_requirements.bat`,
  `settings.json`, README in Korean. `lib/` is a copy of `bench/`, `src/mochi/` and the orbit
  `.npz`, built by `scripts/build_field_kit.py`; `tests/test_field_kit_sync.py` fails when the
  repository code differs from the copy (line endings ignored), so a pipeline change such as a
  glare fix cannot reach the bench without reaching the kit.
- **Deck** (`resulting_file_hand_editting.pptx`, user request; backup in the scratchpad):
  p.18 BDF step as a PISO-style loop around the force evaluation (predict, evaluate, Newton,
  converged?, $E\le1$?, accept); p.19 stiffness in plain words and one step of the compressor
  equation per eigenmode at $\Delta t$ = 10 µs (`scripts/bdf_one_step_amplification.py`:
  fastest mode Euler ×6.5×10⁴, RK4 ×7.3×10¹⁷, BDF1 ×1.5×10⁻⁵; slowest mode 0.99978 for all);
  p.30 post-processing as seven steps in words; p.32 one table of 9 DOF + four clearances,
  phase-averaged result only, no $K$; new p.33 model vs measured film profiles (GIFs,
  `docs/decks/swing_bush_work/figs/make_deck_figs_v5.py`); new appendix E(5) with the p.30
  equations (the old symbol table said $w_i$ = ZNCC; the fit is unweighted on the kept patches);
  history row v2.1. `bench/pipeline/gap.py` gains `profiles`.

### Changed — deck p.45 (appendix B(6)) wall shear as implemented (2026-10-13)

- `resulting_file_hand_editting.pptx` p.45 (user request): $\tau_f=-\mu U/h_f-(h_f/2)\,\mathrm dp/\mathrm ds$,
  one $\tau_c=\mu(\dot\varphi-\dot\varphi_k)R_p/h_c-(h_c/2R_p)\,\mathrm dp/\mathrm d\beta$ for both
  pieces (the slide had opposite Couette signs per piece), $F_{t,f}=H\!\int(\tau_f-\mu_b\,
  \mathrm{sgn}(U)p_\mathrm{asp})\mathrm ds$ (was a double minus), $M_{t,c}$ with
  $\mathrm{sgn}(\dot\varphi-\dot\varphi_k)$; per-piece $\bar u_f$, $\Omega_c$ and $M_{t,f}=\pm d_fF_{t,f}$.
  Bullet 3: the Poiseuille half has one sign on both walls, the Couette half flips. Backup in
  the session scratchpad. `scripts/mathtype_ole.py`: temp folder without the owner-only ACL
  that `tempfile.mkdtemp` sets since Python 3.12.4 (Word could not save into it).

### Added — oil-viscosity sensitivity of the 1800 rpm orbit (2026-10-12)

- $\mu$ = 3, 5, 10, 15 mPa·s via `LUBRICANT_VISCOSITY_PA_S` (bush films and crank-pin journal
  together), production orbit with the pad-frame wedge fix below. Runs in
  `results/cache/viscosity_sweep/`, report `scripts/viscosity_sweep_report.py` →
  `results/viscosity_sweep/{summary.txt,figs/}`, `results/data/viscosity_sweep/{summary,cycle}.dat`.
- 15 → 3 mPa·s: bush loss 49.7 → 63.4 W (flat boundary 37.7 → 46.8 W, curved boundary
  6.9 → 13.9 W), journal loss 19.7 → 4.8 W, so bush + journal 69.4 → 68.2 W; mean flat asperity
  load 696 → 860 N; min flat film 0.91 → 0.81 µm; peak $\varepsilon_j$ 0.50 → 0.80; peak
  $\lvert\varphi_d\rvert$ 34 → 53 µrad. The 0.010 Pa·s default is still unsourced (HANDOFF A).

### Fixed — flat-film wedge written in the pad frame with the pad moving (2026-10-12)

- `flat_slider_film` builds $h(s)$ on the pad, so its wedge term $\bar u\,\mathrm{d}h/\mathrm{d}s$
  needs the wall speed **past the pad**. Production passed the piece's own $\dot y_k$ (pad
  moving, vane fixed) where the classic slider expects the runner speed, so the wedge sign was
  reversed. New keyword `pad_moves=True` (used by `dynamics._flat_film_on_piece`) applies
  $\bar u=-\dot y_k/2$; the default keeps the runner convention used by `mochi.reference`
  and the fixed-incline tests. Squeeze and Couette shear are unchanged. PHYSICS.md 4.11.
- A-B, production orbit 1800 rpm (4 rev): bush loss 51.29 → 51.19 W, mean flat asperity load
  740 → 721 N, min flat film 0.864 → 0.866 µm, peak piece attitude IN 30 → 19 µrad,
  OUT 35 → 41 µrad, peak OUT curved film 18.0 → 15.1 µm. The flat film is mostly in mixed
  lubrication, so the wedge is a small part of its load.
- Six tests already failed before this change and still do (`test_reference_harness` ×2,
  `test_rotor_cylinder` ×3, `test_seal_contact_is_engaged_and_physical`); none is caused by it.
- Open: `mochi.reference` passes blade − piece speed, right for its wedge, but its film shear
  and boundary friction treat the same number as the piece's speed. Not changed.
- Checked, no change in numbers: (i) the journal entrainment uses the prescribed
  $\mathrm d\varphi/\mathrm d\theta$ and omits $\delta\dot\varphi_r$, at most 0.42 % of
  $\lvert\Omega\rvert$ (0.04 % RMS, peak at the seal-over edge); (ii) the Poiseuille half of the
  wall shear is $-(h/2)\,\mathrm dp/\mathrm dx$ on either wall, as both films compute; the
  comments claiming it flips with the moving wall were wrong and are corrected. The flat
  `shear_force_n` is the force on the moving wall, i.e. the runner's under `pad_moves=False`.

### Added — 9-DOF sensitivity of the 1800 rpm orbit to imaging conditions (2026-10-12)

- `bench.evaluate.orbit_case` / `ORBIT_SWEEPS`, runner `scripts/run_orbit_sweep.py`, table
  `python -m bench.orbit_sweep_report` → `results/bench/orbit_sweep.txt`,
  `results/data/bench/orbit_sweep_<var>.dat`. One condition at a time on the production orbit
  (72 frames, 5°, $K = 1$, bodies equally bright), replacing the $C_\mathrm{meas}$ contact sweeps
  as the deck's sensitivity measure (user: $C_\mathrm{meas}$ dropped from the deck).
- Base, 4 noise seeds: flat-film RMS 0.55–1.24 µm, curved 1.79–2.03 µm (worse of the two pieces).
  Tracking lost: glare ≥ 10 % of the window (the discharge piece crosses the saturated disc),
  PSF σ 3 px (flat 20 µm), 128 px patches (no patch fits), ROI 512 rows (suction piece 31/71
  frames), 13 µm/px with 1024 rows (rotor 16 frames). Degraded (2–4×): PSF 2 px, contrast 0.06,
  one-directional lay ±15°, oil fringes on 3 suction patches. Insensitive: shading, patch count,
  blur ≤ 30 µs, re-anchor angle.
- Deck p.28/p.30 were computed on the pre-2026-10-10 orbit ($e_{cx}$ 1.40 µm); now redone on the
  current orbit: `baseline_uniform` rerun, `orbit_accuracy.json` ($K = 4$) assembled from the four
  base seeds (same view, camera, sensor, settings, seeds 1–4), 3×3 figure regenerated
  (`make_deck_gifs_v4.py orbit9`, labels $e_{cx}$, $e_{cy}$). Old caches in
  `results/bench/cache/pre_orbit_2026-10-10/`. $K = 1 \to 4$: $\delta\varphi_r$ 62 → 16 µrad,
  $\varphi_s$ 89 → 43 µrad, $\varphi_d$ 164 → 51 µrad; $y_s$, $y_d$, $e_{cy}$ keep a −3 µm bias
  (scale +0.066 % × 9 mm travel). Bush-width edge scale 61/72 frames, −0.65 %.
- Deck `resulting_file_hand_editting.pptx` (user asked to edit it directly): pp.31/47 tables
  rewritten from this sweep; $C_\mathrm{meas}$/$C_\mathrm{true}$/CMM removed from pp.26, 28, 29,
  33, 46, 49.

### Changed

- **Point and eccentricity symbols** (2026-10-12, user; `docs/notation.md` and all `docs/*.md`, `PHYSICS.md`, comments, docstrings and figure labels). Four symbols are renamed:
  - roller hole centre $O_g \to O_h$;
  - crank pin centre $O_j \to O_c$;
  - roller bore eccentricity $\mathbf{e}_j \to \mathbf{e}_c = O_b - O_c$;
  - curved-film eccentricity $\mathbf{e}_c \to \mathbf{e}_h = O_p - O_h$.

  The subscript names the reference point. Journal-bearing symbols ($c_j$, $R_j$, $\varepsilon_j$, $\chi_j$, $\mathbf{F}_j$) and $\ell_g$ keep their names. Code identifiers, result fields and `.dat` columns are unchanged (`groove`, `pin`, `e_jx`, `ecc_x`). Not yet renamed: the decks, the deck-generator scripts (`make_*_deck.py`, `apply_review_v*.py`, `make_bdf_stiffness_slide.py`, `docs/decks/swing_bush_work/figs/*.py`), the earlier entries in this file, and `archive/`.

### Added

- **BDF rtol convergence of the production orbit** (2026-10-11, user; `scripts/rtol_convergence.py`, `results/integrator_rtol/`). The piece heights $y_{p,k}$ are integrated as absolute world coordinates (20–30 mm), so the error scale $\mathrm{atol}+\mathrm{rtol}\,|y|$ is about $3\times10^{-7}$ m on them at rtol $10^{-5}$, against the intended $10^{-10}$ m. At 1800 rpm, rtol $10^{-5}$ vs $10^{-8}$ gives the following differences. $y_{p,d}$ differs by up to 1.06 µm and the curved film by up to 0.71 µm. Curved friction is 11.16 W against 9.85 W (+13 %), and bush friction 51.29 W against 50.00 W. The rotor, $x_{p,k}$ and the flat film differ by under 10 nm. Results converge at rtol $10^{-7}$: curved friction is within 0.2 % of the $10^{-8}$ value, and the run uses fewer f evaluations than at $10^{-5}$. Model and production settings are unchanged; this is a measurement only.
- **Stiffness evidence and a BDF slide** (2026-10-11, user; `scripts/bdf_stiffness_compressor.py`, `make_bdf_stiffness_figures.py`, `make_bdf_stiffness_slide.py`, `results/integrator_stiffness/`). Byrne & Hindmarsh (1975) eq. 1.4 test problem: at fixed $\Delta t$ = 3 ms explicit Euler/RK4 diverge, BDF1/2 hold $10^{-4}$/$10^{-5}$; adaptive at rtol $10^{-6}$ RK45 needs 21 188 $f$ evaluations vs BDF 414. Compressor (production orbit, 1800 rpm, the production RHS captured from the BDF call): finite-difference Jacobian at a state on the converged revolution gives $\max|\mathrm{Re}\,\lambda| = 6.5\times10^{9}$ 1/s, slowest stable mode 21.9 1/s, stiffness ratio $3\times10^{8}$; one positive eigenvalue $+9.0\times10^{3}$ 1/s (local, not followed up). From the same state explicit RK45 runs at a mean $\Delta t$ = 0.512 ns against the predicted Dormand–Prince limit $3.31/\max|\lambda|$ = 0.511 ns (6 001 evaluations reach 0.44 µs); BDF covers 200 µs in 867. New p.18 in a copy of the hand-edited deck, `docs/decks/resulting_file_hand_editting_p18_bdf.pptx` (the user's file is not written). Notation: $S$, $a_j$, $\mathbf{G}$, $E$.
- **Bush films: wedge source as a difference of face films** (2026-10-10, user; `films.py` `arc_film_force`, `flat_slider_film`, `docs/discretization.md` §2.2). Finite-volume cell integral: the wedge $\bar u\,\partial h/\partial x$ now enters as $\bar u\,(h_{i+1/2} - h_{i-1/2})$ with the face films from the analytic gap (floored like the nodes), so the Couette fluxes telescope; the squeeze $\partial h/\partial t$ stays at the node (midpoint rule). Before, the wedge was the analytic $\partial h/\partial\beta$ at the node. Single-state difference: $\le 10^{-5}$ in the curved force, also at 50–500 nm minimum film; identical on the flat pad while open ($h$ linear). Orbit A-B (backup `results/pre_wedge_face_fix_2026-10-10/`): total loss 1800 rpm 65.08 -> 64.91 W, 7200 rpm 393.64 -> 392.55 W; the shift is almost all curved boundary friction (8.995 -> 8.844 W, 39.04 -> 37.96 W) following piece $y$ differences of 0.4–0.7 um, which is integrator-tolerance level on that axis (rtol on a 28 mm absolute coordinate), not the scheme. Flat separations within 3 nm, attitudes within $3\times10^{-5}$ deg. 3600/5400 rpm not rerun.
- **Flat film: the suction piece's wedge sign** (2026-10-10, user). With $s$ along world +y on both pieces and $\varphi_k$ counter-clockwise, the flat gap is $h_f = h_c - \mathrm{side}\,\varphi_k s$ (suction/IN $-$, discharge/OUT $+$), and the film moment $H\int p s\,ds$ maps to the world piece moment with the same factor $-\mathrm{side}$. `dynamics.py` passed $+\varphi_k$ to both pieces and added the moment unmirrored, so the IN wedge and its moment were inverted (OUT was right; `reference.py` already mirrored). Fixed for the film, its tilt rate (squeeze), the wetted-pad shift, the flat asperity contact and its moment, the film probe, the `in/out_flat_moment_nm` channels (now world); the animation inset and `generate_results.py` flat-gap figure follow. A-B (`scripts/compare_flat_tilt_fix.py`, backup `results/pre_flat_tilt_fix_2026-10-10/`, `results/flat_tilt_fix/`, `results/data/flat_tilt_fix/`): IN attitude changes sign (1800 rpm $-0.00083..-0.00019^\circ$ -> $+0.00055..+0.00172^\circ$); OUT unchanged. 1800 rpm: IN flat min sep 0.955 -> 0.893 um, flat loss 42.82 -> 40.14 W, flat asperity load 780 -> 741 N, total 67.80 -> 65.09 W. 7200 rpm: IN flat min sep 1.045 -> 0.957 um, flat loss 99.46 -> 105.77 W, asperity load 359 -> 393 N, total 387.1 -> 393.6 W; seal and journal within 1 %. Test suite: the same 6 pinned failures as after the pi-film fix, no new ones. 3600/5400 rpm caches not rerun.
- **Deck: O_b black, O hollow** (2026-10-06, user): O_b magenta was hard to tell from O_d red-orange. Point fills, slide-6 table, slide-7 key and the GIFs/figures that draw the points (`scripts/recolor_ob_black.py`, `make_deck_gifs_v4.py`); O became a hollow dot with a dashed bore ring so it stays distinct from O_b.
- **Swing-bush deck v2.0** (2026-10-06): applied docs/DRAFT_REVIEW_v4.md in place on the user's Ver 4 (scripts/apply_review_v4.py; figures make_deck_gifs_v4.py): notes and source pointers removed, seal -> 실링, new point palette with coloured circles, true-scale roller/bush GIFs, theta_vo = 226.9 deg, delta_k folded into an instantaneous c_f, h-definition sketch, u-hat / mu_b explained, appendices A(5)-(7), E(4), F. Bench gains `orbit_accuracy` (per-crank-angle 9-DOF error, K = 4): gap-direction DOF 0.1-0.2 um, y and e_j carry a scale bias (+0.036 % x travel), bush attitude below the rotation resolution (43/73 urad vs 10/19 urad true). OLE equations PowerPoint saved now go with their mc:AlternateContent wrapper and VML twin when replaced.
- **Bench: black open space in the uniform-brightness case** (2026-10-06; `bench/render.py` `void_albedo`, `VOID_REACH_MM` = 0.05 mm). Gap points farther than 0.05 mm from every body (chambers, groove chamber-side openings) render black; the micron clearances between bush, roller and vane keep the body brightness, so only the three parts' mutual outlines stay invisible. `baseline_uniform` / `contact_uniform` rerun (old caches in `results/bench/cache/old_v19/`); deck p.29 picture, caption and column updated by `scripts/update_slide29_void.py`.
- **Swing-bush deck v1.9** (2026-10-06): applied docs/DRAFT_REVIEW_v3.md in place on the user's edited resulting_file.pptx (scripts/apply_review_v3.py): black text / white-black boxes, reference format, cylinder wall and ports, six point colours, three kinematics GIFs, chamber/crank side GIF, five film GIFs (h(β), h(s) from .dat), expanded BDF step, uniform-brightness bench view, appendices A(3) contact, A(4) NDF, E(1)–E(3) bench detail.
- **Synthetic-image error bench** (2026-10-05; `bench/`, outputs `results/bench/`,
  `results/data/bench/`; spec `docs/SYNTHETIC_BENCH_SPEC.md`). Truth (production orbit or
  prescribed motions) → render (body-fixed plane-wave textures, pixel-box integral exact via
  sinc, sub-pixel clearances drawn as dark oil lines, occlusion order pieces > vane > rotor >
  housing) → sensor (PSF, assumed shot/read noise, 8-bit, shading, glare, world-fixed oil
  fringes, motion blur) → pipeline meant for the real recordings (model-fitted bush edges for
  scale, rotor-orbit scale from e = 4.500 mm, pose-predicted warped templates + upsampled-DFT
  sub-pixel shifts, Umeyama with ZNCC/residual rejection, the code's 9 DOF, the code's own gap
  definitions, phase averaging) → errors. Simplifications are listed in `results/bench/report.md`
  (CAD-mask segmentation instead of trajectory clustering; frame-0 pose given in pixels).
  `python -m bench.run`, then `python -m bench.report`.

### Changed

- **Deck slides 7, 22** (2026-10-05): slide 7 gains a static body-symbol figure
  (`figs/bodies/`); slide 22's GIF is split into a bush-position animation ($O_g$ true scale,
  $O_s$/$O_d$ offsets and gaps ×40) and the $h$–$\theta$ animation, the static plot removed.

- **Deck equations are MathType objects** (2026-10-05; `scripts/mathtype_ole.py`,
  `scripts/make_swing_bush_deck.py`). Every display equation is built as before (OMML), converted
  to MathML with Office's `OMML2MML.XSL`, turned into an `Equation.DSMT4` object inside Word by
  MathType's own macros over COM, cached under `docs/decks/swing_bush_work/mathtype/`, and placed
  as a double-click-editable OLE object with its WMF preview. Uncached equations are converted
  automatically on build (Word, MathType 7, pywin32 needed); `--omml` builds with Office math only.
  Slide titles 18/19 shortened (badge overlap); appendix A BDF $\alpha_q \to \alpha_k$.

- **Integrator notation, cavitation study re-run, deck v1.7** (2026-10-04; no physics change;
  `docs/notation.md` §2, §7, `results/data/cavitation/`, `docs/decks/swing_bush_work/figs/`).
  - BDF order is now $k$ (integrator slides/sections only) and $q$ is the Newton iteration index,
    replacing the old "$q$ = order" (DRAFT_REVIEW_v2). Added scipy's own symbols: $\nabla^j\mathbf
    s_n$, $\mathbf s^*_{n+1}$, $c$, $\boldsymbol\psi$, $C_k$, $\mathbf w$, $\rho_N$, $\tau_N$,
    $\sigma_s$; and $\boldsymbol\delta_{BC}$ / $\boldsymbol\delta_{BF}$ (curved gap set by
    bush-groove, flat gap by bush-vane — one variable only when $O_g$ is on the vane axis).
  - `export_cavitation_study.py` re-run on the current code (physics `f142e57a7df3`): the 0 MPa
    abs floor is **active** — unclamped, the curved IN film goes negative at 98 of 180 angles
    (worst -487 MPa); README summary rewritten (it still described the retired "connected" rule).
  - Animated deck figures with their frames and generator (`make_deck_gifs.py`), plus
    `results/data/stage5/kinematics_points.dat`, `film_domain.dat` and
    `results/stage5/clearance_vs_theta_1800rpm.png`.

- **Measured vane width** (2026-10-04; `geometry.py` `RotaryGeometry.default`, PHYSICS.md §3
  table, `docs/notation.md`). $w_v$ 8.0 -> 7.998 mm (visualisation compressor, cylinder V#1). The
  flat film at the 20 um reference offset becomes 3.992 + 0.020 - 3.999 = 13 um (was 12); the
  curved minimum stays 28.5 - 20 = 8.5 um. Production orbit at 1800 rpm: bush loss 51.71 ->
  52.47 W. The measured bore and roller diameters (77.012 / 68.002 mm) are **not** adopted: with
  the measured e = 4.500 mm they leave a 5 um roller-cylinder gap, and the chamber module requires
  tangency (`chamber.py:188`). Tests pinning 12 um and 8.0 mm updated.

- **Repository reorganised** (2026-10-04; no physics change).
  - `src/mochi/` is one file per component: `geometry`, `chamber`, `films`, `journal`,
    `contact`, `dynamics`, `reference`, `verification`, `io`, `gui`, `animation`, `cli`
    (module-to-file map in `ARCHITECTURE.md`). Each file keeps the merged modules'
    documentation as section headers. Renamed on the way:
    `bush_gui.main` -> `animation.run_bush_gui`, `window_view.main` ->
    `animation.run_window_view` (now also `python -m mochi window`), `window_view._COLORS` ->
    `_WINDOW_COLORS`, `ocvirk_bearing._MAX_ECCENTRICITY_RATIO` (1 - 1e-9) ->
    `_OCVIRK_MAX_ECCENTRICITY_RATIO` (it collided with `rotor_dynamics`' 0.995); the four
    identical `FULL_TURN_RAD` definitions are one. The console entry point is `mochi.cli:main`.
  - `bearing_load`, `leakage`, `reed_valve` and `thermo_check` are outside the coupled build and
    moved, with their tests, to `archive/legacy_models/` (`mochi_legacy`). `generate_results.py`
    still renders their figures from there.
  - Root clutter moved: A/B comparison and rotor-motion GIF/PNG to `results/ab_comparison/` and
    `results/rotor_motion/`, `orbit_*.npz` caches to `results/cache/` (the window viewer and
    `reconstruct_curved_clearance` defaults follow), reference PDFs to `docs/references/`, the
    three working notes to `docs/`, decks to `docs/decks/`, the lab template to `docs/templates/`.
  - `physics_fingerprint` now hashes whole component files (roots `dynamics`, `chamber`), so its
    value changed (`1497ea75ed9d` -> new) and every cached measurement and `.dat` stamp from
    before this entry reads as stale.

- **Drawing dimensions for the roller groove, bush and crank pin** (2026-10-01; `kinematics.py`,
  `chamber_volume.py`, `journal_bearing.py`, PHYSICS.md section 3.3 and 4.9, `docs/notation.md`).

  | dimension | old | new |
  |---|---|---|
  | groove radius $R_g$ | 8.0 mm | 8.0005 mm (Ø16.001) |
  | piece radius $R_p$ | 7.970 mm | 7.972 mm (Ø15.944) |
  | piece thickness | 3.980 mm | 3.980 mm, so $d_f$ = 3.990 to 3.992 mm |
  | pin radius $r_j$ | 14.2 mm | 14.118 mm (Ø28.236) |
  | pin clearance $c_j$ | 15 um (assumed) | 11 um |
  | bush height | 20.983 mm | unchanged |

  Masses and inertias are deliberately unchanged (not available for the new drawing). The
  20 um reference offset is kept: it cancels from both film gaps, so it only moves the start
  state.

  Production orbit, before against after (`results/data/geometry_update/orbit_before_after.dat`):
  - Bush loss 50.03 to 51.71 W (+3.4 %), almost all flat boundary friction (+1.60 W).
  - Roller-cylinder contact friction 6.91 to 8.51 W, with the mean contact force 266 to 315 N.
  - Peak journal eccentricity 9.00 to 5.26 um ($\varepsilon_j$ 0.60 to 0.48).
  - Minimum films unchanged (flat 0.887 um, IN curved 0.52 um). OUT curved closure 30-178 deg
    becomes 28-178 deg.

  Every result produced before this entry -- including the integrator study below -- used
  the old dimensions.

### Documented

- **Deck: the two open improvements, literature-checked** (2026-10-09, user; `scripts/make_improvement_slides.py` -> `docs/decks/model_improvement_stepped_vane_journal_2d.pptx`, 4 slides: problem / papers / implementation for the stepped-vane flat film and the finite-length journal). Sources read from `docs/references` with printed pages: Hamrock et al. 8.5 (step: pressure and flow continuous, Eq. 8-60), Arghir et al. J. Tribol. 2003 (Reynolds regime when spacing >> film), Jarray et al. 2017 (the file first named Arghir), Childs, Moes & van Leeuwen 1977 (finite-length pi impedance Eqs. 29-33; < 0.1 % only at the equilibrium locus, p. 214), Raimondi & Boyd 1958 I-III, Reason & Narang 1982 (steady only). New `scripts/journal_finite_vs_short.py`: a 2-D Reynolds (Swift-Stieber) journal solver matches Raimondi & Boyd Table 2 to 1.4 % in S at L/D 1 and 1/2 and their L/D interpolation to 0.7 % at L/D 0.744, where Ocvirk over-predicts the load 1.19x (eps 0.1) to 3.76x (eps 0.9) (`results/journal_2d/`, `results/data/journal_2d/*.dat`). `scripts/stepped_vane_domain_figure.py` draws the (s, z) domain (71 % of the wetted length on the ledges at BDC, 36 % mean). The ledge gap is at the crank-side pressure 4.0 MPa (user); PHYSICS.md 3.3 still says 'open to the chamber' and the bush end edges (z = 0, H) are assumed at the crank side too.
- **Deck p.3: quasi-1-D flat-film equations** (2026-10-09, user; `scripts/add_quasi1d_equations_p3.py`, backup `docs/decks/swing_bush_work/baseline/model_improvement_2026-10-09_pre_p3_equations.pptx`). Next to the user's p.3 drawing, five MathType equations: 1-D Reynolds in s on the full-thickness part (p = p_rec at the step, p_ch at the chamber-side opening, z-independent); on the ledges a z-direction short strip at each s, p = p_rec + G(s) z (z - b), G = (6 mu U dh/ds + 12 mu dh/dt) / (2 h^3), with p_rec on both z edges and no s condition; s-diffusion ~ (b / s_step)^2 = 0.09; the flat-film force. Scratchpad check at BDC (steady wedge 1.10 -> 0.90 um): 2-D FV 995 N, quasi-1-D 994 N, 1-D over H +139 %, 1-D with the band at 4 MPa +53 %. Squeeze not yet checked against 2-D. `make_improvement_slides.py` would overwrite the user's p.3 -- do not re-run it on this deck.

- **Deck: polytropic chamber model slide** (2026-10-09, user; `scripts/make_polytropic_slide.py` -> `docs/decks/resulting_file_hand_editting_p11_polytropic.pptx`, one slide in the p.11 format, p.11 untouched). Explains where n = 1.07 comes from (CoolProp 8.0 HEOS R410A isentrope 0.82 -> 3.24 MPa, endpoint exponent 1.0644 saturated, 1.0704 at 5 K, 1.0752 at 10 K superheat, re-run today and matching the hard-coded values), that const = p_suc V_0^n is the saturated R410A vapour sealed at 27.7 deg, and the ideal-gas isentrope -> real-gas exponent k = gamma[-(v/p)(dp/dv)_T] (gamma 1.38, Z 0.83, k 1.10 at suction) -> effective n. Five MathType equations.

- **Journal squeeze/whirl status and attitude notation** (2026-10-09, user; PHYSICS.md §4.8, §4.9, §4.10, §4.13, `journal.py` comments, `docs/notation.md`). §4.8/§4.9 said the squeeze term and inertia were dormant until a "not-yet-built D2 rung"; the dynamic models of §4.13/§4.14 have driven ε̇ and the whirl live all along (`_film_force_on_rotor` from the state ė_j). Also brought §4.9 to the drawing dimensions (c_j 11 µm: quasi-static peak ε 0.57, h_min 4.7 µm, 12.0 -> 13.0 W) and the 2026-10-08 sign convention, noted the L/D = 0.74 over-prediction (1.2–1.9x), and split the journal attitude angle ψ_j (load line to line of centres) from the whirl angle χ_j; "자세각" is reserved for body attitudes. No code behaviour changed. Later the same day: §4.11 long-bearing attitude φ -> ψ; §4.9 Validity now records that the Ocvirk closed form integrates a fixed β ∈ [0, π] (exact only for ε̇ = 0, Ω − χ̇_j > 0; at the production states the force is off by a median +118 % / 41° at 1800 rpm); §4.13 numbers marked stale rather than recomputed, because `integrate_rotor_orbit` still passes +|Ω| and the π-film must be fixed first (open, awaiting the user).

- **Explicit integrators on the same equations** (`docs/explicit_integrator_study_2026-10.md`,
  `scripts/explicit_capture.py`, `scripts/explicit_integrator_study.py`,
  `scripts/make_integrator_figures.py`; Tecplot under `results/data/integrator/`). This asked
  whether BDF's stalls and cost are in the integrator or in the equations.

  **Production.**
  - Fixed-step RK4 is not viable. The flat-film squeeze damps the piece attitude in about 20 ps
    ($\rho \approx 5\times10^{10}$ 1/s at every angle), which needs dt <= 5.3e-11 s, about
    6e8 steps per revolution.
  - Above that limit RK4 does not overflow; it settles on a wrong value.
  - Runge-Kutta-Chebyshev (only f, fixed dt = 2 us) completes the revolution. It converges
    under step halving to <= 3e-4 um, and so shows that **BDF at rtol 1e-5 carries a 5 %
    median, 22 % maximum error in the IN curved film** (15 % in OUT).
  - The cause is rtol acting on the absolute piece coordinate (20-30 mm, i.e. 0.2-0.3 um).
    Minimum films and the flat films are unaffected.
  - BDF at rtol 1e-7 moves onto the RKC solution (IN curved film error 1.6 % max), at 21x the
    cost (1160 s per revolution against 54 s).

  **Rig.** Every method and every start angle stops where the suction piece's seat film closes.
  The BDF trajectory was already inside the seat at about 106°, so the rig problem diverges in
  its equations and no integrator gives a revolution. Against J08, the only valid window is
  90-105°, where the model is 3.4-3.5 um thinner than measured on both edges.

- **The integrator settings were measured instead of assumed** (`docs/discretization.md`
  section 1.2, 1.3, 4.1; `docs/notation.md` section 7). Five things turned out not to be what
  the doc and the 2026-09 numerics decks said.

  `atol` is effectively inactive. With `scale = atol + rtol*|s|` the crossover is at
  `|s| = atol/rtol` -- 1 um for positions, 0.1 for rates -- and over 44 428 rig steps
  **16 of 18 components are rtol-governed**, atol binding only on the two roller eccentricity
  rates. Because the pieces are stored in absolute world coordinates (28 mm), rtol alone fixes
  their effective tolerance at 280 nm, 7.7 % of a 3.6 um film. Tightening or loosening atol
  changes nothing.

  Variable steps are handled by rescaling the difference array (`change_D`), not by variable-step
  coefficients: the gamma/alpha/kappa/error_const tables are the equal-spacing NDF values, and
  the predictor always sits on a notional uniform grid at the current step. The doc described the
  predictor without this.

  **The effective order is 1-3, not 5.** Raising the order needs `q+1` consecutive equal steps;
  the longest such run is 6 in both models, and runs of >= 6 are 0.1 % of rig steps and 1.5 % of
  production's. So the order-5 stability wedge (51.84 deg) barely applies, and the decks' "5-point
  extrapolation / up to order 5" framing is wrong.

  Cost, for the record: one production right-hand side is 0.60 ms, the Jacobian is **57.7 %** of
  right-hand-side work, and `nfev` does **not** count Jacobian columns (`num_jac` goes through
  `_fun`). Parallelising the 18 columns therefore has an Amdahl ceiling of 2.20x, against a 21x
  step-density gap between the two models -- so parallelism, and MPI in particular, is the wrong
  lever. An analytic Jacobian is feasible (implicit differentiation through the tridiagonal solve,
  a 0/1 mask for the Gumbel clamp, and Greenwood-Tripp is C^6 at its cutoff) and is the right one.

- **What the 9-DOF rig model established before it stalled**
  (`docs/reference_bush_validation.md` section 7). It has never completed a revolution: two runs
  stall at theta = 201.87 deg. Recorded so that resuming does not re-derive it.

  The tilt lands inside J08's measured band (0.024-0.028 deg against 0.0167-0.0891 deg) from
  moment balance rather than from a limiter, which was the point of building it. But the piece's
  equilibrium exists only in a **3.6-6 um gap window**: above ~10 um no tilt zeroes the pad
  moment, the pad goes parallel, a parallel pad makes no hydrodynamic pressure, and the 0.160 N m
  gas ramp spins the piece -- with the 3.6569 mm CM offset turning that rotation into translation.
  The discharge piece converges under the same conditions and the suction piece does not; neither
  the asymmetry nor the window width is explained.

  At the stall **all four films sit exactly on the 0.05 um floor** (Lambda = 0.09), where
  Greenwood-Tripp gives dp/dh = -5.4e14 Pa/m. An earlier version of this entry read the
  matching order of the largest Jacobian eigenvalue (2.3e14) as proof of real contact stiffness;
  that is withdrawn (2026-10-01). The Jacobian there has entries of 1.3e26 and condition number
  3.7e26, so it is extremely non-normal and its eigenvalues (including the seven with positive
  real parts) are not evidence. The state is already divergent, with |f| = 3.5e24. Real
  stiffness versus finite-difference artefact is open. The stall is still not a temporal-scheme
  problem, because f itself has diverged.
  The floor cannot simply be deleted: Reynolds loses definiteness for h < 0, and
  Greenwood-Tripp is finite at h = 0 (194 MPa) by design, so contact is not a barrier there.

  Also noted: the 18 states mix two coordinate conventions -- the roller is a deviation from the
  prescribed crank pin, the pieces are absolute world coordinates -- which is what puts rtol on
  28 mm above.

### Fixed

- **Crank-pin journal π-film cut where the pressure changes sign** (2026-10-09, user; `journal.py` `_pi_film_integrals`, `tests/test_pi_film.py`). The Ocvirk closed form integrated the positive pressure over a fixed β ∈ [0, π], right only for pure rotation with a positive wedge; with squeeze or a reversed wedge it was off by a median 180 % / 41° at the 1800 rpm production states (reversed wedge: the radial force pushed the journal outward). The positive half is now β ∈ [π/2 − δ, 3π/2 − δ], δ = atan2(ε(Ω − χ̇), ε̇), integrated in closed form (no grid); it matches `solve_short_bearing_1d` to 1e-6 and the textbook P, Q, S for pure rotation. `integrate_rotor_orbit` (and `contact.py`, through `_prescribe_gas_and_speed`) now pass the entrainment as −|Ω| like the production model. Effect (1800 rpm): seal normal force mean 19.6 → 0 N (the roller no longer touches the cylinder; seal contact returns at 5400/7200 rpm, 31/64 N), journal 14.70 → 13.62 W, total loss 72.6 → 67.8 W; bush gaps within ±0.02 µm, contact span ±4°. Sweep rerun (previous in `results/pre_pifilm_fix_2026-10-08/`), PHYSICS §4.9/§4.12/§4.13 updated, deck copy `docs/decks/resulting_file_hand_editting_pifilm.pptx` p.24–26 (`scripts/apply_pifilm_deck.py`). Six tests that pin the old outcome now fail and are left for the user: the J08 reference fit and score (`test_reference_harness.py` ×2), seal contact engaged at 1800 rpm (`test_rotor_bush_dynamics.py`), and the self-consistent seal orbit (`test_rotor_cylinder.py` ×3).

- **Crank-pin journal spin sense** (2026-10-08; `journal.py`, `dynamics.py`). theta is clockwise, phi counter-clockwise, so the shear speed is omega(1 + dphi/dtheta), the Ocvirk entrainment is passed clockwise (-|Omega|) and the friction torque always drags the rotor clockwise. 1800 rpm: seal normal force mean 315 -> 19.6 N, journal 12.98 -> 14.70 W, bush 52.47 -> 54.01 W, seal 8.50 -> 3.84 W; OUT curved h < 0 span 24-178 -> 26-180 deg. Speed sweep and the four-film export rerun (pre-fix outputs kept in `results/pre_journal_fix_2026-10-04/`); deck p.21-22 figures regenerated in `results/journal_sign/deck_p21_p22/` (numbers: `scripts/compare_journal_sign_deck.py`). The physics fingerprint does not cover `journal.py`, so it did not change.

- **The J08 reference validation was carried by two limiters, not by physics**
  (`mochi.reference_harness`, new). The 2026-08-14 harness lived in a script body, had no
  test, and its best-fit parameters were printed to stdout and lost. Lifting it into the
  package and re-running the sweep reproduced `refs/fit_roller.npy` **exactly**, which
  recovered them (`C_flat = 20 µm, C_seat = 40 µm, L_c = 8.0 mm, c_j = 20 µm`) and showed
  the harness's prediction has not moved since 2026-08-14 -- the only code it shares with
  this machine's model is three leaf solvers.

  What the test then exposed: the tilt limiter `g = clip(gam, ±gmax)` binds at **144 of
  144** samples, with the integrated attitude reaching 0.334 rad against a limit of
  2.2e-3. Outside the clamp `g` does not depend on the attitude state, so the flat film's
  moment has no restoring stiffness and `(h_u - h_l)/2 == (L/2)·gmax(h_0)` holds to 0.06 %
  at every angle on the tracked baseline. The reported attitude -- the quantity J08
  measures -- is an algebraic function of the gap. Worse, `gmax ∝ 0.9 min(h_0, C-h_0)`
  pins the thin edge at 10 % of the centre gap, manufacturing a near-contact state
  (Λ down to 0.85, Greenwood-Tripp peaking at 199 N) that the measurement contradicts.
  And J08's own explanation of both operating trends runs through "the space the bush can
  move in", which is what that formula encodes: the agreement was assumed, not derived.

  Also corrected in `docs/reference_bush_validation.md` §6: the `.dat`'s model columns are
  the §3.2 (blade-free) fit, not §3.1.

- **The bush films carried only half of their wall shear** (`mochi.arc_film`,
  `mochi.slider_film`, `mochi.line_reynolds`). The stress at a film wall is
  `mu U/h -+ (h/2) dp/dx`; only the Couette half existed. That is fine where entrainment
  dominates and wrong where pressure does, and the two films sit on opposite sides of it: the
  flat pad slides along the vane at 0.54 m/s, while the curved piece nearly co-rotates with
  the rotor groove (relative slide 0.17 m/s) on a squeeze-driven film. Which wall the piece is
  sets the sign, and the two films disagree — stationary on the curved face, moving on the
  flat — a convention the Couette term could never have exercised. Pinned by tests, along
  with the energy identity (the moving wall's work == Couette + Poiseuille dissipation).
  Poiseuille dissipation: curved **1.484 W**, flat 0.003 W.

- **The friction power was a different model of the film from the forces**
  (`mochi.rotor_bush_dynamics`). The friction loop re-derived what the solvers had already
  produced, and every re-derivation had drifted from what the equations of motion used:
  viscous loss as `mu u^2/h_min` against the solvers' `integral dx/h`; the flat asperity load
  from an approach missing the wetted-pad shift; the curved asperity load integrated twice.
  The comment above the tangential assembly asserted they shared expressions — true of the
  boundary terms, false of the viscous ones. The loop now reads the one evaluation the EOM
  used, and `rotor_bush_dynamics` no longer names a viscosity at all. Flat viscous loss falls
  1.904 -> 1.634 W (-14.2 %); bush total 55.193 -> **55.752 W** (+1.0 %, inside the 0.6-2.8 %
  trajectory noise floor). The kinematics do not move, and were not expected to.

- **The review deck was comparing a model against itself** (`scripts/make_review_deck.py`).
  It built the solver options itself and relied on the preset for the three physics flags;
  once a preset became a *difference* from `measurement.PRODUCTION`, `"mixed"` was empty by
  construction and both panels fell through to the solver defaults. `generate_results.py` had
  shipped `results/` off the same silent defaults until `a8a4c96`, so this is one mistake
  twice: the configuration was respelt at the call site instead of named. All three scripts
  now pass `**PRODUCTION`.

- **The physics fingerprint's module list was hand-written, and wrong both ways**
  (`mochi.measurement`). It listed `reynolds_1d`, which the orbit never touches, and omitted
  `true_gas_force` (the gas load itself), `rotor_dynamics`, `ports` and `rotor_profile` — so
  editing any of those four changed the physics while every cached measurement went on
  looking current. It is now walked from the imports, rooted at the orbit integrator: 14
  remembered modules become 20 derived ones.

- **Cavitation was skipped whenever a film had gas boundary conditions**
  (`mochi.slider_film`, `mochi.arc_film`). The clamp was switched off on the assumption that
  "high gas pressure floods the film and suppresses cavitation"; evaluating the real state
  showed the total **absolute** pressure reaching **-11.6 MPa** on the diverging half-stroke
  of the reciprocating bush pad — worth -2310 N of spurious suction. Cavitation is a
  constraint on the *total* field, so both solvers now solve the hydrodynamic problem
  unclamped, superpose the Poiseuille gas bias (Reynolds is linear in `p`), and clamp the sum
  at the new `cavitation_pressure_pa` (same gauge as the end pressures, default `0.0` =
  classic Gumbel, so the validated pure-hydrodynamic path is bit-for-bit unchanged). The
  floor now follows one rule across all three films — *a film cannot fall below the lowest
  pressure it is connected to* — which degenerates to the journal's existing `p_cav = ambient`
  (PHYSICS.md 4.10). Bush loss in the 3-option regime falls 91 -> 6 W and, more importantly,
  the flat film finally **thickens with speed** instead of thinning. See
  `docs/bush_film_revision_2026-08.md`.

### Added

- **Every exported `.dat` names the physics that produced it** (`mochi.tecplot`,
  `scripts/check_export_stamps.py`). One `DATASETAUXDATA physics="..."` record, written at the
  single gate every `.dat` passes through. A stale export is otherwise invisible: a figure or
  a Tecplot layout built on a superseded model looks exactly like one built on the current
  one. An absent stamp counts as stale, not current. The checker reports and exits non-zero;
  it does not delete, because regenerating `results/` is minutes of integration.

- **The clearance inset draws the groove only where it has a wall** (`mochi.bush_gui`). The
  groove is open over the chamber-side opening (2 x 48.5 deg) and the crank-side channel (2 x 45 deg), leaving
  two 86.5 deg sealing lands — which is why the curved film and the contact are restricted to
  the land. As a full circle it drew a surface the model does not have, and hid the one motion
  the view exists for: the lands ride the **rotor**, sweeping 19.5 deg past stationary pieces.

- **Cavitation-floor pressure fields as Tecplot data**
  (`scripts/export_cavitation_study.py`, `results/data/cavitation/`). The argument for the
  floor change is a claim about the pressure field, so the field is now exported: three
  treatments (no clamp / Gumbel at 0 gauge / lowest connected pressure) solved at the **same**
  kinematic state, four files (flat and curved, IN and OUT), each with three transient strands
  and SOLUTIONTIME = crank angle. Plotting `p_abs_MPa` shows directly where a state is
  impossible. Over 180 angles x 2 pieces the unclamped flat film reaches **-566 MPa** absolute
  and is negative at 5/360 states, the curved film **-314 MPa** at 30/360 — concentrated in the
  fast
  transient just after TDC, and *not* a thin-film artefact (`h_min` there is 2.94 um against a
  0.2 um solver floor). The 0-gauge floor is shown failing the other way, clipping the ramp
  down to the chamber the film is actually open to.
- **Film solvers can return their solved field** (`flat_slider_film` / `arc_film_force`,
  `return_field=True` -> `position_m`/`beta_rad`, `film_m`, `pressure_pa`), and
  `integrate_rotor_bush_orbit` takes a `film_probe` callback that records the exact solver
  inputs per sampled crank angle. Both default off; together they let an offline study
  re-solve a film through the production code path instead of re-deriving the state.
- **The bush inset now draws the piece attitude** (`mochi.bush_gui.draw_inset`). The flat face
  was drawn at a single x — a parallel gap — so the piece tilt was invisible at any
  magnification, and the arc was rotated by the *true* attitude (~0.055 deg, nothing on the
  page). The face is now a **wedge**, `h(s) = h_c + s*phi_k` in the same convention
  `mochi.slider_film` solves (`s` along the vane, +y outward), with the reported minimum
  reconstructed to the centre gap; the rigid piece turns by the same exaggerated angle so the
  half-moon stays a half-moon. At x60 a 1e-3 rad tilt over the ~11.9 mm pad opens 11.5 um of
  film into 0.69 mm on the page. The flat callout moved to the thin end and now reports
  `phi` alongside the film.
- **Film-model switch and side-by-side comparison in the bush animation**
  (`mochi.bush_gui`, `--film-model {hydro,mixed}` and `--compare-gif`). The animation can
  now be run under either configuration: `hydro` (the long-standing default — pure
  hydrodynamic films with the clearance clamp) or `mixed` (total-field cavitation, the
  groove gas boundary, and Greenwood-Tripp contact). Each GIF carries a banner naming its
  model, and `--compare-gif` puts the two x60 insets next to each other at the same crank
  angle. Rendered to `results/assembly/bush_clearance_cycle{,_mixed,_model_compare}.gif`.
  The point is that the two models differ far more in *motion* than in loss: over one
  revolution the flat film goes from a nearly frozen 1.78-2.05 um to a 0.90-4.93 um swing,
  and the piece attitude from ~1e-5 deg to 0.055 deg (inside Tanaka J08's measured
  0.02-0.085 deg band).
- **Review deck (`scripts/make_review_deck.py`, `docs/bush_film_review_2026-08.pptx`).**
  Builds the 2026-08 bush-film review as figures (`results/deck/`, one plot per file) plus a
  27-slide PowerPoint. `--measure` re-runs both coupled orbits and caches the channels to
  `results/deck/deck_data.npz`, so every friction and kinematics number on the slides is
  measured rather than transcribed; the narrative figures cite
  `docs/bush_film_revision_2026-08.md` and `docs/reference_bush_validation.md`. A seven-slide
  Greenwood-Tripp section derives the model from the single-asperity Hertz contact, tabulates
  the parameters against their sources, and shows the load-sharing coupling into both films.
- **Greenwood-Tripp `F_{5/2}` fit checked against quadrature** (recorded in
  `docs/bush_film_revision_2026-08.md` 5.1). The standard `4.4086e-5 (4-H)^6.804` fit is used
  everywhere but its error is rarely quoted. It is within **4 %** over `Λ = 1.1-1.7` and
  collapses only above `Λ ~ 2.5`, where the asperity pressure is already under 0.05 MPa and
  cannot move a load. (That range was also quoted as "exactly where both bush films run",
  which was true when written and no longer is: closing the piece surface, hanging the land on
  the rotor and replacing the eccentricity guard moved the films to `Λ = -0.21 .. 28.3`, with
  medians from 0.40 (curved OUT) to 2.56 (flat OUT). The films now span boundary to full film
  within one cycle rather than sitting in a narrow mixed band -- see the load-sharing table in
  `docs/bush_film_revision_2026-08.md`.) Also recorded: the derived pressure scale `K E' sqrt(sigma/beta) =
  352 MPa`, and that the sensitivity to `beta` **flips sign** depending on whether `eta` or
  the roughness group `eta*beta*sigma` is held fixed (`beta^1.5`, x22.6, versus `beta^-0.5`,
  -65 %) — which decides what a surface measurement should actually report.
- **Curved-film gas boundary and sealing land** (`mochi.rotor_bush_dynamics`, opt-in with
  `gas_film_boundary`). The bore->chamber drop was imposed on the flat film only, and the arc
  was integrated over the whole piece span. Per PHYSICS.md 3.3 the curved film lives on the
  **86.5 deg sealing land**, whose ends open to the rotor chamber-side opening (the piece's chamber) and to
  the 4.0 MPa crank-side channel; both are now modelled (mirrored between the pieces). The
  resulting +367 N/piece away from the vane largely cancels the flat film's -400 N squeeze.
- **Greenwood-Tripp asperity contact** (`mochi.asperity_contact`) replacing the arbitrary
  `P0 = 50 MPa` exponential scale, driven by measurable surface parameters (sigma, beta, eta,
  E'), and applied to **both** bush films by load sharing instead of the hard eccentricity
  clamp. Adds `curved_asperity` / `asperity_params` toggles for isolation studies.
- **Bush friction diagnostics**: the flat-film loss is split into its boundary
  (asperity-borne, linear in `FLAT_BOUNDARY_COEFF`) and viscous parts, with the cycle-mean
  asperity load, on `RotorBushOrbit` — the split that identified the boundary term as the
  dominant channel and ruled out a `mu_b` calibration.

- **Raw-data export for research post-processing (`mochi.tecplot`,
  `generate_results.py --data`).** The `results/` PNGs are illustration only; the numbers
  behind the coupled-orbit and validation figures are now exported as Tecplot ASCII `.dat`
  under `results/data/` (1-D point zones and 2-D ordered surface zones). Datasets: the
  coupled orbit's per-crank-angle kinematics/films/seal and its 28 per-part force/moment
  channels (`RotorBushOrbit.sample_channels`, newly retained per angle), the three films'
  thickness fields over the whole cycle (crank-angle × position), and the 1-D-Reynolds
  validation curves. Run with `--data` (figures + data) or `--data-only`; the coupled orbit
  is integrated once and shared. See `docs/data_export.md`.
- **Bush clearance / rotor chamber-side opening animation (`mochi.bush_gui`, `mochi bush-gui`).**
  A separate viewer from `mochi.gui`: animates the coupled 9-DOF orbit over one
  revolution with a two-panel figure — a zoomed-out, true-scale main panel showing the
  real rotor contour at the chamber-side opening (`rotor_profile.rotor_contour`, whose groove is part of
  the rotor shape), the fixed vane and the two swing-bush pieces moving; and a x60
  exaggerated inset (the `assembly/bush_clearance` view) with the curved/flat films and the
  `O_g`/`O_p(IN/OUT)` centre offsets. Tk window (matplotlib embedded) with a crank-angle
  slider, play/pause and *Save GIF*; `--gif` renders `bush_clearance_cycle.gif` headless.
  The orbit is computed once (optional `.npz` cache). `mochi.gui` is unchanged.
- **Stage 5 — 9-DOF rotor + two-piece swing-bush multibody dynamics**
  (`mochi.rotor_bush_dynamics`, PHYSICS.md 4.14). The two bush pieces become
  independent bodies coupled to the rotor by the curved (`arc_film`) and flat
  (`slider_film`) oil films; an 18-state stiff BDF integration of deviations about
  the prescribed kinematics. Finding: the rotor gas moment (~22 N*m) is reacted
  against the fixed vane through the bush, driving the curved film near contact at
  peak (~0.4 um). The **dynamic bush-film friction ~0.6 W is the value of record**
  (the 0.2 W quasi-static `bush_film` estimate is kept only for comparison).
- **Rotor-cylinder seal contact coupled into the 9-DOF EOM** (`seal_contact=True`,
  now the default; PHYSICS.md 4.14). The compliant Hertz line contact + boundary
  friction act on the rotor lateral/attitude EOM, so the crank-pin journal, the swing
  bush, and the cylinder share the load by their true stiffnesses. This roughly
  **doubles the sealing load vs the free-rotor model** — N_c mean ~296 N, and the
  rotor-cylinder loss rises to **~11 W (the value of record)**, the largest single
  mechanical loss. Attribution: the bush reaction is *inward*; tying the rotor to the
  fixed vane loads the journal (+323->+709 N outward), which presses the rotor ~1 um
  deeper into the bore. Seal engagement scales with omega^2 (centrifugal), so the
  coupling must stay on for any operating-speed sweep. Validated: revolution-converged
  N_c, closed radial force balance, undistorted attitude. New result figures:
  `bush_film/reynolds_{curved_vs_long_bearing, flat_vs_incline_slider, journal_vs_ocvirk}.png`
  (1-D Reynolds vs the analytical model for each film, error <= 1e-4),
  `bush_film/film_clearance_{journal, bush_curved, bush_flat}.png` (each film's clearance at
  the most-loaded crank angle), and
  `bearing_load/friction_dynamic_vs_quasistatic.png` (per-film quasi-static vs dynamic:
  bush x3.3, journal x1.0, seal x3.7, total x1.6). Note (open item): the bush films use
  p=0 Dirichlet ends, so the chamber discharge/suction/crank gas pressures are not yet
  imposed as boundary conditions (gas Poiseuille bias + throughflow leakage omitted).
- **Gas-pressure film boundary conditions** (`mochi.line_reynolds.poiseuille_bias_pressure`;
  `arc_film_force`/`flat_slider_film` `pressure_start_pa`/`pressure_end_pa`; PHYSICS.md 4.11).
  The 1-D film solvers now impose the chamber/crank gas pressures at the film ends,
  superposing the Poiseuille gas-bias field (Reynolds is linear in p; full-Sommerfeld under
  gas flooding) and reporting the throughflow leakage. Available in the coupled 9-DOF EOM
  as an opt-in finding (`integrate_rotor_bush_orbit` `gas_film_boundary=True`, default
  False; `bore_pressure_pa=4 MPa`):
  the piece is immersed in the bore gas, so referenced to it (divergence theorem) only the
  flat vane-sealing film carries a bore->chamber drop (IN=suction, OUT=compression). **The
  effect is dominant** — the bore gas presses each piece onto the vane, driving the flat
  film from ~1.8 um to the 0.20 um contact floor and raising the bush friction from 0.67 to
  ~5.5 W (x8); the rotor orbit and rotor-cylinder seal are unchanged. The flat film reaches
  metal contact, so this value is contact-clamp-limited: the vane-bush flat interface now
  needs an EHL/contact treatment (as the rotor-cylinder seal got). `gas_film_boundary=False`
  recovers the pure hydrodynamic films.
- **Long-bearing (Sommerfeld) analytical model** (`mochi.long_bearing`, PHYSICS.md
  4.11) — the infinitely-long journal counterpart to the short-bearing Ocvirk model,
  and the closed-form benchmark for the curved bush film: `arc_film` reproduces it to
  ~1e-7 over eps 0.2-0.9, with the half-Sommerfeld attitude invariant
  tan(phi)=pi*sqrt(1-eps^2)/(2 eps). Also added the parallel-plate squeeze closed-form
  check for `slider_film`.
- **Rotor-cylinder sealing contact** (`mochi.rotor_cylinder`, PHYSICS.md 4.15). The
  swing rotor has net-zero rotation per revolution, so the seal *slides* (mean |v|
  ~0.95 m/s), not rolls. `integrate_sealing_contact` resolves the statically
  indeterminate contact force self-consistently via a compliant Hertz line contact in
  the rotor EOM (removing the ~6 um free-orbit bore-penetration artifact), and the
  EHL line-contact film (`ehl_film_thickness_m`) sets the lubrication regime. At the
  Ra 0.3 um design finish (composite RMS sigma = 0.53 um) the film parameter is
  ~0.45 (boundary), giving a **rotor-cylinder loss ~6.7 W** in this **standalone
  4-state free-rotor** model — now a cross-check; the coupled 9-DOF value of record is
  ~11 W (see the seal-coupling entry above). References: Yanagisawa & Shimizu 1985; the
  2024 mixed-lubrication review (Lubricants 12(8):273); Daikin swing compressor.
- Added the first physics layers on top of the prescribed pressure/volume
  models. `mochi.indicated_work` computes the indicated work and power from the
  closed P-V loop of the port-timed cycle (`W = -oint p dV`, `P = W f`),
  integrating to the seal-over entry so the degenerate merge-window volume does
  not corrupt the loop; the supplied geometry gives about 24.6 J per revolution
  and 738 W. `mochi.bush_film` models the two 10 um swing-bush oil films (curved
  bush/groove and flat bush/vane) as incompressible Couette + Poiseuille flow:
  the flat film is driven by the bush translation (up to 0.86 m/s) and the
  curved film by the rotor's +/-10.37 deg orientation swing (up to 0.27 m/s, not
  the shaft speed), the pressure is linear between the gas boundary pressures
  (chamber pressure and the 4.0 MPa crank-side pressure, the first use of
  `RECESS_PRESSURE_PA`), the shear traction is mu*U/h with POE VG68
  mu = 0.010 Pa*s, and the cycle-mean film friction is about 0.2 W. Added
  `indicated_pv_diagram.png` and `bush_film_pressure.png` figures, PHYSICS.md
  sections 3.5 and 3.6, and tests. Pure Couette carries no load-bearing
  pressure, so the film pressure comes from the gas boundary conditions; a
  hydrodynamic (Reynolds/wedge) model is left for a later rung.
- Added `scripts/generate_results.py`, a reproducible renderer for the
  git-ignored `results/` gallery, plus a `viz` optional dependency
  (matplotlib, pillow) it uses. It regenerates `chamber_pressures_vs_crank.png`
  from the port-timed true-geometry-volume rule (`port_timed_pressures`,
  PHYSICS.md section 3.4) instead of the earlier circular-rotor section 3.2
  trace, so the chart now shows the re-expansion spike before phi, the
  delivery plateau held at the discharge-port pressure, and the recompression
  rise to the about 10 MPa leakage-free peak. It also regenerates
  `rotor_motion.gif` in the latest confirmed geometry — the asymmetric rotor
  chamber-side opening, the R2.1 mm vane-root fillets, and both swing-bush pieces, which the
  previous GIF predated (its title read "swing bush excluded"). Recorded the
  convention in AGENTS.md that `results/` holds only current renders, since the
  directory is git-ignored and never shared.
- Made `generate_results.py` a renderer registry (`FIGURES`) so legacy figures
  are ported one at a time, and ported `port_geometry.png` (final rotor, swing
  bush, and the dimensioned suction/discharge port windows at top dead center)
  and `tdc_bdc_definition.png` (top/bottom dead-centre chamber definition on the
  section 3.2 circular-rotor model, with the equal 476 mm² / 10.0 cm³ chambers
  computed from the current geometry rather than hardcoded). `--prune` deletes
  only images outside the manifest; older hand-made figures stay listed in
  `PENDING_LEGACY_FIGURES` and are preserved until their renderers are ported or
  they are confirmed obsolete, so no current figure is lost while the port is in
  progress. Re-created `rotor_mouth_lip_detail.png` from the current asymmetric
  contour, so it now shows the R1.5/R1.0 lips (102.2° arc, 52.6° groove blend)
  the earlier R1.4/R0.9 figure predated, and dropped `rotor_mouth_48deg.png`
  (the superseded symmetric 48°/48° chamber-side opening, whose premise the asymmetric chamber-side opening
  made obsolete) from the manifest so `--prune` reclaims it.
- Ported the remaining hand-made figures into `FIGURES`, so every kept image is
  now regenerated from the model: `geometry_master`, `dimensioned_top_view`,
  `dimensioned_side_section`, `stepped_vane_structure`, `vane_side_view`,
  `vane_model_comparison`, `bush_placement_clearances`, `chamber_case1_seal_over`,
  and `chamber_case2_gap`. The axial-section and assembly plates are drawn as
  schematics from the `AxialBands`/`SwingBush` constants (the 2-D model has no
  axial geometry); the top-view panels reuse the live `rotor_contour`. Dropped
  angle/area values (476 mm² / 10.0 cm³, the 0.5 mm gap, etc.) are computed from
  the current geometry. `PENDING_LEGACY_FIGURES` is now empty: only
  `rotor_mouth_48deg.png` remains outside the manifest, awaiting `--prune`.

### Fixed

- Drew the swing-bush R0.5 corner fillets in the GUI. `_draw_swing_bush` had
  built each piece as the outer cylindrical arc joined straight to the full
  chord intersection (`sqrt(r^2 - flat^2)`), which skipped the fillets and ran
  the flat about 0.93 mm past the true fillet-flat tangent, so the piece read
  as a plain circular segment. The outline now follows the same profile as
  `SwingBush.occupies` — outer arc, top fillet, flat between the tangent
  points, bottom fillet — matching the volume model to within grid rounding.

### Added

- Blended each vane flank into the cylinder bore with the supplied R2.1 mm
  radius instead of a sharp corner, a stress-relief fillet at the vane root.
  Added `vane_cylinder_fillet_m` to `RotaryGeometry` (with `vane_fillet_geometry`
  returning the tangent points) and drew the rounded roots in the GUI and the
  `results/port_geometry.png` figure. The blend is full axial height, so on
  each side it turns a small pocket between the flank, the bore, and the
  blend arc from gas into cylinder material; the true-geometry volume model
  now excludes it. Its only model effect is that volume: it removes about
  0.028 cm3, lowering the clearance volume from 0.193 to 0.165 cm3 (still in
  the 0.1-0.5 cm3 band) and the leakage-free recompression peak from about
  11.8 to about 10 MPa. It does not touch the seal-over geometry or the
  rotor. Documented in PHYSICS.md sections 3.3 and 3.4.
- Confirmed (A): `phi` is the suction-port opening angle, measured with
  `beta`, `gamma`, `delta` from the vane centerline, matching the reference
  rule set (R2.1) and this implementation. Added `ports.suction_window`
  alongside `discharge_window` so both ports are real `PortWindow` objects
  with start and end angles — suction `[phi, beta] = [10.4, 27.7]` degrees,
  discharge `[339.6, 346.8]` degrees — and pointed the GUI at them. Recorded
  in PHYSICS.md section 3.4 that `phi` not matching the vane band (11.93
  degrees) is not a discrepancy: a machined port location and the seal-over
  width are unrelated quantities, so the two earlier open items on this are
  resolved in section 9. Added `results/port_geometry.png` (git-ignored)
  showing the final rotor contour, both swing-bush pieces, and the two port
  windows dimensioned from top dead center.
- Turned the ports into angular windows and measured the chamber volumes on
  the true rotor boundary, which together give the cycle its missing
  clearance volume. The ports were single display angles (`+30` and `-30`
  degrees from `+y`) read only by the GUI's tick drawing; the supplied
  timing `phi` 10.4, `beta` 27.7, `gamma` 7.2, `delta` 13.2 degrees now
  lives on `RotaryGeometry` and the new `ports` module derives the four
  characteristic angles from it, plus a discharge-port open area that the
  rotor-cylinder contact wipes shut over the port's own width rather than
  switching off at one angle. `gamma` checks out (a 4.84 mm arc on the
  38.5 mm bore radius); `phi` does not follow from our 8 mm vane, which
  subtends 11.93 degrees, so it is carried as an independent supplied angle
  and kept separate from the 5.96 degree seal-over half angle.
- Added `chamber_volume`, which integrates the gas space on the real
  boundary — the rotor contour of `rotor_profile`, both swing-bush pieces,
  and the stepped vane's axial bands — instead of the outside-diameter disc.
  This was needed because the circular-rotor approximation cannot carry a
  recompression phase: at `2*pi - delta` it gives a 0.00138 cm3 trapped
  volume and drives it to zero, so `p V**n = const` diverges. The true
  geometry gives 0.193 cm3 (0.165 cm3 once the vane-root blend below is
  included), which is rotor chamber-side cavity gas, so the dead volume of this
  machine is the rotor chamber-side opening itself and no artificial
  volume floor is required. Cross-checked against the 30 mm2 chamber-side opening free area
  that PHYSICS.md had recorded as a known neglected volume, measured here as
  26.5 mm2 by an independent route. Grid convergence is 0.3 % between a
  0.050 mm and a 0.025 mm pitch. The swing bush is assumed to hold a fixed
  attitude and the 0.010 mm films are assumed filled; both are registered as
  open items.
- Added the port-timed pressure phases (`port_timed_pressures`) on those
  volumes: re-expansion before the suction port opens, suction, polytropic
  compression from `beta`, delivery, and recompression after the discharge
  port shuts. The valve opening angle stays a pressure condition rather than
  a constant so it tracks the operating condition. The recompression end
  pressure is the residual the next re-expansion starts from, so the cycle
  closes without hardcoding one; it reaches 11.8 MPa, which is an upper
  bound because leakage is neglected. The accepted constant-pressure rule of
  PHYSICS.md section 3.2 is untouched and remains the regression baseline;
  the two run side by side, and the port-timed compression pressures sit
  about 7 % lower at mid-stroke because the chamber-side cavity adds volume the
  disc discarded. Moving the compression start from 5.96 to 27.7 degrees
  shifts the valve angle by 0.35 degrees only, so the unsettled reading of
  the supplied angles does not change the compression stroke.
- Drew the ports as arcs and the two swing-bush pieces in the GUI, added the
  four port angles as inputs, and added a port-phase and open-area status
  line. The true-geometry volumes are not shown per frame because each crank
  angle costs an area integration.
- Stopped the GUI drawing from rescaling on every frame. The status text
  changed length as the crank turned, and because the window had no explicit
  size Tk resized it to the label's requested width, which changed the canvas
  size and therefore the drawing scale. The window now opens at a set size
  (still user-resizable), the status label uses a fixed-width font, and every
  status branch is padded to the same character count, so the canvas stays
  constant through a full revolution.
- Added `mochi.rotor_profile`, which turns the confirmed chamber-side opening dimensions
  into the rotor's real boundary polylines, and switched the GUI to draw it.
  The GUI previously showed a placeholder narrow slot with lip fillets on a
  plain circular rotor; it now shows the inlet OD flat and both asymmetric
  lips, and strokes only real material edges so the chamber-side opening stays open to the
  chamber instead of being closed by a drawing artefact.
- Made the rotor chamber-side opening asymmetric and corrected the lip radii to R1.5 and
  R1.0 (the earlier 1.4 and 0.9 ignored the chamfer). On the inlet side a
  straight now replaces the OD from 34.8 degrees to 13.4 degrees at radius
  33.657 mm, cutting the OD by up to 0.773 mm over a 12.566 mm chord, and
  the lip runs R1.5 x 102.2 degrees, 0.399 mm straight, R1.0 x 52.62 degrees
  into the groove at 47.74 degrees. The outlet side keeps the original
  OD-tangent design at 13 degrees, which with the new radii gives R1.5 x
  92.6 degrees, 0.744 mm straight, R1.0 x 52.43 degrees into the groove at
  47.97 degrees. Both blend sweeps match the 52 degrees on the supplied CAD
  view, and a full-revolution sweep confirms neither side touches the bore.
- Completed the swing-bush piece profile: the cylindrical face spans 106.1°
  and meets the flat through R0.5 tangent fillets rather than a sharp
  corner. The fillet radius reproduces the supplied arc exactly
  (arccos((3.990 + 0.5)/(7.970 - 0.5)) x 2 = 106.10 degrees), so the earlier
  clearance scheme is unchanged; the flat contact length becomes 11.940 mm
  and the arc 14.76 mm. The capture argument was restated on the physical
  basis (piece thickness 3.980 mm versus the 2.573 mm chamber-side opening) and the
  86.5 degree sealing land was noted to narrow to 84.07 degrees near the
  extreme rotor tilt.
- Recorded the supplied swing-bush geometry and clearances: each half-moon
  piece has a 7.970 mm outer radius (Ø15.94) with its flat face 3.990 mm
  from its own center, so a groove-centered piece would overlap the vane by
  0.010 mm; offsetting each piece 0.020 mm toward its own side opens both
  the flat-to-vane and curved-to-groove films to a uniform 0.010 mm (the
  offset is exactly the midpoint of the 0.020 mm free play, confirming the
  numbers are mutually consistent). The axial clearance is 0.0085 mm per
  side, so the bush height is 20.983 mm.
- Placed the swing bush in the documented geometry (two half-moon pieces
  centered on the circular groove, slot aligned with the fixed vane) and
  derived its clearance conditions: the pieces stay captured with an 8.1°
  margin at maximum tilt, the bush must span the full 21 mm height so its
  OD seals the 4.0 MPa crank-side bands where the channel meets the groove, the
  chamber-side lip adds no extra clearance condition, and the sliding/oscillation
  demands are 9 mm at up to 0.86 m/s and ±10.37° at up to 34 rad/s (30 Hz).
  The radial, slot-side, and axial clearance values remain to be supplied.
- Made the discharge-chamber pressure trace continuous over the whole
  revolution, as agreed: after the valve opens near 221 degrees the delivery
  pressure now falls linearly in crank angle from the 3.40 MPa opening
  pressure to the 3.24 MPa port pressure at the seal-over window entry, and
  the merged region then follows a linear mixing ramp down to the 0.82 MPa
  suction pressure exactly at 360 degrees (replacing the constant-delivery
  plateau and the sudden drop at the window). The GUI seal-over message now
  reports the ramping mixing pressure.

- Recorded the confirmed rotor chamber-side opening: the rotor OD is cut 13° to
  each side of the vane (measured at the rotor center) and each lip runs
  tangent-continuously from the OD through an R1.4 arc (92.6° sweep), a
  0.97 mm straight, and an R0.9 arc (52.3° sweep) into the circular groove.
  The exact G1 chain reproduces the CAD values (R0.9 sweep 51.9° computed
  vs 52.3° displayed) and puts the groove blend 48.5° from the groove
  center, matching the earlier 48° nominal and clearing the vane at maximum
  relative tilt (44.6° < 48.5°). The lip touches the rotor OD only at its
  tangent point, so no bore interference exists at any crank angle; earlier
  semicircular-lip variants penetrated up to 0.32 mm and were discarded.
  The GUI still draws the old narrow slot; its update is a planned item,
  and the chamber model notes the chamber-side gas space (about 3 % of the
  crescent) as a known neglected volume.
- Recorded the confirmed axial structure: the vane is a fixed stepped part of
  the cylinder (full 21 mm thickness to 15.4 mm from the bore, then 2.4 mm
  top/bottom ledges to the 25 mm tip) and the rotor carries a 14.7 mm-thick
  crank-side channel of width 8*sqrt(2) mm from the circular groove to its
  center, so the previously flagged planar vane-rotor overlap is not a real
  interference. The vane tip is now fixed in the kinematics (constant 25 mm
  length, replacing the invisible reference-line rule), TDC/BDC are defined
  (contact at/opposite the vane), the sealed crank-side spaces carry a fixed
  4.0 MPa absolute pressure constant for later swing-bush work, and
  PHYSICS.md section 4 records the accepted bodies, frames, sign discipline,
  and the single prescribed crank degree of freedom (7 body DOFs minus 6
  joint constraints).

- Confirmed R410A as the working fluid: the effective polytropic exponent
  became n = 1.07 (fitted to the CoolProp HEOS isentrope between the
  supplied ports, replacing the 1.3 placeholder), and the discharge valve is
  approximated to open 5 % above the discharge-port pressure (about
  3.40 MPa) with delivery held at that opening pressure.
- Fixed the supplied absolute port pressures (0.82 MPa suction, 3.24 MPa
  discharge) and replaced the constant discharge-chamber pressure with a
  capped polytropic rule chosen with the collaborators: the compression
  chamber starts at the suction pressure at seal-over, follows p V^n = const
  (default n = 1.3, refrigerant to be confirmed), and holds the
  discharge-port pressure once reached, removing the pressure jump at the
  seal-over window boundary. The GUI status bar now shows both chamber
  pressures and the valve-open state.
- Added the supplied 21 mm axial cylinder height to the geometry so chamber
  areas become volumes, and adopted the first constant chamber pressure rule:
  each chamber takes its port pressure, and inside the roughly +/-6 degree
  seal-over window both chambers take the suction-port pressure as a mixing
  process. Documented the recommendation to keep the eccentricity locked to
  e = (cylinder ID - rotor OD) / 2 because a smaller value opens a
  rotor-cylinder gap that leaves the chambers connected.
- Added crank-angle suction/discharge chamber cross-section areas using the
  circular-rotor approximation (`mochi.chambers`), as groundwork for later
  suction and discharge pressure conditions. Closed-form areas are validated
  against independent quadrature; when the chambers are not geometrically
  separated (rotor-cylinder gap, unsealed vane, or the roughly +/-6 degree
  seal-over window at top dead center) the evaluation raises a specific error
  instead of forcing a split. The GUI status bar reports the areas per frame
  without changing the drawn geometry; volumes require an explicitly supplied
  axial cylinder height.

- Added an optional stop-at-crank-angle control to the test GUI so the
  animation pauses exactly at a chosen angle for geometry inspection. The
  control affects the displayed animation only, never physical time or speed.

- Corrected the project scope to a rotary compressor
  throughout code and documentation.
- Added prescribed rotor-cutout kinematics for the supplied 77 mm cylinder ID,
  68 mm rotor OD, 4.5 mm eccentricity, 25 mm cutout-center distance, 8 mm
  cutout radius, 8 mm vane width, and a 9 mm top-position vane-tip
  calibration.
- Added a Tkinter test GUI with editable inputs, slowed animation, symmetric
  inlet/outlet markers, and physical versus displayed speed diagnostics.
- Refined the GUI to rotate clockwise from the top position, vary vane length,
  and draw the rotor plus cylinder-vane geometry as clean parametric contours
  without overpainted masking shapes.
- Rounded both rotor-opening lips with parametric tangent fillets, removed the
  lower square notch, and kept the changing-length cylinder-vane contour
  transparent so it can overlap the rotor.
- Added cylinder- and rotor-center markers plus a dashed rotor-center locus
  tied directly to the eccentricity.
- Added the initial Python package, command-line, test, and continuous-
  integration scaffold so development begins from a runnable cross-platform
  baseline.
- Added collaboration guidance for protected `main`, independent experiment
  branches, selective integration, review, and cleanup.
- Added living physics, architecture, and development-plan contracts so
  unverified compressor assumptions are not embedded silently in code.
