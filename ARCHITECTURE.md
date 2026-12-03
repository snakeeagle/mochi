# Architecture

`mochi` should keep compressor physics independent from integration algorithms,
configuration formats, and output. The data flow below is the intended
direction; the package layout section describes the code as it is.

## Data flow

```text
case input
    -> validated configuration and immutable model data
    -> initial state
    -> simulation orchestrator
         -> kinematics and force models
         -> integrator through derivative/residual interface
    -> result object with diagnostics
    -> optional file output and plots
```

Dependencies point inward toward state and model interfaces. Physics does not
read files or parse command-line arguments. Numerical integrators do not import
rotary-compressor force implementations.

## Package layout

One file per component (2026-10-04). Each file was merged from the modules it
lists and keeps their documentation as section headers, so the old module names
(``kinematics``, ``arc_film``, ...) still find their section.

Since 2026-11-27 the files sit in three subpackages, so the two bush models can
be read apart: `film9/` is the 유막 9 자유도 model (bush on 1-D Reynolds films),
`gt7/` the G-T (Greenwood-Tripp) contact model (film-less; roller options M0,
M1, M2 = G-T 6, 7, 9 자유도), and `common/` what both use.

```text
src/mochi/
  __init__.py, __main__.py  version; `python -m mochi`
  cli.py           command parsing; no physics equations
  gui.py           prescribed-motion Tkinter viewer (tkinter only)
  common/          shared by both bush models
    frames.py      coordinates, kinematics and slip (crank pin, groove centre, face
                   angles, approach/tilt, gaps, slip "of ... relative to ..."), the
                   KinematicState / LoadEnvironment records, mirror / rotate /
                   translate, and the LoadTerm ledger record; imports no other module
    geometry.py    kinematics, rotor_profile, ports, chamber_volume, bush_outline
    chamber.py     chambers (port-timed pressure), indicated_work, gas_force,
                   true_gas_force
    oil.py         lubricant viscosity
    films.py       bush_film, physical_checks, line_reynolds (FVM 1-D Reynolds),
                   arc_film (curved), slider_film (flat); G-T uses only the film
                   geometry (thicknesses, flat contact length)
    journal.py     journal_bearing, ocvirk_bearing, rotor_dynamics (rotor-only
                   equations of motion on the journal film)
    contact.py     asperity_contact (Greenwood-Tripp), rotor_cylinder (seal)
    rigid_body.py  mass_properties, rotor / bush-piece inertia and CM constants,
                   groove openings, reference attitude, piece contour, gas grid,
                   rigid-body equations about a point that is not the CM
    rig_conditions.py  R22 rig operating points
    verification.py    long_bearing, reynolds_1d (reference solutions)
  film9/           유막 9 자유도 model
    dynamics.py    rotor_bush_dynamics (coupled 9-DOF orbit on the films)
    reference.py   reference_swing, reference_bush_dynamics, reference_harness
    io.py          tecplot, measurement (production configuration, caches,
                   physics fingerprint)
    animation.py   bush_gui, window_view (matplotlib)
  gt7/             G-T contact model
    bush_contact6.py  film-less bush: point contacts, M0 / M1 / M2 rollers
```

Files import in one direction only:
geometry <- chamber <- films <- journal <- contact <- rigid_body (all in
`common/`), then `common/` <- `film9/dynamics` <- reference, io <- animation,
and `common/` <- `gt7/bush_contact6`. Nothing in `common/` imports `film9/` or
`gt7/`, and the two models do not import each other (the M2 roller replays a
saved 9-DOF orbit's numbers, not its code). `rotor_dynamics` sits in
`journal.py` because either other place would make two files import each other.
`cli.py` and `gui.py` stay free of matplotlib, which is an optional (`viz`)
dependency.

Module names stay unique across the subpackages: the physics fingerprint
(`film9/io.py`) keys on the bare file name. The 2026-11-27 move changed the
source bytes but not one number (bitwise-identical orbit and G-T frames,
`scripts/check_code_move_equivalence.py`), so `_SAME_PHYSICS_AS` maps the new
digest onto the old one and the caches stay valid.

Models documented in `PHYSICS.md` but outside the coupled build (gap leakage,
reed valve, prescribed-motion bearing load, thermodynamic cross-check) live in
`archive/legacy_models/` with their tests.

The rest of the repository:

```text
scripts/        result, figure, export and deck generators
tests/          unit and regression tests for src/mochi
archive/        models and tests kept out of the build
docs/           reports (*.md), figures/, decks/ (*.pptx), templates/,
                references/ (papers, guides)
refs/           digitised reference data (tracked)
results/        regenerated output, git-ignored; topic folders plus
                cache/ for .npz orbit caches
```

Tests mirror the package boundaries. Small reference data belongs in
`tests/data/` only with provenance and units.

## Core interfaces

The solver should converge on a few explicit concepts:

- **Model data:** validated, immutable geometry and material parameters.
- **State:** time, generalized position, and generalized velocity with known
  array shapes and SI units.
- **Force contribution:** a pure evaluation from time, state, and model data to
  a force on the modeled body in the global frame.
- **Dynamics function:** assembles forces and returns a derivative or residual.
- **Integrator:** advances a generic dynamics function and reports numerical
  diagnostics without knowing compressor details.
- **Result:** state history, individual force histories, metadata, and terminal
  status.

Prefer dataclasses and NumPy arrays at these boundaries. Validate shapes and
finite values at public entry points. Do not pass unstructured dictionaries
through the numerical core.

## Inputs (`inputs/`, since 2026-12-03)

Every model input — materials, part masses, drawing geometry, oil, contact and friction
parameters, grids, operating cases — lives in `inputs/*.toml` (`inputs/README.md`,
`docs/INPUT_REGISTRY_SPEC.md`). `src` reads them only through `mochi.common.inputs`
(`inputs.current()`): the loader checks units, references and `check_*` values, derives
$E'$, material masses and the oil viscosity, and gives read-only tables and `Case` objects.
Import direction: `common/inputs.py` imports no other `mochi` module and comes before every
other `common` module. The module-level constants (`chamber.SUCTION_PORT_PRESSURE_PA`,
`contact.E_PRIME_*`, `oil.LUBRICANT_VISCOSITY_PA_S`, …) keep their names and are filled from
the loader; the physics default case is `default_case` in `inputs/registry.toml`.
`tools/check_inputs.py` checks the folder and writes `inputs/registry.lock`.

`mochi.common.preflight` runs before every 유막 9 자유도 orbit and every G-T model: it builds the
input values the run will actually use from its arguments, compares them with the registry for
the declared (or inferred) case plus declared overrides, stops on an undeclared difference, and
returns the `inputs` stamp the result carries. The physics fingerprint folds in
`Inputs.physics_digest`. Readers of results call `preflight.guard_results`.

## Coordinates and the load ledger (`common/frames.py`, since 2026-12-03)

Coordinates, gaps and slip velocities are defined **only** in `mochi.common.frames`
(`docs/DIRECTION_AUDIT_SPEC.md` §3, PHYSICS.md §8.2). It sits below `geometry` and
`rigid_body` (it imports no other `mochi` module); every model and script imports these
definitions instead of re-writing them, and `tools/check_inputs.py --scan-scripts` fails on a
script that re-derives them (condition (d)). Both load models can be evaluated at any
`KinematicState` (`film9_load_model(...).evaluate_state`, `Bush6Model.loads`) with the
prescribed inputs passed as a `LoadEnvironment`, and both report a load ledger
(`integrate_rotor_bush_orbit(..., ledger=)`, `Bush6Model.ledger`): every load as a `LoadTerm`
(receiving body, source, partner, force, moment about the body's reference point, surface
segment), recorded where it enters the equations of motion. A new load term is added to the
ledger in the same place.

## Configuration and units

The numerical core uses SI units and radians. Unit conversion belongs at input
and output boundaries. Configuration must be validated once before integration;
the time loop must not repeatedly parse strings or infer missing units.

A serialized case format should receive an explicit schema version before it
is treated as stable. Defaults must be visible and physically defensible. A
missing model is different from a model configured with a zero coefficient.

## Results and reproducibility

Generated output belongs under `results/` and is not committed. Each run should
eventually record the input case, Git revision, package version, active models,
solver settings, status, and output variables. Never overwrite a trusted
reference case without explicit review.

## Error handling

Invalid input raises a specific error before the solve. A numerical failure
returns or raises a result that preserves the reason and last valid state. NaN,
infinite values, contact penetration beyond an accepted tolerance, and solver
nonconvergence must not pass silently.

## Performance policy

Begin with clear vectorized NumPy/SciPy code and measure representative cases
before optimizing. Keep a correct reference implementation when adding a
faster algorithm. Parallelism, compilation, or accelerators require a measured
bottleneck and numerical-equivalence tests.

## Portability

Windows and Linux are first-class development targets. Use `pathlib.Path` for
paths, avoid platform-specific shell assumptions in Python, and keep output
paths relative to an explicit case or project root rather than the process's
accidental working directory.
