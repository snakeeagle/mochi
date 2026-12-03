# Archived parallel models

Models that are documented in `PHYSICS.md` but are not part of the coupled build
(`mochi.dynamics`, `mochi.reference`, the GUIs):

| module | model | PHYSICS.md |
|---|---|---|
| `bearing_load` | crank-pin load and drive torque under prescribed motion (superseded by the dynamics) | §4.6 |
| `leakage` | equivalent-orifice gap leakage and volumetric efficiency | §3.7 |
| `reed_valve` | discharge reed valve and overpressure | §3.8 |
| `thermo_check` | isentropic cross-check of the indicated work | §3.5 |

They still import from `mochi`, and `scripts/generate_results.py` still renders their figures by
putting this folder on `sys.path`. Their tests run with `pytest archive/legacy_models/tests`;
the default `pytest` (testpaths = `tests`) does not collect them.
