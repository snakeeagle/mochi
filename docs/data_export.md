# Raw data export (Tecplot ASCII `.dat`)

The images under `results/` are **illustration only**. The numbers behind them — film
thickness, per-part forces and moments, validation curves — are exported as Tecplot ASCII
`.dat` under `results/data/`, so research post-processing happens in Tecplot on the raw data
rather than off a picture. Emitted by `scripts/generate_results.py` from the `DATASETS`
manifest (parallel to the `FIGURES` manifest).

## Running

```
python scripts/generate_results.py            # figures only (default, unchanged)
python scripts/generate_results.py --data      # figures + raw .dat data
python scripts/generate_results.py --data-only # only the .dat data (skips figures + prune)
```

The coupled 9-DOF orbit (a few minutes) is integrated **once** and shared by every
orbit dataset and figure in a run.

It runs the **full methodology** — `seal_contact`, `curved_shear_moment` and
`flat_mixed_lubrication` all on, and the gas boundary unconditionally — so `results/` describes the same model as every A–B in
`docs/bush_film_revision_2026-08.md` §6.2–6.9. It has not always: those last three used to be
left at their `False` defaults, which shipped the pre-revision pure-hydrodynamic model. That
model has no gas boundary, hence no sealing land, hence no wetted region at all, and no mixed
lubrication or tangential forces either — so its bush loss sits an order below the documented
figure and its films cover the whole piece face. Anything quoted off `results/` from before
this note belongs to that older model.

## Format

Tecplot ASCII, `ZONETYPE=ORDERED, DATAPACKING=POINT`. One file is one dataset with one
shared `VARIABLES` list. Two zone shapes:

- **1-D point zone** — one row per sample (a quantity vs crank angle / eccentricity).
- **Transient strand** (many 1-D line zones) — one line zone per crank angle, all sharing
  `STRANDID=1`, each tagged with `SOLUTIONTIME = crank angle in degrees` (so Tecplot's time
  readout shows the crank angle directly, 0–360). Each frame is `h_um` vs position, so
  Tecplot's Solution-Time animation steps through crank angle (x = position, y = film
  thickness). Used by the film files; the zone title also carries the angle (`theta_XX.Xdeg`).

Angles are in degrees, lengths in µm (films) / mm (part positions), forces in N, moments in
N·m; the crank angle (= solution time) is sorted ascending so the strand plays in order.
Physical time, if needed, is `deg/360 / freq` (`= theta_rad / ω`).

### Every file says which physics produced it

Each `.dat` carries one file-level record between `VARIABLES` and the first zone:

```
DATASETAUXDATA physics="ef3e11a148ba"
```

That is a digest of the source of every module the coupled orbit reaches — computed by
walking the imports from `integrate_rotor_bush_orbit`, not from a list anyone maintains.
Tecplot reads it as metadata and ignores it for plotting.

It exists because a stale export is invisible. A figure or a layout built on data from a
superseded model looks exactly like one built on current data, and the numbers get quoted
either way. To check what is on disk:

```
python scripts/check_export_stamps.py          # exits non-zero if anything is stale
```

A file with **no** stamp counts as stale, not as current: it predates the stamp, so it
cannot be verified, and an unverifiable number treated as current is the failure this is
here to stop. Regenerate with the commands under *Running* above, plus
`python scripts/export_cavitation_study.py --samples 180` for `results/data/cavitation/`.

### The `wetted` column, and why `h_um` is zero outside it

Every film export carries `wetted` (1 on the film, 0 off it) and **zeroes `h_um` where it is
0**. That is a flag value, not a thin film — read literally it says the surfaces have closed,
which is the opposite of the truth. Blank on `wetted` before reading `h_um`.

The distinction is real geometry, not bookkeeping. On the curved films the oil sits on the
sealing land, which is **rotor** geometry and turns with the rotor's ±10.37° swing while the
piece does not; beyond the land the groove is machined open, so there is no wall to measure a
gap from and continuing `c − e·cos β` would draw a clearance to a surface that is not there.
On the flat films the wetted pad shortens near BDC, where the bottom of the piece flat
overhangs the vane's tip round and has nothing to face.

Because the band moves and the axis does not, the wetted stretch is where the interesting
behaviour lives — the axes are **piece-fixed and identical at every crank angle** (curved
±53.05°, flat ±5.97 mm, journal 0–360°) precisely so that motion is visible rather than
normalised away. The grid does not land exactly on the band edges, so `h_um` at the ends
agrees with the solver only to grid resolution (~0.3 µm curved, ~0.01 µm flat).

`orbit/film_journal.dat` is a full bearing and is wetted all the way round, so its `wetted` is
identically 1. It is carried anyway so one Tecplot layout — value blanking included — opens
every film file unchanged.

### Animating a strand: use **2D Cartesian**, not XY Line

The transient strands above are line data, so the obvious plot type is XY Line — and in
Tecplot 360 2017 **XY Line has no Solution Time control at all**. The data loads as transient
and the slider simply never appears, which reads as a broken file. It is not: switching the
same dataset to 2D Cartesian makes the control appear. (Tecplot's own release note gives it
away — *"The Plot Sidebar **now** includes the Solution Time controls, **just like 2D and 3D
plots**"* — line plots got the feature later.) Confirmed by minimal repro: a 15-line canonical
strand file behaves the same way.

So plot a strand like this:

| step | setting |
|---|---|
| plot type | **2D Cartesian** |
| `Plot > Assign XY` | X = `beta_mouthpos_deg` (or `s_mm`, `phi_deg`), Y = `p_abs_MPa` (or `h_um`) |
| zone layers | **Mesh on** (the ordered I-grid draws as a polyline), Contour/Shade off |
| animate | **Solution Time** in the Plot sidebar |
| axes | fix the ranges by hand — on Auto they rescale every frame and the motion vanishes |
| wetted band | `Plot > Blanking > Value Blanking`, `wetted < 0.5` — and tick **Include Value Blanking**, or the settings apply to nothing |
| angle readout | a text object containing `&(SOLUTIONTIME%0.1f)` updates itself per frame |
| zone colours | `Plot > Zone Style`, select a zone range, set Mesh Color (one colour per strand) |

2D Cartesian has no *line* legend (that belongs to Line plots), so label strands with text
objects. Save the result as a layout (`.lay`) — colours, axis ranges, blanking and text all
persist, and none of it has to be redone next session.

`IJK Blanking` looks tempting because the wetted band sits at a fixed index range (the gas
strips are a fixed point count), but it applies to **one zone at a time**, so it does not
survive stepping through a strand. Value Blanking on `wetted` does.

## Manifest (`results/data/`)

| File | Zone | Variables |
|------|------|-----------|
| `orbit/state_timeseries.dat` | 1-D, I=samples | `theta_deg`, rotor `e_jx/e_jy_um`, `dphi_r_mrad`, each piece `x_mm/y_mm/phi_mrad`, four film `*_um`, `seal_normal_n`, `seal_penetration_um` |
| `orbit/force_timeseries.dat` | 1-D, I=samples | `theta_deg` + 28 per-part channels: rotor forces (gas/journal/bush/seal/centrifugal `x,y`), rotor moments (gas/journal-friction/bush-curved/seal), each piece's curved force `x,y`, flat normal, flat/shear/asperity moments |
| `orbit/film_journal.dat` | transient, 1 line/crank angle | `phi_deg`, `h_um`, `wetted` [^wet] |
| `orbit/film_curved_{in,out}.dat` | transient, 1 line/crank angle | `beta_mouthpos_deg`, `beta_ccw_arc_deg`, `h_um`, `wetted` [^beta] [^wet] |
| `orbit/film_flat_{in,out}.dat` | transient, 1 line/crank angle | `s_mm`, `h_um`, `wetted` [^wet] |
| `validation/reynolds_curved.dat` | 1-D | `eps`, `F_long_bearing_N`, `F_arc_film_N` |
| `validation/reynolds_flat.dat` | 1-D | `tilt_mrad`, `W_incline_N`, `W_slider_N` |
| `validation/reynolds_journal.dat` | 1-D | `eps`, `F_ocvirk_N`, `F_reynolds_1d_N` |

The per-angle force/moment channels come from `RotorBushOrbit.sample_channels` (populated by
`mochi.film9.dynamics.integrate_rotor_bush_orbit`). The writer lives in
`mochi.film9.io`. Add a dataset by writing a `data_*` function and registering it in
`DATASETS`.

[^wet]: `h_um` is **zero** where `wetted = 0` — a flag, not a thin film. See above.

[^beta]: The two curved-film angle columns differ in **handedness**. `beta_mouthpos_deg`
is piece-local with + toward the chamber, so both pieces read the same way — use it when
overlaying IN and OUT. The OUT piece therefore runs *clockwise* in the world frame, which
is unavoidable: the pieces are mirror images about the vane, and a mirror flips handedness.
`beta_ccw_arc_deg` (the former `beta_rel_deg`) is world counter-clockwise, so its two ends
mean opposite things between IN and OUT. Details in `results/data/README.txt`.
