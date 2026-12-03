# Bush-film revision (2026-08) — cavitation, groove gas boundary, mixed lubrication

Record of a review of the swing-bush oil films, triggered by comparing the coupled 9-DOF
model against Pan et al. (2022) and ending in one genuine bug fix, two physics additions, and
several negative results worth not repeating.

**Presentation form**: `docs/decks/bush_film_review_2026-08.pptx`, built by
`scripts/make_review_deck.py` (`--measure` re-runs both orbits so every number on the slides
is measured). Its figures are in `results/deck/`; the before/after animations are
`results/assembly/bush_clearance_cycle{,_mixed,_model_compare}.gif`.

**Status of the reference figure — Pan 2022 validated nothing.** It is worth saying plainly,
because the framing above ("against Pan et al. 2022") overstates its role. Pan is a *different
machine* (valveless swing compressor, swing rod on the rotor, bush in the cylinder, 10.34 cc)
at different pressures and with a different refrigerant model, and it reports a loss split
over eight channels of which this model covers three. Nothing in it can judge a term in our
model.

What it did was **prompt a question** — "is 91 W reasonable?" — and every finding below then
rested on internal evidence:

| finding | evidence | needed Pan? |
|---|---|---|
| cavitation bug | total **absolute** pressure at −11.6 MPa | no |
| curved-film gas BC missing | our own PHYSICS.md 3.3 geometry | no |
| Greenwood-Tripp vs the hard clamp | clamp sensitivity, section 5 | no |
| thin curved film is a load-path result | the attitude moment balance | no |
| journal runs full-film (Λ≈11) | film thickness vs roughness | no |

Even the prompt was not unique to Pan: "can the absolute pressure be −11.6 MPa" is a check
this repo could have run against itself at any time, and section 7 now does. The real
lesson of the episode is that the model lacked an internal physical-plausibility check, not
that it lacked an external reference.

The reference that *did* validate something is Tanaka (2002/2008) —
`docs/reference_bush_validation.md` — which supplies measured film thickness, passes a
quantitative kinematics check, and pins a quantitative disagreement.

---

## 1. What triggered the review

At the 3-option regime (`curved_shear_moment` + `flat_mixed_lubrication` +
`gas_film_boundary`) the bush loss came out at **91 W**, while the seal (11 W) and the
crank-pin journal (10 W) both sat within ~25 % of any reasonable anchor. One channel being
~7x out while its neighbours agreed is a model smell, not a machine difference.

## 2. The bug: cavitation was not applied when a gas boundary was present

**This state was never committed.** `git log -S "gas_present"` returns a single commit,
`b3132a9` — the one that *fixed* it — and that commit's diff *adds*
`pressure_start_pa` / `pressure_end_pa` / `cavitation_pressure_pa` to functions that had
none. So the buggy configuration lived in a working tree for part of one session and only
the fixed version was ever recorded. The text below describes that working state, not a
shipped one.

**And only the flat film ever passed through it.** At `a848ccc` (the GitHub import)
`solve_line_pressure` had no `cavitation` argument at all — it clamped unconditionally —
and the curved film had no gas boundary whatsoever. The curved film went straight from
"no gas, Gumbel at 0" to "gas boundary + lowest connected pressure"; only the flat film
saw all three stages. That asymmetry is why the `no_clamp` strand in
`results/data/cavitation/` is a *counterfactual* for the curved film.

`slider_film` / `arc_film` used to switch the Gumbel clamp **off** whenever end pressures were
imposed:

```python
pressure = solve_line_pressure(film, line_source, d_s, cavitation=not gas_present)
```

with the justification "high gas pressure floods the film and suppresses cavitation". That was
asserted, never checked. Evaluating the real operating state (film 0.84 um, tilt 1.1e-5 rad,
slide 0.86 m/s, ends 4.0 MPa -> 0.82 MPa) shows the **total absolute pressure reaching
-11.6 MPa** on the diverging half-stroke of the reciprocating pad — physically impossible, and
worth -2310 N of spurious suction that slammed the pad into contact.

**Fix.** Cavitation is a constraint on the *total* field, not on the hydrodynamic part alone.
Both film modules now solve the hydrodynamic problem unclamped, superpose the Poiseuille gas
bias (Reynolds is linear in `p`), and clamp the sum:

```python
pressure = solve_line_pressure(film, line_source, d_s, cavitation=False)
if gas_present:
    pressure = pressure + poiseuille_bias_pressure(...)
np.maximum(pressure, cavitation_pressure_pa, out=pressure)
```

`cavitation_pressure_pa` is expressed in the same gauge as the end pressures and defaults to
`0.0`, which reproduces classic Gumbel exactly — **the validated pure-hydrodynamic path is
unchanged** (its regression tests pass untouched).

## 3. Cavitation floor: consistency with the journal film

With a pressurised ambient the floor is not "zero gauge" and not "absolute zero" either. The
journal film in this repo already cavitates at its ambient (PHYSICS.md 4.10: symmetric 4.0 MPa
ends, `p_cav = 4.0 MPa`), which is the right physics for refrigerant-saturated oil — dissolved
refrigerant evolves as soon as the pressure falls below the local saturation, long before
absolute zero.

The bush films have **asymmetric** ends (4.0 MPa crank side <-> chamber), so their floor cannot be
the ambient (that would clip the real throughflow ramp). The rule adopted is

> a film cannot fall below the lowest pressure it is connected to

i.e. `cavitation_pressure_pa = min(0, chamber - bore)`. For the journal (both ends at ambient)
this rule degenerates to the existing `p_cav = ambient`, so the three films are now consistent.

**Seeing it.** `scripts/export_cavitation_study.py` writes the pressure field itself under
all three treatments at the same kinematic state, as Tecplot transient strands
(`results/data/cavitation/`, one file per film and piece; plot `p_abs_MPa` against `s_mm` or
`beta_mouthpos_deg` and add a line at zero). Over 180 crank angles x 2 pieces = 360 states:

| treatment | flat film | curved film |
|---|---|---|
| no clamp | min **-566 MPa**, impossible at **5 / 360** states | min **-314 MPa**, impossible at **30 / 360** |
| Gumbel at 0 gauge | floors at **4.00 MPa** -- never drops below the bore | same |
| lowest connected | floors at **0.82 MPa** = the suction chamber | same |

Three things this makes obvious that the prose did not. The damage is **not** a thin-film
artefact -- at the worst angle `h_min` is 2.94 um, an order above the 0.2 um solver floor --
it is the fast transient just after TDC where the chamber switches. It is **concentrated**,
catastrophic at a handful of states rather than mildly wrong everywhere. And the curved film
would have been hit **6x more often** than the flat one, which is why the clamp had to be
fixed in the same revision that gave the curved film its gas boundary. The middle row also
shows the 0-gauge floor failing in the *other* direction: it forbids the film from following
the ramp down to the chamber it is actually open to.

**It is almost entirely an IN-piece question.** The two pieces face different chambers, so
the pressure drop they must carry differs by a factor of four, and with it the floor's
influence (fixed-state comparison, 179 crank angles, load proxy over the film domain):

| film | clamp active | load, clamp off | load, adopted | angles changed >10 % |
|---|---|---|---|---|
| **IN curved** | **107/179** | −84.82 | **+55.34** | **41/179** |
| **IN flat** | 7/179 | −7.98 | **+17.49** | 5/179 |
| OUT flat | 37/179 | −2.93 | −2.78 | 2/179 |
| OUT curved | 36/179 | −23.17 | −23.10 | 2/179 |

The IN piece faces suction at a constant 0.820 MPa — a −3.18 MPa drop from the 4.0 MPa
crank side, held all cycle. The OUT piece faces compression, which climbs to 3.240 MPa, so its
drop shrinks to −0.76 MPa and the floor stops mattering.

**The floor is not constant on the OUT piece.** `floor_abs = min(p_rec, p_chamber)` gives
the IN piece **0.820 MPa for ~97 %** of the cycle, but ramps the OUT piece from **0.820 to
3.240 MPa** as its chamber compresses. A film opening onto a high-pressure chamber cannot be
pulled as deep. (Whether that crank-angle dependence is physically justified is a separate
question — dissolved gas cannot re-equilibrate that fast; see §3.1.)

**4.0 MPa was never simply "wrong".** `min(p_rec, p_chamber)` *degenerates* to the crank side
pressure whenever the chamber sits above it, which happens in the narrow seal-over window
at TDC. On the IN curved film the two rules differ at **174 of 179 angles (97 %)** and agree
at the remaining 5. The old rule was conditionally right, not uniformly wrong.

**This floor is still the main open uncertainty** — the true value lies between the chamber
pressure and absolute zero and depends on the oil/refrigerant solubility, which is not
modelled. The bush friction is very sensitive to it (see the table in section 6).

## 4. Curved film: missing gas boundary and the wrong land

`gas_film_boundary` imposed the bore->chamber drop on the flat (vane) film only; the curved
(rotor-groove) arc got nothing, and the film was integrated over the whole piece arc
(+/-53.05 deg). PHYSICS.md 3.3 says otherwise:

* the groove wall runs from the chamber-side blend to the channel opening, giving an **86.5 deg
  sealing land** — the rest of the arc faces gas, not oil;
* one end of that land opens to the rotor **chamber-side opening** (the piece's own chamber), the other to
  the **crank-side channel** at `RECESS_PRESSURE_PA = 4.0 MPa` (the bore reference).

So the curved film carries a genuine pressure drop, mirrored between the two pieces. Both are
now modelled: the film is integrated over the land (offset centre + 43.25 deg half-span,
reproducing 41.5 + 45.0 = 86.5 deg exactly) with the corresponding end pressures.

The resulting curved gas force is **+367 N per piece away from the vane**, largely cancelling
the flat film's -400 N squeeze — the counteracting force that was missing. This closes the
PHYSICS.md open item "the bush-face crank side BCs remain to be confirmed" for the film ends
(the crank-side pressure value itself was already documented).

## 5. Mixed lubrication: Greenwood-Tripp replaces an arbitrary pressure scale

The flat film's asperity contact used `p_asp = P0 exp(-h/sigma)` with `P0 = 50 MPa` chosen to
put the film in the mixed regime — a model-sensitive knob the friction scaled linearly with.
It is replaced by the standard Greenwood-Tripp elastic contact
(`mochi.common.contact`), driven by measurable surface parameters:

```
p_asp(h) = (16 sqrt(2)/15) pi (eta beta sigma)^2 E' sqrt(sigma/beta) F_{5/2}(h/sigma)
```

with literature-typical ground-steel values (`beta = 10 um`, `eta = 1e10 /m^2`,
`E' = 115 GPa`, giving `eta beta sigma ~ 0.05`, inside the usual 0.02-0.06 band). The same
contact is now applied to the **curved** film as well, sharing load with the hydrodynamic
film instead of relying on the hard eccentricity clamp.

Isolation run: switching the curved asperity off makes things *worse* (bush 48.7 -> 59.1 W at
1800 rpm), because the piece then runs into the hard clamp at `ecc/gap = 0.99`, mispositions,
and loads the flat film harder. The curved asperity stays on.

**Why the contact model was needed at all** (measured on our machine, no external reference).
There is no measured film for this compressor, so "accuracy" cannot be scored. What can be
measured is how much of the answer a *numerical* constant decides. `_MAX_ARC_ECC_RATIO` is a
solver guard with no physical content, and the curved film sits against it. Running the same
3-option configuration with the contact model off, and moving that guard over its range:

| | bush W | min curved film | min flat film | ecc ratio |
|---|---|---|---|---|
| **Greenwood-Tripp contact** | 6.15 | **0.583 µm** | **0.890 µm** | **1.33** |
| clamp only, 0.99 | 4.90 | 0.300 µm | 0.200 µm | **82.8** |
| clamp only, 0.95 | 4.63 | 1.500 µm | 0.200 µm | **100.7** |
| clamp only, 0.999 | 8.30 | 0.030 µm | 0.200 µm | **79.5** |

Moving an arbitrary constant from 0.95 to 0.999 swings the bush loss by **79 %** and the
minimum curved film by **4900 %** (0.030 → 1.500 µm) — and the minimum film is what decides
wear margin. Worse, with no contact reaction the eccentricity ratio runs to **80–100**: the
piece drives a hundred clearances into the groove, and the clamp only hides it because it is
applied to what the film solver is handed rather than to the state. The flat film meanwhile
pins at exactly 0.200 µm in all three — its flat-film clamp floor, not a result. (Both that
clamp and the eccentricity guard were replaced in section 6.6; the names survive here because
this table was measured against them.)

With Greenwood-Tripp the contact carries a real reaction, the eccentricity settles at 1.33
and the flat film leaves its floor. It does **not** follow that the answer stops depending on
the guard, which is what an earlier version of this section claimed: the table above was
measured with the contact model *off*, and the run with it on was never done. Section 6.6
does it, and finds bush loss still moving 6.8% and the minimum curved film 165% over the same
guard range. The guard is gone as of that section, replaced by a point-wise film floor the
answer really is insensitive to. GT has its own spread
(±16 % over the literature `beta` range) but those parameters are measurable with a
profilometer, which the clamp value never was. The friction *totals* are similar either way
(4.6–8.3 vs 6.15 W); the difference is in the kinematics, which is what wear and attitude
predictions rest on.

`beta` sensitivity (5/10/20/40 um) moves the bush loss over 66-91 W non-monotonically — the
remaining parameter uncertainty, to be pinned by a surface measurement.

### 5.1 The `F_{5/2}` fit is accurate where this machine actually runs

`F_{5/2}(H) = (1/sqrt(2 pi)) integral_H^inf (s-H)^(5/2) exp(-s^2/2) ds` has no closed form, so
the module uses the standard engineering fit `4.4086e-5 (4-H)^6.804`. That fit is quoted
everywhere but its error is rarely stated, and the whole point of replacing `P0 = 50 MPa` was
to stop trusting unexamined constants — so it was checked against direct quadrature:

| `Λ = h/σ` | exact | fit | fit/exact |
|---|---|---|---|
| 0.0 | 6.166e-1 | 5.504e-1 | 0.893 |
| 1.0 | 8.056e-2 | 7.774e-2 | **0.965** |
| 1.5 | 2.286e-2 | 2.248e-2 | **0.983** |
| 2.0 | 5.424e-3 | 4.926e-3 | 0.908 |
| 2.5 | 1.064e-3 | 6.957e-4 | 0.654 |
| 3.0 | 1.709e-4 | 4.409e-5 | 0.258 |
| 4.0 | 2.353e-6 | 0 | 0 |

The fit collapses above `Λ ~ 2.5` and truncates at 4. That does not matter: at `Λ = 3` the
pressure is already **0.044 MPa** and at 4 it is under 0.001 MPa, against the 5-22 MPa the
loaded films carry. What matters is that **both bush films run at `Λ = 1.10` (curved) and
`Λ = 1.68` (flat)**, where the fit is within **4 %**. The journal at `Λ ~ 11` is outside the
model's support entirely, which is the same statement as "it needs no contact model".

Pressure scale for the record: `K E' sqrt(sigma/beta) = 352 MPa` with `K = (16 sqrt2/15) pi
(eta beta sigma)^2` — *derived* from the four measurable parameters, where the constant it
replaced was chosen to land in the mixed regime.

**Which parameter to measure matters more than its value.** Because
`p ~ (eta beta sigma)^2 sqrt(sigma/beta)`, the sensitivity to `beta` flips sign with what is
held fixed: at fixed `eta, sigma` it is `p ~ beta^1.5` (x22.6 over the literature 5-40 um
range), but at fixed roughness *group* `eta beta sigma` it is `p ~ beta^-0.5` (-65 % over the
same range). A profilometer that reports the group constrains the model far better than one
that reports summit statistics separately.

## 6. Effect of the changes (3-option regime, our machine, our pressures)

> **The tables in 6 and 6.2 predate the cycle-sampling fix** (section 6.3). Every cycle
> average shifts by a known, measured amount: bush loss +0.50 %, seal loss -1.25 %. They
> are re-measured in full once the absolute-pressure and land-sweep changes land.


| stage | bush @1800 | bush @5400 | F_asp @1800 | min flat film |
|---|---|---|---|---|
| as found (cavitation bug) | 91.3 W | 462.9 W | 1654 N | 0.839 um |
| + cavitation on the total | 68.0 W | 277.0 W | 1226 N | 0.867 um |
| + curved gas boundary & land | 48.7 W | 247.9 W | 732 N | 0.934 um |
| + consistent cavitation floor | 6.2 W | 33.5 W | 24.8 N | 0.890 um |

The last row also changes the *character* of the solution: the boundary/viscous split goes
from 95:5 to 49:51, and the flat film **thickens with speed** (0.89 -> 1.18 um) instead of
thinning — the first physically healthy mixed-lubrication behaviour in this channel.

For scale only (not a target): Pan's swing-rod-bush loss scaled by displacement is ~13.6 W at
1800 rpm, ~19.7 W if also scaled by the pressure difference. Our result brackets that band
from above (48.7 W) before the floor change and from below (6.2 W) after it, which is the
honest statement of where the model stands.

## 6.12 Where the bush loss actually is: 94% of it is rubbing

6.11 split the viscous loss in two. Splitting the rest as well -- boundary friction apart from
the viscous terms, and both films apart by piece -- turns the bush total into something that
can be read. Converged production orbit:

| component | IN (suction) | OUT (compression) | total | IN share |
|---|---|---|---|---|
| curved Couette | 0.0430 | 0.0097 | **0.0528** | 81.6% |
| curved Poiseuille | 0.4405 | 1.0432 | **1.4837** | 29.7% |
| curved boundary (contact) | 8.0845 | 2.9344 | **11.0189** | 73.4% |
| flat Couette | 0.8632 | 0.7706 | **1.6337** | 52.8% |
| flat Poiseuille | 0.0014 | 0.0014 | **0.0028** | 50.2% |
| flat boundary (contact) | 25.3508 | 16.2093 | **41.5601** | 61.0% |
| flat asperity load (N) | 471.7 | 324.6 | 796.4 | 59.2% |
| **piece total (W)** | **34.78** | **20.97** | **55.75** | 62.4% |

Four readings, none of which the total could have given.

**The bush is a rubbing contact, not an oil film.** Boundary friction is 11.02 + 41.56 =
**52.58 W of 55.75 W, or 94.3%**. The whole hydrodynamic apparatus of this revision -- two
Reynolds solvers, cavitation, the gas boundary, the Poiseuille shear -- accounts for 3.2 W of
the bush loss directly. Its real work is setting the separations that decide the asperity load,
which is a different and much less direct claim than "the film carries the loss".

**That 94% is linear in `FLAT_BOUNDARY_COEFF = 0.10`, an assumed constant.** It is the largest
single lever in the model after the cavitation floor, and unlike the floor it has never been
swept. Section 8 lists it as open; this measurement is the argument for closing it.

**The curved film is pressure-driven, and by a wider margin than 6.11 showed.** Its Couette
term is **0.053 W** against 1.484 W of Poiseuille -- a factor of **28**. The lumped `h_min`
form the friction loop used before 6.11 put curved Couette near 1.0 W, so it was overstating
that term by roughly twenty times while the pressure-driven term it omitted was larger still.

**IN loses more than OUT, 62% against 38%**, and the flat film loses far more than the curved
one although the curved one is where the surfaces actually touch. Both look wrong until the
boundary term is written out. It is `mu_b * N * u`, so it depends on the **load** the
asperities carry and the **speed** they rub at -- and on neither how often the surfaces close
nor how hard they press where they do.

| | asperity load | sliding speed | loaded area | contact pressure | boundary loss |
|---|---|---|---|---|---|
| curved IN | 471.5 N | 0.173 m/s | 87.8 mm² | 5.4 MPa | 8.08 W |
| curved OUT | 183.1 N | 0.173 m/s | **4.9 mm²** | **37.3 MPa** | 2.93 W |
| flat IN | 471.7 N | 0.540 m/s | 250.5 mm² | 1.9 MPa | 25.35 W |
| flat OUT | 324.6 N | 0.539 m/s | 250.5 mm² | 1.3 MPa | 16.21 W |

**Flat against curved is the sliding speed.** The loads are comparable -- 796 N flat against
655 N curved, a factor of 1.22 -- but the flat pad slides along the fixed vane at 0.540 m/s
while the curved piece nearly co-rotates with the rotor groove and slides at 0.173 m/s. The
speed ratio is 3.12, the load ratio 1.22, and their product 3.80 against a measured loss ratio
of 3.77.

**Closing is not the same as being loaded.** Greenwood-Tripp carries load from `Lambda < 4`,
that is from `h < 2.12 um`, so a film can take the whole load without ever touching. The flat
pads do exactly that: they never close (thinnest 0.759 um, `Lambda = 1.43`) and yet **100% of
both pads sits inside `Lambda < 4`** across the whole cycle, carrying 796 N at 1-2 MPa over
250 mm². The curved OUT arc does close, on 42.8% of crank angles -- but into 4.9 mm², a
narrow, hard edge contact at 37.3 MPa carrying only 183 N.

**And that is why IN outweighs OUT**, which the split raised and could not answer. It is the
*direction* of each piece's eccentricity relative to its own land:

| | eccentricity ratio | e direction from land centre | gap across the land |
|---|---|---|---|
| IN | 0.978 | **+21.7°** (into the land) | 0.66 - 17.6 um |
| OUT | 1.660 | **-97.3°** (nearly perpendicular) | 0.36 - 68.2 um |

IN is pushed roughly *at* its land, so the land goes uniformly thin and 87.8 mm² of it takes
load. OUT is pushed nearly sideways to its land -- along the vane, until the land's chamber-side edge
stops it, which is the "capture" condition of 6.2 -- so only that edge grazes. OUT is deeper
into contact and carries less than half the load, because it is contacting a corner.

## 6.11 Half of the wall shear was missing, and the power was a different model from the force

The shear stress at a film wall has two parts, because the velocity profile does:

```
u(y) = U y/h + (dp/dx)(y^2 - h y)/(2 mu)
tau(y=0) = mu U/h - (h/2) dp/dx      (the stationary wall)
tau(y=h) = mu U/h + (h/2) dp/dx      (the wall moving at U)
```

Only `mu U/h` was modelled, on all four bush films. The omission is harmless where entrainment
dominates and wrong where pressure does, and the two films sit on opposite sides of that line:
the flat pad slides along the vane at 0.54 m/s, while the curved piece **nearly co-rotates with
the rotor groove** — piece spin 0.00–0.06 rad/s against a rotor swing of 21.7 rad/s, so the
relative slide is only 0.17 m/s. The curved film is squeeze- and pressure-driven, which is the
same finding as the −566 MPa diagnosis in Section 2, seen from the friction side.

**Which wall the piece is decides the sign, and the two films differ.** The rotor groove sweeps
past the curved face, so there the piece is the *stationary* wall and takes the minus; the flat
pad slides along a vane fixed in the cylinder, so there the piece is the *moving* wall and takes
the plus. The Couette term is identical in both cases, so nothing in the model had ever
exercised this convention. It is pinned by tests rather than by inspection
(`tests/test_poiseuille_shear.py`).

The dissipation gains a matching term, with no cross term:

```
integral over y of mu (du/dy)^2  =  mu U^2/h  +  h^3 (dp/dx)^2 / (12 mu)
```

### The power was not computed from the same film as the force

Chasing this exposed something larger. The friction loop **re-derived** what the film solvers
had already produced, and every re-derivation had drifted from what the equations of motion
used:

| | friction loop | equations of motion |
|---|---|---|
| viscous loss | `mu u^2 / h_min` over the whole span | solvers' `integral dx/h` |
| flat asperity load | `shift - side*x` | `shift - side*x - wet_offset*phi_k` |
| curved asperity load | integrated a second time | from the piece evaluation |

The comment above the tangential assembly claimed all four terms shared expressions with the
loop "so power and force cannot drift apart". For the boundary terms that was true. For the
viscous ones it was not, and it was stating an intention as a fact. This is the third instance
of one failure mode in this revision — a term present in the power and absent (or different) in
the forces — after the tangential forces of 6.9 and the OUT friction sign, which `u^2` hid.

The fix is structural, not arithmetic: the loop now **reads** `couette_dissipation_w`,
`poiseuille_dissipation_w` and the asperity loads from the one evaluation that the EOM also
used. `rotor_bush_dynamics` no longer names a viscosity at all, and a test asserts both that
and single call sites for the two contact integrators, so the re-derivation cannot come back.

### A-B (converged production orbit, cavitation floor 0 MPa absolute)

| channel | before | after | change |
|---|---|---|---|
| curved | 11.802 | 12.555 | +6.4 % |
| — of which Poiseuille | — | **1.484** | new |
| flat viscous (Couette) | 1.904 | **1.634** | **−14.2 %** |
| — flat Poiseuille | — | 0.003 | new |
| flat boundary | 41.487 | 41.560 | +0.2 % |
| **bush total** | **55.193** | **55.752** | **+1.0 %** |
| seal | 6.809 | 6.807 | −0.0 % |
| journal | 10.127 | 10.127 | 0.0 % |
| peak eccentricity ratio | 2.0702 | 2.0710 | +0.04 % |
| minimum curved separation | −0.2508 um | −0.2508 um | unchanged |

Read this as a **loss-accounting correction, not a dynamics one**. The kinematics do not move,
and they were not expected to: the piece attitude is set by the flat film's pressure moment
(0.675 N·m), the curved boundary friction (0.369 N·m) and the flat asperity moment (0.315 N·m),
against a curved viscous shear moment of 0.0016 N·m — the term this section adds to is three
orders down in that balance. The +1.0 % on bush loss sits **inside the trajectory noise floor**
of 0.6–2.8 % (Section 6.3), so the total is not the result. The result is that the two
components now exist and are reported separately, and that the power and the forces are one
model of one film.

The flat film's −14.2 % is the largest single number here and it is not the new physics at all:
it is the `h_min` → `integral dx/h` correction, which had been overstating that channel.

## 6.10 The film ends at the contact, rather than being held open through it

The point-wise floor of 6.6 kept `h` at 0.05 um wherever the surfaces had closed, so Reynolds
kept solving there. That is the objection a "clamp at the cavitation pressure" would raise
against it: where the film has closed there is no film, and a fictitious one carries pressure
it cannot have. Cavitation is handled by prescribing the pressure over a region Reynolds does
not apply to; contact deserves the same treatment, not a repaired thickness.

Measured on the production orbit, the closure is smaller and better-behaved than that framing
suggests:

| | closes | how much | where |
|---|---|---|---|
| curved IN | 0 / 180 angles | — | — |
| curved OUT | **76 / 180** (42.2%) | **1 node of 121, always** | the arc's **start**, always |
| flat | 0 / 180 | — | (min separation 0.76 µm) |

The closure is at the **boundary**, never interior. That decides the treatment. The film's
domain is narrowed to `h >= _MIN_FILM_M` (`open_film_interval`), which for a boundary closure
is just moving the endpoint inward; the arc stays contiguous and the gas-pressure boundary
condition applies at the new end unchanged. It is Swift-Stieber's free boundary applied to
contact rather than to cavitation — the film ends where it ends, not where the land does.

**Only the film narrows.** Greenwood-Tripp is defined at and below zero separation and keeps
the full land, which is the entire point: the load the film gives up at the closure is the
load the contact picks up. Narrowing both would leave the closed stretch carrying nothing.

`_MIN_FILM_M` changes meaning rather than disappearing. It is now the **closure threshold** —
where the arithmetic stops — and the solver's `min_film_m` drops to zero so that a closed film
reaching it *raises* instead of being quietly repaired. That guard is now a real assertion.
The reported minimum curved **separation** is computed over the full land, not the narrowed
arc, or it would saturate at the threshold and stop being the wear-margin number it exists to
be.

Two regimes are refused outright rather than approximated: a closure that splits the arc in
two, and one that swallows it whole. Neither is reachable on the production orbit, and a
silent fallback would do the most damage precisely when the model left the regime it was
verified in.

### Effect: none that survives the noise floor

| channel | floor | domain |
|---|---|---|
| bush curved film | 11.680 W | 11.802 W |
| bush flat film | 43.364 W | 43.391 W |
| **bush subtotal** | **55.044 W** | **55.193 W** (+0.27%) |
| rotor-cylinder seal | 6.808 W | 6.809 W |
| crank-pin journal | 10.126 W | 10.126 W |
| **compressor total** | **71.978 W** | **72.128 W** (+0.21%) |
| mean asperity load | 790.5 N | 791.0 N |
| eccentricity ratio | 2.071 | 2.070 |
| min curved separation | −0.248 µm | −0.251 µm |

Inside the few-percent trajectory noise floor (6.3), and that is the expected answer rather
than a disappointment: the floor was already blocking that face to within `(0.05/1)^3 ~ 1e-4`,
so there was never much for the change to move. **The reason to make it is the reasoning, not
the number** — 0.05 µm is a numerical constant and a domain boundary is physics, and a model
whose regularisation is indistinguishable from its physics is one nobody can audit.

Also worth recording: this is what finally made the degenerate configuration fail loudly.
`gas_film_boundary` without `flat_mixed_lubrication` gives the piece the full gas load and no
contact to carry it; with the thickness clamp it produced numbers, and with the film ending at
the contact it raises. The integration test that compared those two configurations now pairs
the flags, as the modelling ladder already did.

## 6.9 The piece equations of motion had no tangential force in them at all

Every force in the piece EOM was a pressure normal: curved film, flat film, asperity contact,
gas patches. The four friction terms — flat Couette drag, flat boundary friction, curved
Couette drag, curved boundary friction — were computed for their **power** and then discarded.
They were never fed back as forces.

That matters because of *which* axis they act on. The piece slides along the vane, and that is
the axis it travels out on, to the land's chamber-side edge (6.5). Along that axis the piece had no
resistance whatsoever: the flat film cannot resist sliding (its normal is perpendicular to it),
the gas patches are pressure normals, and the friction that could resist it was being thrown
away. The measured 45.4 µm eccentricity was a piece running to a geometric stop with nothing
opposing it.

Two of the four terms needed a force to exist before they could be applied:

- **`ArcFilmForce.shear_force_{x,y}_n`.** The Couette traction was reported only as a moment,
  which is what a full-journal treatment does — and correctly, *if* the journal is closed and
  concentric, because then the tangents sweep a full turn over a film that weights them
  equally and the resultant cancels. This film has neither property. The land is 86.5°, and it
  runs eccentric, which correlates `1/h` with the tangent and breaks the cancellation on its
  own. A test asserts both halves of that.
- **`SliderFilmForce.shear_force_n`.** Integrated as `μ U H ∫ds/h` rather than evaluated at one
  thickness: the pad is a wedge and the shear lives in `1/h`, so a converging pad drags harder
  than a parallel one of the same mean film.

`_curved_asperity_contact` also now returns the **distributed** load `∫p dA` alongside its
resultant. Friction is carried by every element of the contact whichever way its normal points,
so the radial cancellation that shrinks the resultant says nothing about how much friction
there is. In this geometry the distinction turns out to be worth a few parts in 10⁵ — GT's
`(4-H)^6.804` confines the contact to a patch far narrower than the land — and a test records
that, so the choice is not later "fixed" in the expectation of a change.

### The integrator stalled, and the reason is physical

The first coupled run failed outright: *"Required step size is less than spacing between
numbers."* Coulomb friction is discontinuous at zero sliding speed and both sliding pairs
reverse twice a revolution; at ~870 N of asperity load the flat pad's boundary friction steps
by `2 μ_b F_asp ≈ 175 N` across each reversal. A stiff BDF integrator cannot cross that.

Regularised with `v / hypot(v, v_ref)` — equal to `sign(v)` to within `v_ref/|v|`, linear
through zero, the same shape as the seal contact's existing Hertz smoothing. Reference speeds
are ~0.1 % of each pair's peak (1 mm/s against a 0.86 m/s slide; 0.01 rad/s against a 34 rad/s
sweep), so away from the reversals this is not a model change.

### Effect: the friction relieves the flats and loads curved OUT

> **Corrected.** The figures first published here were measured with the OUT piece's flat
> friction pointing the wrong way — it drove that piece instead of resisting it (`0693c92`,
> and see the correction note below). The table is the corrected measurement; the numbers the
> `f353efc` commit message quotes are the superseded ones.

| channel | before | after | |
|---|---|---|---|
| bush curved film | 11.194 W | 11.680 W | +4.3% |
| bush flat film | 48.195 W | **43.364 W** | **−10%** |
| — of which boundary | 46.252 W | 41.461 W | −10% |
| — of which viscous | 1.944 W | 1.903 W | −2.1% |
| **bush subtotal** | **59.390 W** | **55.044 W** | **−7.3%** |
| rotor-cylinder seal | 7.533 W | 6.808 W | −9.6% |
| eccentricity ratio | 2.137 | 2.071 | −3.1% |
| mean asperity load | 874.2 N | **790.5 N** | **−9.6%** |
| min curved separation | −0.141 µm | −0.248 µm | |
| min flat separation | 0.764 µm | 0.764 µm | |

(The "after" column also carries the flat contact moving onto the film's own grid, `a08df7e`,
which is worth −1.4% of the bush total on its own.)

The mechanism is the moment, not the force. The flat friction acts on the flat face, a
`flat_offset = 3.99 mm` lever from `O_p`, so ~87 N of boundary friction applies ~0.35 N·m to
the piece. That tilts it, which changes the flat film's wedge, which changes how much load the
film can carry before the asperities take over. Hence a *tangential* term moving a *normal*
load by a tenth.

### The correction: the OUT piece's friction had the wrong sign

The mirror between the two pieces is `x → −x`, so a quantity **across** the vane is mirrored
and one **along** it is not. `f353efc` pointed the friction along the piece's own tangent
`t = (−sin, cos)(arc_center)`, which flips between the pieces because `arc_center` carries a
0/π base — while the magnitude it multiplies is signed against `vy_k`, a world quantity,
since the vane is fixed along +y and both pieces slide on it the same way. On OUT the product
reversed.

It is worth being precise about why this passed. On the IN piece `side = +1`, so the wrong
formula and the right one **agree**; only OUT distinguishes them. The test added with the
original commit exercised `_flat_film_on_piece`'s solver-level sign and never reached the EOM
assembly, so nothing looked at OUT at all. The replacement builds the direction from geometry
— minus the unit slide velocity projected into the pad plane — and runs both pieces.

The normal force is not affected and was not changed: `cos(arc_center)` **is** the mirror
there, correctly, which is exactly what made the wrong generalisation to the tangent look
reasonable. That asymmetry is now stated next to both.

Load sharing (6.7), all three states side by side:

| film | piece | | baseline | + floor | + tangential |
|---|---|---|---|---|---|
| curved | IN | Λ median | 1.60 | 1.34 | 1.27 |
| | | boundary angles | 5.0% | 17.8% | 6.7% |
| | | asperity share | 23.8% | 31.5% | 30.5% |
| curved | OUT | Λ median | 0.40 | 0.37 | **0.67** |
| | | boundary angles | 64.4% | 66.1% | **55.6%** |
| | | full-film angles | 3.3% | 2.2% | **32.2%** |
| | | asperity share | 14.7% | 15.0% | 16.7% |
| flat | IN | Λ median | 2.07 | 1.84 | 1.88 |
| | | asperity share | 15.2% | 36.1% | **31.5%** |
| flat | OUT | Λ median | 2.56 | 1.68 | 1.73 |
| | | asperity share | 4.7% | 31.5% | **29.2%** |

This is a redistribution, not a uniform relief, and it does not fall where the superseded
measurement said. Both flats are relieved a little (asperity share down 4.6 and 2.3 points
from the floor-only state) and curved IN comes back out of boundary contact (17.8 → 6.7% of
its angles). The large move is on **curved OUT**, and it is an improvement rather than the
worsening first reported: its boundary angles fall 66.1 → 55.6%, its median Λ nearly doubles
from 0.37 to 0.67, and it now spends a third of the cycle above Λ = 3 against 2.2% before.

That reversal is the sign fix. With OUT's flat friction driving the piece, it was being pushed
along the vane and harder into the land; resisting it instead lets that film open up. The
asperity share barely moves (15.0 → 16.7%) because the load simply arrives at different crank
angles.

These are 3–30 point moves in quantities that trajectory noise cannot touch — the noise floor
is a few percent on the friction total (6.3), and nothing here rests on a difference that
small. The curved-OUT full-film column (2.2 → 32.2%) is the largest single move in the table
and the one the superseded measurement got backwards.

## 6.8 The cavitation floor: a constant, matching the reference analysis

The floor was `min(recess, chamber)` — the lowest pressure the film is connected to. On the
OUT piece that varies with crank angle, 0.82 → 3.24 MPa, and justifying it needs the film's
dissolved-gas content to re-equilibrate with its boundary within a revolution. It cannot:
diffusion across a 30 µm film is 0.9–9 s against a 33.3 ms cycle, two to three orders out. The
oil carries the composition of wherever it last equilibrated, so the floor has to be constant.

Which constant is a real open question, and this is not the project to answer it. **T02**
(Tanaka, Nakahara, Kyogoku, Toyama 2002, Purdue ICEC 1534) is the reference analysis of this
exact bush/blade pair and clamps the negative lobe at zero with discharge running to 5 MPa;
**J08** (Trans. JSRAE 25(4) 375–382) is the measurement we validate against. Using the
reference's own treatment removes a term from that residual that is method rather than
physics. So: `BUSH_CAVITATION_PRESSURE_PA = 0.0`, absolute, both bush films.

It is a **lower bound, not an estimate**. Zero absolute is below the oil's vapour pressure
(POE at 60–90 °C is under 1 kPa), and the faithful value is the saturation pressure of the
oil/R410A mixture, which is higher. Shen & Khonsari (Tribology Letters 2013) measured
`p_cav ≈ 30 kPa` against a 101 kPa ambient and attribute it to dissolved-gas supply rather
than to the surroundings — so what transfers is the *direction*, `p_cav < p_ambient`, not the
magnitude, which was air in oil at atmosphere. Note also that "ambient" in that literature
means the pressure surrounding the film, not atmosphere; read that way, the rule this replaces
*is* the textbook "clamp at ambient", and Shen & Khonsari is precisely the paper arguing that
rule is wrong. The journal film keeps its own ambient floor, where both ends genuinely sit at
the 4.0 MPa crank side and "the pressure it is connected to" is unambiguous (PHYSICS.md 4.10).

### Effect — larger than expected, and it moves the regime

| channel | before | after | |
|---|---|---|---|
| bush curved film | 8.903 W | 11.194 W | +26% |
| bush flat film | 15.228 W | **48.195 W** | **+217%** |
| — of which boundary | | 46.252 W | 96% of the flat |
| — of which viscous | | 1.944 W | |
| **bush subtotal** | **24.131 W** | **59.390 W** | **+146%** |
| rotor-cylinder seal | 7.530 W | 7.533 W | 0.0% |
| eccentricity ratio | 1.867 | 2.137 | +14% |
| mean asperity load | 272.2 N | **874.2 N** | **+221%** |
| min curved separation | −0.112 µm | −0.141 µm | |
| min flat separation | (not reported) | 0.764 µm | |

The direction is straightforward: the Gümbel floor sets the pressure over the cavitated
stretch, so dropping it from 0.82–3.24 MPa to zero removes that much upward force from the
film. The piece is pressed harder onto the vane and the asperities take up the difference.

The size is not obvious, though, and the load-sharing table (6.7) shows why it matters — the
floor moved the **flat films out of full film altogether**:

| film | piece | Λ median | full-film angles | asperity share |
|---|---|---|---|---|
| curved | IN | 1.60 → **1.34** | 31.1% → 21.7% | 23.8% → 31.5% |
| curved | OUT | 0.40 → 0.37 | 3.3% → 2.2% | 14.7% → 15.0% |
| flat | IN | 2.07 → **1.84** | 0% → 0% | 15.2% → **36.1%** |
| flat | OUT | 2.56 → **1.68** | **41.7% → 0%** | 4.7% → **31.5%** |

Flat OUT spent 42% of its cycle in full film and now spends none; both flats sit entirely in
the 1–2 mixed band. Curved OUT barely moves because it was already boundary-dominated — it had
nothing left to give. This is the model becoming substantially more boundary-lubricated, and
it is worth saying plainly that the resulting 59.4 W is well above the ~13.6–19.7 W that Pan's
swing-rod-bush loss scales to (Section 6, quoted for scale, not as a target).

### The standing uncertainty: all four floors on converged orbits

The choice above is defended by argument (a timescale, and a reference paper). What it is
*worth* is a measurement, and until now that measurement lived only in
`results/data/orbit/loss_by_cavitation_floor.dat` and was never written down. Four floors, each
integrated to a converged orbit (`scripts/measure_cavitation_floors.py`, production
configuration, current physics):

| floor | curved | flat | **bush** | seal | journal | total | F_asp | ecc ratio |
|---|---|---|---|---|---|---|---|---|
| **0 MPa absolute** (shipped) | 12.555 | 43.197 | **55.752** | 6.807 | 10.127 | 72.686 | 796 N | 2.071 |
| `min(recess, chamber)` (former) | 10.252 | 13.268 | **23.519** | 7.190 | 10.116 | 40.825 | 253 N | 1.821 |
| 4.0 MPa (the crank side) | 7.170 | 7.358 | **14.528** | 7.243 | 10.114 | 31.885 | 118 N | 1.875 |
| no clamp at all | 19.923 | 81.550 | **101.473** | 6.143 | 10.146 | 117.761 | 1495 N | 2.155 |

Three things follow, and they matter more than any single number above.

**The floor is the dominant uncertainty in this model, by a wide margin.** Bush loss spans
14.5 → 101.5 W across the four, a factor of **7.0**; compressor total spans 31.9 → 117.8 W, a
factor of 3.7. Every other correction in this revision is small beside it — the Poiseuille
shear of 6.11 moved the bush total 1.0%, the trajectory noise floor is 0.6–2.8%. Quoting bush
loss to three figures without saying which floor produced it says almost nothing.

**The shipped figure is an upper bound, not a best estimate.** Zero absolute is a *lower bound*
on `p_cav` (6.8 above), and loss rises monotonically as the floor falls: a lower floor means
less upward force over the cavitated stretch, so the piece is pressed harder onto the vane and
the asperities take more. The faithful `p_cav` — the saturation pressure of R410A dissolved in
the oil at 4 MPa — is higher than zero, so the faithful loss is **below** 55.8 W, somewhere
between it and the 23.5 W of the former rule. Read 55.8 W as a ceiling.

**"No clamp" converges.** It was predicted not to, on the grounds that the IN curved load
reverses sign; the run completes and lands at 101.5 W. So it fails on physics (−424 MPa
absolute, impossible at 97/360 states) rather than on numerics, which is the stronger reason to
reject it — and it is recorded here because the prediction was wrong.

## 6.7 Load sharing by lubrication regime

Sections 6.4-6.6 each moved the friction total, but the total does not say whether the
*mechanism* changed — a piece can lose the same watts while the load moves from the oil onto
the asperities. `scripts/measure_load_sharing.py` measures that split directly: it re-runs the
production orbit with a `film_probe`, re-derives both load paths from the exact arguments the
solver saw, and bins them by the film parameter `Λ = h/σ` (true separation, before the
`_MIN_FILM_M` floor). Baseline, current code, σ = 0.530 µm:

| film | piece | Λ band | angles | F_film | F_asp | asperity share |
|---|---|---|---|---|---|---|
| curved | IN | <1 boundary | 5.0% | 902 N | 884 N | **49.5%** |
| | | 1-2 mixed | 52.2% | 1104 N | 595 N | 35.0% |
| | | 2-3 mixed | 11.7% | 1249 N | 11 N | 0.9% |
| | | >3 full film | 31.1% | 1189 N | 0 N | 0.0% |
| | | **cycle** | | **1137 N** | **356 N** | **23.8%** |
| curved | OUT | <1 boundary | **64.4%** | 906 N | 240 N | 21.0% |
| | | 1-2 mixed | 31.7% | 920 N | 21 N | 2.2% |
| | | 2-3 mixed | 0.6% | 2212 N | 0.7 N | 0.0% |
| | | >3 full film | 3.3% | 1429 N | 0 N | 0.0% |
| | | **cycle** | | **935 N** | **162 N** | **14.7%** |
| flat | IN | 1-2 mixed | 1.7% | 1312 N | 229 N | 14.9% |
| | | 2-3 mixed | **98.3%** | 1280 N | 229 N | 15.2% |
| | | **cycle** | | **1281 N** | **229 N** | **15.2%** |
| flat | OUT | 1-2 mixed | 38.9% | 946 N | 131 N | 12.1% |
| | | 2-3 mixed | 19.4% | 1066 N | 3.5 N | 0.3% |
| | | >3 full film | 41.7% | 1150 N | 0 N | 0.0% |
| | | **cycle** | | **1054 N** | **52 N** | **4.7%** |

`Λ` span over the cycle: curved IN 0.96-17.2 (median 1.60), curved OUT **-0.21**-28.3 (median
0.40), flat IN 1.99-2.26, flat OUT 1.10-8.58.

Three things this makes visible that no scalar did:

1. **The four films are in four different regimes**, and three of them *change regime within
   one cycle*. Curved IN spends 5% of its angles in boundary contact and 31% in full film;
   flat OUT is 39% mixed and 42% full film. Only flat IN is steady — 98.3% of its cycle sits
   in one band, `Λ` moving over the whole revolution by 0.27.
2. **Curved OUT is the loaded one**: 64.4% of its angles are below `Λ = 1`, median 0.40. It is
   the film the chamber-side opening-edge capture (6.5) presses, and the only one whose true separation goes
   negative.
3. **Asperity share is a boundary-band phenomenon, not a cycle-wide one.** Curved IN carries
   half its load on the asperities in the boundary band but 0.9% in the 2-3 band; the cycle
   mean, 23.8%, is an average over regimes that share almost nothing. Quoting the cycle number
   alone hides that.

Point 3 is the reason this table exists: it is the baseline against which the piece-EOM
tangential forces are judged. Those forces act along the vane, which is the axis the piece
runs away on, so the question they have to answer is whether the **regime** moves — not
whether the watts move, which trajectory noise alone can do by a few percent (6.3).

## 6.6 The film solver and its contact were reading different surfaces

The Greenwood-Tripp contact went in to replace a hard clamp, so why did the clamp survive
alongside it? Because the two stop different things. GT replaced the clamp as the **load
path**: before it, nothing pushed back on the piece and the clamp merely hid the result. But
`arc_film_force` still raises on `h <= 0` -- Reynolds is undefined once the surfaces close --
so *some* regularisation has to stay.

The one that stayed was the wrong shape. `_MAX_ARC_ECC_RATIO` scaled the **whole
eccentricity vector** once `|O_p - O_h|` passed 0.99 of the gap, which moves `h(beta)` at
every `beta`. The contact meanwhile read the unmodified state. For the same two surfaces at
the same instant, the film solved one geometry and the contact another. The flat pad had the
same split: `_MIN_FLAT_FILM_FRACTION` clamped its approach and tilt, while
`_flat_asperity_contact` built `h(s)` from the raw pair.

### The guard was answering a question the model had stopped asking

A state condition (`|e| > 0.99 c`) and a domain condition (`min h(beta) <= 0`) are the same
thing on a full journal bearing. On a partial arc they are not, and section 6.5 made the arc
partial: the film now lives on the sealing land, and the piece travels toward the groove's
**openings**. So it sits 1.5 gaps off the groove centre while the land beneath it still
carries oil. Measured over a converged cycle, on each film's own wetted domain and with the
true state:

| film | piece | median | minimum | `h <= 0` | guard fired |
|---|---|---|---|---|---|
| curved | IN | 1.086 um | 0.498 um | 0.0% | 1.1% |
| curved | **OUT** | 0.134 um | **-0.144 um** | **40.0%** | **98.3%** |
| flat | IN | 1.099 um | 1.058 um | 0.0% | -- |
| flat | OUT | 1.344 um | 0.686 um | 0.0% | -- |

The flat pad never closes at all, so its clamp was pure overhead. The curved film on OUT does
close, but on 40% of the cycle rather than the 98.3% the guard acted on, and never by more
than 0.144 um -- 0.27 sigma, well inside elastic asperity contact.

### One floor, applied where the film has actually closed

> **Superseded.** The point-wise floor described here was itself replaced (section 6.10): the
> curved film's **domain** now ends at the contact instead of its **thickness** being held
> open. Everything below about the two guards and why they had to go still stands; only the
> replacement changed.

Both guards are replaced by `_MIN_FILM_M = 0.05 um`, applied to the film **point by point**:

    film = maximum(clearance - (e_x cos beta + e_y sin beta), _MIN_FILM_M)

Nothing else is touched. The eccentricity, approach and tilt reach the solver unmodified, so
`_curved_asperity_contact` -- same `ecc`, same arc, same grid -- now computes an identical
`h(beta)`, and `_flat_asperity_contact` an identical `h(s)`. The tests assert that equality
directly, and that the floor changes the array only where the film has closed.

Reporting is split to match: `minimum_curved_film_m` is the film **solved** (it saturates at
the floor and stops being a measurement), and `minimum_curved_separation_m` is the **true**
separation, which is the wear-margin number and may be negative.

### The claim section 5 made, now actually run

Section 5 measured the guard's sensitivity with the contact model **off** and then concluded
that with it on "none of it depends on the guard". That run was never done. Here it is, GT
contact on, the same 3-option configuration:

| `_MAX_ARC_ECC_RATIO` | bush W | flat W | min curved film | F_asp | ecc |
|---|---|---|---|---|---|
| 0.95 | 20.717 | 11.426 | **1.5000 um** | 198.1 N | 1.778 |
| 0.99 | 21.919 | 14.685 | 0.5681 um | 260.6 N | 1.782 |
| 0.999 | 22.134 | 14.701 | 0.5670 um | 261.3 N | 1.784 |

It is not independent of the guard. Bush loss moves 6.8%, the flat film 29%, the asperity
load 32%, and the minimum curved film 165% -- and at 0.95 that minimum is *exactly*
`30 um x 0.05`, the guard value itself rather than a result. Much weaker than the 79% with
the contact off, but "none" was wrong.

The same sweep on the point-wise floor, over a 10x range:

| `_MIN_FILM_M` | bush W | flat W | min curved separation | F_asp | ecc |
|---|---|---|---|---|---|
| 0.02 um | 24.482 | 15.205 | -0.1121 um | 271.8 N | 1.867 |
| 0.05 um | 24.131 | 15.228 | -0.1120 um | 272.2 N | 1.867 |
| 0.10 um | 24.543 | 15.208 | -0.1121 um | 271.9 N | 1.867 |
| 0.20 um | 23.573 | 15.218 | -0.1128 um | 272.1 N | 1.867 |

Every kinematic quantity is now flat: the separation moves 0.7%, the asperity load 0.15%,
the flat film 0.15%, and the eccentricity ratio not at all to four figures. Bush loss spans
4.1% but **non-monotonically** (24.48, 24.13, 24.54, 23.57), which is the trajectory
sensitivity of section 6.3 rather than a dependence on the floor -- a last-bit perturbation
moves it by as much. So the claim section 5 wanted to make is true of the floor, and was not
true of the guard it replaced.

### Effect

| channel | before | after | |
|---|---|---|---|
| bush curved film | 7.234 W | 8.903 W | +23% |
| bush flat film | 14.685 W | 15.228 W | +3.7% |
| **bush subtotal** | **21.919 W** | **24.131 W** | **+10%** |
| rotor-cylinder seal | 7.531 W | 7.530 W | 0.0% |
| eccentricity ratio | 1.782 | 1.867 | |
| mean asperity load | 260.6 N | 272.2 N | +4.5% |
| min curved **separation** | (not reported) | **-0.112 um** | |

## 6.5 The sealing land belongs to the rotor, and the piece was riding on nothing

The curved film runs on the sealing land: the full-height rotor material left between the
groove's two openings, the chamber-side opening to the chamber and the crank-side channel inward. Both
openings are cut in the **rotor**, so the land turns with the rotor's +-10.37 deg swing.
The pieces do not -- the vane grips them and they hold their attitude to within 0.055 deg.

The code had the land pinned to the *piece*. The angular width was then a constant, exactly
86.5000 deg at every crank angle, while the flat film in the same model already recomputed
its wetted length every angle (11.470 ... 11.940 mm). That was an inconsistency inside one
model, not a missing feature.

Written from the rotor instead:

    IN  land = [phi - (180 - 45.0), phi - 48.5]
    OUT land = [phi + 48.5,         phi + (180 - 45.0)]

At the reference attitude `phi = 90 deg` these give [-45.00, +41.50] and [+138.50, +225.00]
-- exactly the constants the module used to hard-code. The old pair was this formula frozen
at one attitude; the 41.5 deg was never independent, it is 90 - 48.5.

What the film sees is the land **intersected with** the piece face, which handles both
mismatches at once: the land running off the end of the piece (rotor material with no bush
under it) and the piece face running past the land (bush over an opening). Measured over
the cycle, against PHYSICS.md 3.3:

| | at swing 0 | at +10.37 deg | at -10.37 deg |
|---|---|---|---|
| wetted arc | 86.50 deg | 86.50 deg | **84.18 deg** |

PHYSICS.md 3.3 gives 84.07 deg for the narrowed span; the 0.11 deg is entirely its 52.93 deg
half-face against the 53.05 deg the code derives from the fillet. Only the crank end ever
runs off -- the chamber end reaches 51.87 deg against a 53.05 deg half-face -- and where it
does it overhangs the piece's fillet, past which is the crank-side channel, so that end keeps
the crank-side pressure it already had.

### The gas strips move much more than the film does

| | before | after |
|---|---|---|
| wetted arc | 86.50 deg fixed | 84.15 ... 86.50 deg |
| chamber-side strip | 11.55 deg fixed | **1.16 ... 21.86 deg** |
| crank-side strip | 8.05 deg fixed | 0.00 ... 18.45 deg |
| gas load on the piece | 113 / 91 N mean | 19 ... 294 N (IN), 6 ... 288 N (OUT) |

The film area barely breathes; the gas-exposed area swings by a factor of nineteen. That is
why section 6.4 had to come first -- the strips had to be carried before this could show.

### Contact cannot happen where the rotor has an opening

Two things still integrated over the whole 106.11 deg piece face rather than the land: the
Greenwood-Tripp contact, and the Couette shear (`arc_length = 2 r half_arc`). Off the land
the groove is open. There is no wall to touch, and the piece faces gas, whose viscosity is
three orders down. Both now run on the same wetted arc the film does.

That correction, not the sweep, is what moves the answer:

| step | bush loss | | mean asperity load |
|---|---|---|---|
| section 6.4 result | 10.462 W | | 69.2 N |
| + land sweeps with the rotor | 10.597 W | +1.3% | 83.6 N |
| + contact only on the land | 21.941 W | **+107%** | 260.6 N |
| + shear only on the land | 21.919 W | -0.1% | 260.6 N |

The mechanism is visible in the separation on the land itself:

| | section 6.4 | after |
|---|---|---|
| OUT land separation, median | 4.797 um | **0.134 um** |
| OUT land separation, minimum | 2.692 um | -0.144 um |

The piece had been **floating 4.8 um clear of the land**, held off by contact pressure
against parts of the groove that are not there. Remove that and it settles onto the land at
about 0.1 um and runs in mixed lubrication, which is what a sealing land is for. The loss
rises because the piece is now actually sealing rather than hovering.

### Effect

| channel | before | after | |
|---|---|---|---|
| bush curved film | 6.062 W | 7.234 W | +19% |
| bush flat film | 4.400 W | 14.685 W | +234% |
| **bush subtotal** | **10.462 W** | **21.919 W** | **+109%** |
| rotor-cylinder seal | 7.536 W | 7.531 W | -0.07% |
| min curved film | 0.608 um | 0.568 um | |
| min flat film | 0.830 um | 0.686 um | -17% |
| mean asperity load | 69.2 N | 260.6 N | +277% |

The recompression angles are **not** carrying this. Where the chamber runs above the
3.24 MPa discharge port -- the phase `chambers.py` documents as an upper bound because
leakage is neglected -- is 4.4% of the cycle and 6.8% of the gas load.

### What the eccentricity ratio does and does not mean

The piece centre now sits **1.78 groove clearances** off the groove centre, up from 1.37,
and the arc-film eccentricity guard `_MAX_ARC_ECC_RATIO` binds on the OUT piece for 98.3%
of the cycle. That fraction is unchanged by this commit -- it was already 98.3% in section
6.4 -- but the ratio itself needs reading correctly.

It is measured from the **groove centre**, over the full circle. The piece only ever meets
the groove on its land, and the direction it travels in is where the groove is **open**.
So a ratio above 1 is not interference: with the true, unguarded eccentricity the
separation on the land stays at 0.134 um median and -0.144 um at worst, which is 0.27
sigma of elastic asperity deflection. Nothing anywhere in the cycle reaches the
Greenwood-Tripp plastic-flow cap; the capped fraction of the contact load is 0.0%.

The guard is still worth naming, because the film solver sees the scaled eccentricity
rather than the real one, so the reported minimum curved film (0.568 um) is the guarded
value and the real land separation is thinner than it. Section 6.6 removes it for exactly
that reason.

## 6.4 The piece surface was not closed, and subtracting 4.0 MPa was hiding it

Every film pressure used to be measured from the 4.0 MPa crank side the piece is immersed in
and called "gauge", which it was not -- gauge means relative to atmosphere, forty times
lower. The wording caused real confusion, but the reference was the deeper problem.

Subtracting a constant from a pressure field is free, because `|n dA = 0` over a closed
surface. The piece surface was **not** closed. Its boundary is the cylindrical face, a
fillet, the flat, and the second fillet; only the sealing land of the face and the wetted
flat carried a term. Missing were:

| stretch | span | uniform 4.0 MPa gives |
|---|---|---|
| face, crank side | 8.05 deg | (-62, +71) N |
| face, chamber side | 11.55 deg | (-91, -99) N |
| fillet, chamber side | R0.5 | (+34, -67) N |
| fillet, crank side | R0.5 | (+34, +67) N |
| dry end of the flat | 0 ... 0.470 mm | up to (+39, 0) N |

Subtracting the crank side made most of them evaluate to zero, so the omission never showed.
Integrating absolute pressure over the same incomplete surface leaves **(86, 28) N**, 90 N
on a piece whose curved film carries a 367 N gas load -- a quarter of it, invented by the
bookkeeping. That is why the reference change and closing the surface are one commit: in
absolute pressure the omission cannot hide, so it has to be fixed.

Closing it needs no new discretisation. Under uniform pressure a contour segment's load
depends on its **endpoints alone**,

    F = -p H (dy, -dx),      M = (p H / 2) (|B|^2 - |A|^2)

so the R0.5 fillets never have to be meshed, only their two ends located. The same identity
is why a closed contour gives exactly zero: displacements and squared radii both telescope.

### What closing it required noticing

**The wetted flat is not the whole flat.** Near BDC the groove centre drops far enough that
the bottom of the flat overhangs the vane's tip round and stops carrying a film -- 0.470 mm
of 11.940 mm, on 16.2% of the cycle (`mochi.common.films.flat_contact_length_m`). The strip is
at the low-y, crank end on both pieces, and the film's own boundary condition at that end
is already the crank-side pressure, so the two join continuously.

**The wetted flat is not centred, either.** The solver builds its pad about `s = 0` from
`film = (clearance - approach) + s tilt`, and `approach` is measured at the flat's centre,
so a shortened pad was being solved as though it had been trimmed **equally at both ends**
rather than entirely at the tip end -- displacing it 0.235 mm. Putting `s = 0` on the
wetted centre is exactly a shift of the approach and of its rate, pure algebra from that
formula, needing nothing about what the tilt sign means. Its resultant then transfers to
`O_p` with a `-(D/2) side N` moment. Over one cycle:

| | pad kept centred | pad on the wetted centre | |
|---|---|---|---|
| bush flat film | 4.627 W | 4.400 W | -4.9% |
| bush subtotal | 10.677 W | 10.462 W | -2.0% |
| mean asperity load | 75.39 N | 69.16 N | **-8.3%** |

An 8.3% shift in the cycle mean from a 16% slice of the cycle is a much larger local one,
and the asperity load is what sets the minimum film.

**The flat film acts along the flat's normal, not along world x.** At the piece attitude
the two differ by a transverse component that the closure test sees immediately.

### Effect

| channel | before | after | |
|---|---|---|---|
| bush curved film | 4.090 W | 6.062 W | +48% |
| bush flat film | 2.206 W | 4.400 W | +99% |
| **bush subtotal** | **6.296 W** | **10.462 W** | **+66%** |
| rotor-cylinder seal | 10.999 W | 7.536 W | **-31%** |
| **modelled total** | **17.30 W** | **18.00 W** | +4% |
| min curved film | 0.577 um | 0.608 um | +5.4% |
| min flat film | 0.887 um | 0.830 um | -6.4% |
| mean asperity load | 24.9 N | 69.2 N | +178% |

The total barely moves; **where** it is spent does. The piece now carries the gas strips
(mean 113 N on IN, 91 N on OUT, peaking above 320 N), which changes its reaction on the
rotor groove and unloads the seal by nearly a third. +66% on the bush is twenty times the
few-percent sensitivity floor of section 6.3, so it is a real change and not a re-settling.

The cavitation floor was **transcribed unchanged** into absolute pressure,
`min(p_recess, p_chamber)`, so this comparison reads as "the surface was closed" and
nothing else. What the floor should be is section 6.5.

### The test

Uniform pressure on every face must leave zero net force and moment. What is left is
1.3e-5 of one face's load at `n_beta = 121`, and it is the trapezoid rule on the land, not
a face that went missing: halving the step quarters it (1.319e-5 / 3.297e-6 / 8.244e-7 at
121 / 241 / 481, against `dbeta^2 / 12` = 1.319e-5 / 3.297e-6 / 8.244e-7). A missing face
would leave a fixed fraction however fine the grid; the omission this replaced was 1e-1.
Offset invariance is tested the same way, on a genuinely loaded film.

## 6.3 The cycle average was double-counting its worst crank angle

Every average this document quotes is a plain mean over the final revolution, sampled with
`np.linspace(t_end - period, t_end, samples)`. Both ends of a period are the *same* crank
phase, so that phase carried twice its weight.

It is the worst one to double. The run starts at `grid[1]`, the first angle clear of the
seal-over seam, which is **5.96 deg** -- and the prescribed suction-chamber pressure peaks
there at **10.016 MPa**, its maximum anywhere in the cycle (the recompression residual,
which `chambers.py` documents as an upper bound because leakage is neglected). It is also
where the film pressures are most extreme: the uncapped -566 MPa in the cavitation study
sits at theta = 4 deg, in the same transient.

Sampling `samples` distinct phases instead (`mochi.common.rigid_body.cycle_sample_times`)
moves the production numbers by:

| | with the repeat | distinct phases | |
|---|---|---|---|
| bush curved film | 4.068 W | 4.090 W | +0.54 % |
| bush flat film | 2.197 W | 2.206 W | +0.43 % |
| **bush subtotal** | **6.265 W** | **6.296 W** | **+0.50 %** |
| rotor-cylinder seal | 11.138 W | 10.999 W | **-1.25 %** |

The seal is the single largest loss channel, so its -1.25 % is the one that matters. The
fix is also more *accurate*, not merely fairer: a sample-count sweep at 180 / 240 / 360 /
540 gives 4.068 / 4.076 / 4.081 / 4.085 W, extrapolating to **~4.093 W**. The repeat leaves
180 samples 0.55 % short of that limit; dropping it lands within **0.07 %** at the same cost.

### How sensitive is the converged orbit?

Found while checking that the coordinate rewrite changed no numbers -- it changed one, by a
single bit. `d_beta` went from `2*half/(n-1)` to `(end-start)/(n-1)`: algebraically equal,
3e-16 apart. Patching only that line into the previous commit moves the curved-film loss by
**-0.63 %**; the full commit moves it **+2.75 %**. Repeated runs of identical code agree to
the last bit, and the sample count is not the cause (180 -> 240 moves it 0.20 %), so the
sensitivity is in the trajectory itself, concentrated at the recompression angles above.

**This bounds what any A-B in this document can resolve: differences below a few percent in
bush loss are not distinguishable from a last-bit perturbation.** Quote bands, not digits.

## 6.2 A-B against the previous configuration (what actually changed)

The "~22 W model" this project quoted before the revision is the **pure-hydrodynamic
default** — every opt-in off, films clamped at the clearance. Both configurations
re-integrated at 1800 rpm, same grids, same seal contact
(`scripts/make_review_deck.py --measure`):

| channel | previous | current | |
|---|---|---|---|
| bush curved film | 0.09 W | 3.96 W | |
| bush flat film | 0.57 W | 2.20 W | |
| **bush subtotal** | **0.67 W** | **6.15 W** | x9.2 |
| rotor-cylinder seal | 11.13 W | 11.14 W | unchanged |
| crank-pin journal | 10.18 W | 10.18 W | unchanged |
| **modelled total** | **21.99 W** | **27.48 W** | +25 % |

Only the bush moved; the seal shifts by 0.01 W, which is the coupled orbit re-settling, and
the journal not at all. **The previous configuration is still the default** — everything
added here is opt-in.

The friction is the less interesting half. Over one revolution:

| | previous | current |
|---|---|---|
| min curved film | 0.709 um | 0.583 um |
| min flat film | 1.776 um | 0.890 um |
| flat film swing | 1.78 - 2.05 um (0.27 um) | 0.90 - 4.93 um (4.03 um) |
| piece attitude swing | 1e-5 deg | 0.055 deg peak |
| peak eccentricity ratio | 0.976 (held by the clamp) | 1.328 (held by contact) |
| mean asperity load | 0 N | 24.8 N |

The previous flat film barely moves across the cycle — with no gas ramp there is nothing to
tilt the pad, so it rides nearly parallel at a near-constant 2 um regardless of what the
chamber is doing. The curved film's trace additionally shows the clamp as **steps** near
theta = 40 deg and 85 deg where it engages and releases. `results/assembly/` carries both
animations plus a side-by-side, which is the readable form of this table.

## 6.1 The check that should have caught it — `mochi.common.films`

The cavitation bug ran undetected for as long as the gas boundary existed, and surfaced only
because an external comparison prompted someone to look. Yet the evidence was internal the
whole time: a field at −11.6 MPa absolute is impossible on its own terms. A solver returning
such a field should say so, so now it can.

`mochi.common.films` holds assertions over quantities whose valid range comes from physics
rather than from tuning: absolute pressure against the lubricant's vapour pressure (referenced
to the immersion, so a −1 MPa *gauge* field is fine at 4 MPa immersion and impossible at
absolute), film thickness against interpenetration, eccentricity ratio against the clearance,
and dissipated power against sign. `flat_slider_film` and `arc_film_force` take
`check_physical=True` plus `reference_pressure_pa`; they default off because a coupled orbit
evaluates these films tens of thousands of times, and are meant to be switched on when a
configuration is new or a number is surprising.

`tests/test_physical_checks.py` reconstructs the 2026-08 state and asserts it is rejected
(`absolute pressure reaches -11.555 MPa`), that the current cavitation floor passes it, and
that the validated pure-hydrodynamic path does not false-positive.

## 7. Negative results (do not repeat)

* **Bore-pressure sweep** (4.0 -> 3.0 MPa): bush loss only 91 -> 81 W and the speed exponent
  got *worse*. The gas load was never the dominant term; the spurious suction was.
* **mu_b calibration**: the boundary coefficient needed to hit a target differs by 9x between
  1800 and 5400 rpm. A material constant cannot do that — the discrepancy was structural.
* **Piezoviscous EHL**: with `alpha ~ 6-13 /GPa` and film pressures of 10-30 MPa, `alpha p`
  is 0.06-0.4, i.e. a 6-50 % viscosity rise. Far too small for the magnitudes in question.
* **Elastic (Winkler) compliance on the curved film**: implemented and measured, then
  reverted. It did **not** move the kinematics (`ecc/gap` 1.328 -> 1.330, `dphi_r` 1.006e-3 ->
  1.027e-3 rad) because the curved eccentricity is set by *geometry* — the piece is pinned to
  the vane by the flat film while the groove rides the rotor — not by film compliance. It
  thinned the curved film (0.583 -> 0.348 um), raised the 5400 rpm loss (33 -> 53 W), and cost
  4x runtime.

## 8. What the review established about the design (not model errors)

* At the 0 deg reference `piece_shift = 20 um` gives **both** films exactly 10 um
  (`3.990 + 0.020 - 4.000` and `8.000 - 7.970 - 0.020`) — a balanced design.
* The rotor attitude EOM closes: `M_gas +22.2` vs `M_bush_curved -21.3 N*m` (96 % cancelled),
  residual 0.019 N*m = 2 % of the reference inertia torque. The bush curved film is the
  structural load path that carries the gas moment.
* Carrying that moment needs `21.28 / 0.025 = 851 N` of curved-film reaction. A direct
  load-capacity sweep of the arc film gives 725 N at `ecc/gap = 0.98` and 1527 N at 0.99, so
  **851 N lands at `ecc/gap ~ 0.985`, i.e. a 0.45 um film** — which is exactly what the
  coupled orbit reports (0.58 um). The thin curved film is a consequence of the load path,
  not a numerical artefact, and it is why the eccentricity sits against the clamp.
* Consequently the curved film runs at `Lambda = h/sigma ~ 1` (boundary regime) by design,
  while the crank-pin journal runs at `Lambda ~ 11` (full film) and needs no contact model.

## 9. Open items

1. The cavitation floor (section 3) — needs an oil/refrigerant solubility model to pin down.
2. `beta`, `eta` for the Greenwood-Tripp contact — need a surface measurement.
3. Whether the curved film really runs at `Lambda ~ 1` in the hardware (wear evidence would
   settle it); the squeeze term is ~16x stronger than the wedge at the same eccentricity, so a
   real machine may ride on squeeze more than this steady-orbit model does.
