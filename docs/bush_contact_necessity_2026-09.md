# Why the bush needs a contact model, and which part of it does (2026-09)

`docs/bush_film_revision_2026-08.md` introduced Greenwood-Tripp to both bush films and showed
it changed the answer. It did not establish **whether the contact is necessary** or **which
film needs it**. This document does, from the coupled orbit rather than from regime labels,
and it retracts several explanations offered along the way.

Headline: **only the OUT piece's curved film requires the contact model.** The IN curved film
and both flat films hold on their own. The distinction is not how much load the contact
carries -- it carries a great deal on IN too -- but whether the film has anywhere to go when
the contact is taken away.

---

## 1. What was measured

Every number comes from `integrate_rotor_bush_orbit`, either through a `film_probe` on a
production run or through a diagnostic build (section 8). Grids are stated per table, because
one of the findings is that the production arc grid is not converged for separations.

### 1.1 Softening the contact instead of removing it

Switching Greenwood-Tripp off outright gives one bit -- the stiff integrator dies in 3 s with
`Required step size is less than spacing between numbers` -- which does not separate a real
singularity from a numerical one. Because `p_asp` is **linear in the reduced modulus** `E'`,
scaling `E'` by `f` gives a contact `f` times as stiff and makes the question quantitative.

*2 rev, 60 samples, `n_beta` 61, `n_s` 41, thickness floor 5 nm. Lambda = h/sigma over the
wetted land, from the true (unfloored) eccentricity.*

| `f` = E'/E'_0 | bush W | IN flat | IN curved | OUT flat | OUT curved |
|---|---|---|---|---|---|
| 1 (production) | 54.100 | 1.787 | 0.987 | 1.615 | **-0.106** |
| 0.3 | 31.208 | -- | -- | -- | **-0.866** |
| 0.1 | 19.358 | 1.614 | 0.220 | 1.265 | **-1.696** |
| 0.03 | 14.007 | -- | -- | -- | **-2.773** |
| 0.01 | 12.063 | 1.564 | 0.123 | 1.210 | **-3.925** |
| 0.003 | 11.399 | -- | -- | -- | **-5.399** |
| 0.001 | 11.232 | **1.558** | **0.190** | **1.204** | **-6.968** |

Three of the four channels **converge** as the contact softens over three decades. Only the
OUT curved film diverges, roughly linearly in `log f` (about -2.3 per decade), which is the
signature of a load carried entirely by contact: a softer contact must interpenetrate further
to make the same force.

Bush loss converges to **11.2 W** as `f -> 0` against 54.1 W at production, so **79 % of the
bush loss is contact-borne** in this configuration.

### 1.2 Where the film actually closes

*`n_beta` = 481, production 0.05 um floor, 3 rev, 180 samples. bush 49.384 W.*

| | h_min over the cycle | Lambda | closed (h<=0) | Lambda < 0.5 |
|---|---|---|---|---|
| IN curved | **+0.5223 um** @ 290 deg | +0.986 | **0.0 %** | **0.0 %** |
| OUT curved | **-0.3193 um** @ 102 deg | -0.602 | **45.6 %** | 51.1 % |

The OUT contact is one contiguous window, **18-180 deg**. Both flat films stay at Lambda
1.2-1.9 all cycle and never close.

### 1.3 The film runs on squeeze, not on the wedge

Each piece's own `ecc` and `ecc_dot`, nothing rotated; hydrodynamic part only (zero end
pressures), so the gas bias is excluded.

| | wedge (N) | squeeze (N) | both (N) | asperity (N) | **film share** |
|---|---|---|---|---|---|
| IN curved | 133.2 | **511.9** | 384.9 | 470.0 | **45.0 %** |
| OUT curved | 10.0 | **18.3** | 12.4 | 183.1 | **6.3 %** |

79 % of IN's hydrodynamic force is squeeze; at some angles the ratio is 8500:1 (theta = 90 deg:
wedge 0.05 N against squeeze 426.6 N). That is what carries the film through the entrainment
reversals. OUT's squeeze is **28x smaller**, which is why it has nothing left.

---

## 2. Why the bush is not the crank-pin journal

### 2.1 Speeds

| | cycle mean | peak | **sign changes / rev** |
|---|---|---|---|
| journal relative shear | 188.4 | 222.4 rad/s | **0** |
| journal entrainment | 94.3 | 111.2 rad/s | **0** |
| curved bush entrainment | 10.8 | 17.0 rad/s | **2** |
| curved bush relative shear | 21.7 | 33.9 rad/s | **2** |
| flat pad slide | 0.541 | 0.862 m/s | **2** |

Both channels have `|shear| / |entrainment| = 2.00` -- the classic one-surface-moving case.
The difference is what moves: the crank pin turns at the full shaft speed **without
reversing**, while the groove only oscillates with the rotor's +-10.37 deg swing. The bush
entrainment's **cycle mean is exactly zero**: it is a reciprocating contact, not a rotating
bearing, so no steady wedge can establish itself. Section 3.4 shows what takes its place.

### 2.2 Duty

Sommerfeld number `S = (mu Omega / 2pi) / P * (r/c)^2` with `P = W/(2rL)` (projected):

| | r | c | W | P | Omega | (r/c) | **S** |
|---|---|---|---|---|---|---|---|
| crank-pin journal | 14.20 mm | 15 um | 2500 N | 4.192 MPa | 94.29 | 947 | **0.0321** |
| curved bush land | 7.97 mm | 30 um | 851 N | 2.543 MPa | 10.84 | 266 | **0.0005** |

**S_journal / S_curved = 67x**, from entrainment **8.7x** and `(r/c)^2` **12.7x**. The
specific load is *lower* on the bush (0.61x), so the shortfall is kinematics and geometry, not
load. Do not argue this from load.

*Caveat: `S` is a steady-wedge grouping and section 3.4 shows the wedge supplies under a fifth
of everything here, so quote it as a wedge-capacity comparison only.*

### 2.3 The contact threshold this machine actually has

The GT pressure scale is `K E' sqrt(sigma/beta) = 352.44 MPa` with
`K = (16 sqrt2/15) pi (eta beta sigma)^2 = 1.3312e-2` (eta beta sigma = 0.053).

*The `16 sqrt2/15` coefficient is paired with `1/E' = 2(1-nu^2)/E`; sources using
`1/E' = sum (1-nu_i^2)/E_i` carry `8 sqrt2/15`. Citing the two apart is a factor-2 error.*

The curved land is 252.7 mm^2 and must carry 851 N, i.e. **3.37 MPa mean**. Greenwood-Tripp
reaches that pressure at **Lambda = 1.795**.

So the textbook `Lambda < 1 = boundary` line is the wrong yardstick here: at this specific
load the asperities start carrying at **Lambda ~ 1.8**. The converged flat pads sit at
**Lambda 1.6-1.9** -- that is not a coincidence, it is that equilibrium.

---

## 3. Why OUT and not IN

### 3.1 The eccentricity direction, not its size

| | ecc_x (world) | ecc_y (world) | \|ecc\| | direction from land centre | h_min |
|---|---|---|---|---|---|
| IN | +27.12 um | +9.30 um | 29.4 um | **+18.9 deg** (land half-span 43.25) | +0.52 um |
| OUT | +4.88 um | +46.99 um | 60.8 um | **+95.9 deg** | -0.32 um |

Both pieces are displaced the same way in `x` (they share the fixed vane) and both toward the
chamber-side opening in `y`. What differs is the **direction relative to the sealing land**.

### 3.2 Outside the land is not the same as closed

Once the direction is outside the land, the minimum sits at the nearer **land edge**, and

```
h_min = gap - |ecc| * cos(|dir| - half_span)
```

which reproduces the solver to three decimals. OUT's direction stays at **92-103 deg all
cycle** -- it barely moves. What moves is `|ecc|`, over **25.5 to 62.1 um**. With
`cos(97.6 - 43.25) = 0.5826`, the film closes only once

```
|ecc| > gap / 0.5826 = 51.5 um
```

so OUT crosses that threshold twice a revolution, and **that is the 18-180 deg contact
window** -- not a change of direction, a change of magnitude. Note the `cos` factor also means
the edge gap is only ~58 % as sensitive to `|ecc|` as a land-facing eccentricity would be;
section 3.4 shows the same factor gutting the stiffness.

### 3.3 What an outside-land direction does to the film

Same state, same `|ecc|` = 25 um, only the direction rotated (rate rotated with it):

| direction from land centre | h across the land | h_min location | wedge force |
|---|---|---|---|
| 0 deg | 11.74 -> **5.00** -> 11.74 um | **interior** | 8.48 N |
| 43.25 deg (land edge) | -- | -- | 22.35 N |
| 96 deg | 48.89 -> 14.93 um, **monotonic** | **at the boundary** | 2.92 N |

Two things happen together:

1. **The gap becomes monotonic and its minimum lands on the boundary**, where the pressure is
   pinned by the gas boundary condition. A hydrodynamic pressure peak forms just upstream of
   the minimum film; there is no upstream inside the domain. `p_max` falls 110.6 -> 21.4 kPa.
2. **The land sits on the far flank of the gap profile**, so the mean film over it goes from
   ~7 um to ~32 um. Everything hydrodynamic scales as `1/h^n`, so it all collapses together.

The pressure field degenerates with it. Because `h^3 dp/dxi = Q`, local flow resistance is
`dR ~ h^-3 dbeta` and the drop distributes like resistors in series. At theta = 126 deg:

| | h range on the land | where 50 % of the drop happens |
|---|---|---|
| IN | 17.54 -> 0.942 um (ratio 19) | over the last **21.97 deg** |
| OUT | 80.60 -> 0.050 um (ratio 1612) | over the last **0.13 deg** |

On OUT essentially the whole land sits at the crank-side pressure and the entire drop happens in
one grid cell at the chamber-side edge. *That cell is at the `_MIN_FILM_M` floor, so OUT's
throughflow number is set by the regularisation, not by physics -- see section 7.*

### 3.4 Stiffness and damping: what actually holds each piece

A stiffness probe alone is misleading here, because **squeeze is a damper, not a spring**: its
force is proportional to `ecc_dot`, so it shows up in `dF/d(ecc_dot)` and barely in
`dF/d(ecc)`. Both were measured, and each was split into its wedge and squeeze parts.

Curved film, cycle medians. `k = dF_y/d(ecc_v)` in N/um; `c = dF_y/d(ecc_v_dot)` in N/(mm/s):

| | k_wedge | **k_squeeze** | k_both | c_wedge | **c_squeeze** | c_both |
|---|---|---|---|---|---|---|
| **IN** | -17.83 | **-130.64** | **-102.24** | **0.0000** | **-578.90** | **-577.29** |
| **OUT** | +0.96 | +1.64 | **+1.77** | **0.0000** | **-6.23** | **-6.48** |

`c_wedge` is exactly zero, as it must be -- the wedge term `ubar dh/dx` carries no `ecc_dot`.
That is also a check on the probe.

**"Stiffness is the wedge, damping is the squeeze" is only half right.** Damping is entirely
squeeze, but so is **83 % of the stiffness**. Squeeze is a *nonlinear* damper: its coefficient
goes as `1/h^3`, so pushing the piece thinner raises the force at the same `ecc_dot`, and that
position dependence appears as stiffness. The wedge supplies 17 % of the stiffness and none of
the damping -- under a fifth of everything, on either measure.

Over the cycle:

| | k median | k range | angles with **no restoring** (k > -10) | c median |
|---|---|---|---|---|
| IN | -102.24 | -288.4 .. +33.5 | **37.8 %** | **-577.29** |
| OUT | **+1.77** | -47.8 .. +14.3 | **97.8 %** | **-6.48** |

IN loses its restoring stiffness for 38 % of the cycle -- and **those are exactly the angles
where its damping peaks** (theta 150 deg: k = +5.78, c = -1168.07). The two cover for each
other. OUT has neither: **89x less damping** than IN, and stiffness indistinguishable from
zero **whether the film is open or closed** (closed median +2.46, open -0.09). Being open does
not help it, because the `cos` factor of section 3.2 makes the edge gap insensitive to
along-vane motion either way.

Read that against section 1.1: IN survives the contact being removed because a damper does not
need a fixed point -- it only limits how fast the piece can travel, and one revolution is
33 ms. OUT has no spring and effectively no damper, so it travels until the contact bites.

### 3.5 Where each film is deficient, over the whole cycle

Load share = `F_film / (F_film + F_asperity)` on the curved land.

| | median | < 50 % | **< 20 %** | < 5 % | windows below 20 % |
|---|---|---|---|---|---|
| IN | **35.2 %** | 57.8 % | **13.9 %** | 1.1 % | **264-270, 314-354 deg** |
| OUT | **2.0 %** | 70.6 % | **69.4 %** | 61.7 % | **12-226, 244-270 deg** |

**The two deficiencies are not the same kind.**

| theta | IN F_film | IN F_asp | share | IN k | IN c | IN h |
|---|---|---|---|---|---|---|
| 22-122 | 406-761 N | 0-72 N | **90-100 %** | -77 .. -277 | -76 .. -886 | 1.0-3.0 um |
| 142-222 | 209-485 | 275-651 | 27-64 % | ~0 | -450 .. -1088 | 0.6-0.8 |
| **262-342** | **70-296** | **942-1016** | **7-22 %** | **-4 .. -219** | **-312 .. -842** | **0.52-0.54** |

IN's deficient window is a **load** problem: the asperity load peaks at ~1000 N while the film
is working normally -- stiffness -219 N/um and damping -842 N/(mm/s) are both alive, and `h` is
at its cycle minimum because the film is being squeezed, not because it has failed. Take the
contact away and IN simply settles thinner (Lambda 0.19, section 1.1).

| theta | OUT F_film | OUT F_asp | share | OUT k | OUT c |
|---|---|---|---|---|---|
| 12-226 | **0.0-17.8 N** | 234-518 N | **0.0-7.1 %** | **0.00** | **-0.04 .. -9.6** |

OUT's deficient window is a **capability** problem: the film generates essentially nothing and
has neither stiffness nor damping to offer. There is no thinner equilibrium to settle into.

*OUT's open window (242-322 deg) reports a 100 % share, but the asperity load there is 0.0 N
and the film force is 0.0-19.4 N. That is an unloaded interval, not a working film; do not
quote the share there.*

### 3.6 What sets the direction: the groove offset, and a feedback loop

The groove centre does not sit on the vane centreline. Backed out independently from both
pieces' states (they agree, as they must -- one groove): **`O_h,x = -16.07 um`**.

| contribution | mean |
|---|---|
| kinematic backbone `pin_x + l_g cos(phi_ref)` | **0.00 um** |
| rotor attitude `l_g (cos phi - cos phi_ref)` | **-21.20 um** |
| journal eccentricity `e_jx` | +5.13 um |
| **total** | **-16.07 um** |

The backbone is exactly zero by design, so the offset is all deviation -- dominated by the
**rotor attitude deviation `rdev = +0.855 mrad` amplified by the `l_g = 25 mm` lever**, not by
the journal. *The same 25 mm lever appears twice: it sets the 851 N demand (`M_gas / l_g`) and
it turns a 0.05 deg attitude error into a 21 um groove displacement.*

The pieces being mirrored, this enters as `-side * O_h,x`, **added on IN and subtracted on
OUT**:

```
ecc_u = (shift - approach) - side * O_h,x
IN  : +11.05 + 16.07 = +27.12 um
OUT : +11.20 - 16.07 =  -4.87 um
```

Each piece's own term is nearly identical (+11.05 / +11.20 um); the groove term opens a 32 um
gap between them and wipes out OUT's across-vane component.

**But it is a trigger, not the whole cause.** Pinning `O_h,x = 0` and re-integrating
(`n_beta` 241, 3 rev, 90 samples):

| | direction | \|ecc\| | h_min | closed |
|---|---|---|---|---|
| IN, as-is | 20.9 deg | 28.94 um | **+0.5247 um** | 0.0 % |
| IN, `O_h,x = 0` | **69.1 deg** | 30.83 um | **-0.0932 um** | 1.1 % |
| OUT, as-is | 97.3 deg | 50.75 um | -0.2984 um | 45.6 % |
| OUT, `O_h,x = 0` | **72.5 deg** | 35.06 um | -0.2215 um | 33.3 % |

The two pieces **converge on a common ~70 deg state**, already outside the land, and **IN
starts closing**. So: pointing outside the land is the pieces' default condition; `O_h,x`
rescues IN and pushes OUT further out. It does not create the problem.

The residual is a feedback loop -- a direction slightly outside the land costs stiffness and
damping, which lets the piece move further out. Section 3.4 gives the loop's end state.

---

## 4. Hypotheses tested and rejected

Recorded so they are not re-proposed. Each was offered as the cause of the OUT closure during
this investigation, and each was falsified by measurement.

1. **The entrainment sign reversal.** Reversals are at 91 and 271 deg; the contact window is
   18-180 deg, one contiguous block that contains one reversal and misses the other. `|ent|`
   inside the contact window is 10.27 rad/s against a cycle mean of 10.84 -- a 5 % difference.
2. **Compression-side load phase.** Contact occurs where the compression pressure is *lowest*
   (0.82-1.73 MPa) and the film opens where it is highest (3.24 MPa).
3. **The crank side-to-chamber pressure difference `dp`.** IN runs at `dp` = 3.18 MPa for 95 % of
   the cycle -- larger than OUT's `dp` over its open window -- and never closes.
4. **"Hydrodynamic capacity collapses 143x with direction."** Uncontrolled: the eccentricity
   was rotated while `ecc_dot` was held fixed, so the 143x is almost entirely an artificial
   mismatch between a displacement and its own rate. Rotating both gives **2.9x**.
5. **"That 2.9x wedge loss is the mechanism."** Real but secondary: the wedge is under a fifth
   of the force, the stiffness and the damping (section 3.4).
6. **"Both pieces need the contact to close the along-vane balance."** IN holds without it,
   finding a new equilibrium at Lambda 0.19.
7. **"Stiffness is the wedge and damping is the squeeze."** Damping is, but 83 % of the
   stiffness is squeeze as well (section 3.4).

An eighth, from the 3-DOF quasi-static solve: it reported **no** hydrodynamic-only equilibrium
with both films open for **either** piece, which the dynamic ramp contradicts for IN. The
quasi-static solve froze the velocities while solving for the pose, so it cannot carry the
squeeze that does the work. **Prefer the dynamic result.**

---

## 5. Grid convergence of the separation (a production finding)

`docs/friction_convergence.md` converged the friction channels and found the grids adequate.
The **separation** was never studied, and it is what a wear margin is read from.

`n_beta` doubling sweep, 2 rev, 60 samples, `n_s` 41; `h_min` evaluated on a fixed 2001-point
grid so what converges is the *solution*, not the sampling:

| `n_beta` | OUT h_min | Lambda | **solver points on the contact patch** | IN h_min | bush W |
|---|---|---|---|---|---|
| 61 | -0.0560 um | -0.106 | **1** | 0.5232 | 54.100 |
| **121 (production)** | **-0.2248** | -0.424 | **2** | 0.5156 | 54.637 |
| 241 | -0.2947 | -0.556 | 3 | 0.5165 | 55.027 |
| 481 | -0.3151 | -0.595 | 5 | 0.5148 | 55.628 |
| 961 | -0.3234 | -0.610 | 9 | 0.5243 | 55.557 |

Richardson on the three finest levels: **observed order 1.31**, `h(inf) = -0.3290 um`
(Lambda -0.621). **Production `n_beta` = 121 is 31.7 % optimistic on the OUT penetration.**

The mechanism is the Greenwood-Tripp quadrature, not Reynolds: `F_5/2 ~ (4 - H)^6.804` is a
very peaked integrand, and a coarse trapezoid over a peak **overestimates** the load, so the
piece appears not to need to penetrate as far. At production only **two grid points** land
where the contact presses.

Friction barely moves (54.1 -> 55.6 W, 3 %), which is why the friction convergence study never
caught this: the loss is an area integral that dilutes the peak error, while `h_min` is the
value at the peak.

**Recommendation: use `n_beta >= 481` wherever a separation is quoted** (4.2 % of the limit;
961 gives 1.7 %). The cost is small -- 87 s to 103 s at these settings -- because the stiff ODE
step count dominates, not the arc grid. `n_beta` = 121 remains fine for friction.

IN is grid-independent (0.515-0.524 um, +-1 %, inside the trajectory noise floor).

---

## 6. What to claim, and what not to

Supported by the measurements above:

- The bush curved film is a **reciprocating, squeeze-supported** contact. Entrainment cycle
  mean is exactly zero, and the wedge supplies under a fifth of the force, the stiffness and
  the damping. **Squeeze does the work, as a nonlinear damper.**
- Compared with the crank-pin journal its Sommerfeld number is **67x lower**, from entrainment
  (8.7x) and `(r/c)^2` (12.7x). *Not* from load -- the bush is more lightly loaded.
- The 851 N demand is set by the **load path** (`M_gas / l_g`), not by the film, so no boundary
  condition, grid or surface finish changes it.
- At this machine's specific load the asperities begin carrying at **Lambda ~ 1.8**, and the
  converged flat pads sit exactly there.
- **Both curved films are contact-supported for part of the cycle** -- IN's film share drops
  below 20 % over 264-270 and 314-354 deg. The difference is the reason: IN is *loaded* past
  its film (stiffness and damping intact), OUT's film is *incapable* (k = 0.00,
  c = -0.04..-9.6). IN therefore settles thinner without the contact; OUT diverges.

Do **not** claim:

- that the flat films are the precarious ones (they are the most robust channel);
- that Lambda < 0.5 is where contact takes over (a regime label, not this machine);
- that contact coincides with the entrainment reversals, or with peak compression pressure;
- the 143x capacity collapse, or that the wedge is what holds the film up;
- that OUT's open window shows a working film (the load there is zero).

State IN and OUT separately. "The bush needs a contact model" is too coarse: **IN curved needs
it for accuracy** (Lambda 0.99 with, 0.19 without -- a 5x error in the wear margin), **OUT
curved needs it for existence**, and the flat films do not need it for load at all, though
they generate most of the boundary friction.

---

## 7. Open items

1. **`beta`, `eta` unmeasured** (carried over from `bush_film_revision_2026-08.md` section 9).
   Because `p ~ (eta beta sigma)^2 sqrt(sigma/beta)`, the sensitivity to `beta` changes sign
   with what is held fixed. **Ask the profilometer for the group `eta beta sigma`**, not the
   summit statistics separately.
2. **Surface finish does not help, and hurts.** Sweeping sigma 0.530 -> 0.106 um at production
   contact drives OUT's separation from -0.056 to -0.353 um: the GT pressure scale falls as
   `sigma^2.5`, so the same load needs deeper penetration. Lambda recovers only because the
   denominator shrank.
3. **`results/` separations are at `n_beta` = 121** and therefore optimistic by ~32 % on OUT.
   Section 6.12 of the revision doc ("4.9 mm^2 at 37.3 MPa") is on the same grid.
4. **OUT's throughflow is set by `_MIN_FILM_M`.** With the whole pressure drop across one
   floored cell, `throughflow ~ 1 / integral h^-3` is nearly proportional to the floor.
5. **The recompression window.** `port_timed_pressures` holds the compression pressure at a
   single value across the 6 deg seal-over window while the trapped volume changes by 200x,
   and that value is **10.0 MPa** -- three times the 3.24 MPa discharge port. The arithmetic is
   right (165.54 -> 57.65 mm^3 at n = 1.07 gives 10.0 MPa) and the volume never approaches
   zero, so this is not a divergence; leakage is neglected, which the docstring already flags
   as making the peak an upper bound. But commit `0601806` records that the coupled orbit is
   most sensitive exactly here, and both pieces spend 2.8 % of the cycle with the chamber-side opening above
   the crank side, reversing the Poiseuille bias. Worth a look.
6. **Why the pieces default to ~70 deg** (section 3.6) is explained as a feedback loop but not
   closed independently.
7. **IN's 264-354 deg window** carries ~1000 N on asperities at Lambda ~1.0. It is stable in
   the model, but it is where IN is closest to the OUT failure mode and nothing has been swept
   there.

---

## 8. Reproducing this

The diagnostic build is a copy of `src/mochi` with four guards relaxed, none of which fired in
the runs reported here except where stated:

| guard | production | diagnostic |
|---|---|---|
| `open_film_interval` whole-land closure | raises | keeps a 2 % sliver, records the event |
| `_MIN_FILM_M` | 0.05 um | configurable (5 nm for the ramp; production value elsewhere) |
| `_curved_film_on_piece` `min_film_m` | 0.0 (raises on closure) | same floor as the flat film |
| land INTERSECT face empty | unguarded (fails in `arc_film`'s argument check) | keeps a sliver, records |

Plus `DIAG_ZERO_OGX` (pins the groove centre on the vane centreline) and `DIAG_SWAP_BC`
(swaps the curved end pressures) for the two falsification tests. The swap test is worth
keeping: reversing the curved end pressures opens OUT (-0.295 -> +0.139 um), which confirms
the boundary assignment is load-bearing rather than an arbitrary choice.

The only change made to the production tree for this work is one **additive** key in the
`film_probe` payload, `phi_rotor`, needed to rebuild `rotor_land_interval` offline -- the
narrowed interval cannot be inverted on frames where the land does not bind.

**The analysis scripts currently live in a scratch directory and are not part of the
repository.** Nothing above can be re-run from a clean checkout until they are moved under
`scripts/` and the diagnostic build is expressed as opt-in flags rather than a source copy.
