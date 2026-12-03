# Reference-machine bush-film validation (2026-08) — why it does not match

Record of validating this project's bush oil-film module against a **measured** film-thickness
waveform, and of the disagreement that came out of it. The disagreement is the point of the
document: it is quantified, its candidate causes are separated into ones that were ruled out
and ones that remain, and it is stated plainly that **no model parameter was changed to close
it**.

**Sources** (both read in full, not second-hand)

| | |
|---|---|
| **T02** | Tanaka, Nakahara, Kyogoku, Toyama (2002), *Purdue ICEC* Paper 1534 — "Lubrication Characteristics Between Bush And Blade Of Swing Compressor". Analysis + rig geometry. |
| **J08** | Tanaka, Zuo, Hikam, Toyama (2008), *Trans. JSRAE* 25(4) 375–382 — eddy-current **measurement** of the same sliding pair. Same group, same manufacturer. |

**Machine**: a Daikin-type swing compressor — blade integral with the roller, bush pivoting in
a cylinder seat. That is the *mirror* of the machine this project models (fixed vane, bush
riding in the rotor groove), so the validation targets the **bush film module**, not the whole
coupled model.

---

## 1. What was established (independent of the disagreement)

* **Geometry confirmed at source.** T02 Table 3 (rig): `R_c` 22.0, `R_o` 16.8, `R_b` 6.0,
  blade `a` 4.0, `L_p` 25.0 mm. J08 Fig.2 adds the bush drawing: **R6, 25 mm axial, 10 mm
  flat height, 4 mm segment, R0.1 fillets, sensor spacing 4.5 mm**, and the machine is a
  **2.8 kW** air-conditioning unit with a high-speed-tool-steel bush on a grey-cast-iron blade.
  Note T02 **Table 1 ≠ Table 3**: Table 1 (`R_c` 30, `R_o` 26.8, `L_p` 10 mm) is the machine
  T02 *simulated*, not the rig.
* **Kinematics validated against T02 Fig.8.** Running `mochi.film9.reference` on T02's
  *simulation* machine reproduces both published sliding speeds — bush–blade **1.17 vs
  ~1.15 m/s**, bush–cylinder **0.21 vs ~0.20 m/s**. That also pins the one geometric quantity
  neither paper gives, the bush pivot distance: only `a = R_c + R_b` matches the second speed.
* **Our contact model is the field standard.** T02 eq.(17) is
  `k_c = 4.4086e-5 · E' · (4 − h/σ)^6.804` — the same Greenwood–Tripp fit, coefficient and
  exponent included, that `mochi.common.contact` implements.
* **Digitisation is trustworthy.** The Fig.8 digitisation reproduces the four values quoted in
  J08's text to ±0.05 µm on three of them, and — the independent check — the tilt recomputed
  from it via J08 eq.(1) lands at **0.017–0.089°** against the **0.02–0.085°** of Fig.9, peak
  at the same angle. That simultaneously confirms `L = 4.5 mm` is the *sensor spacing*, not a
  pad length.
* **Effective pad length ≤ 8 mm.** Purely geometric: with the measured tilt, a 10 mm pad (the
  drawing value) drives `h(±L/2)` negative at 5 of 72 crank angles. 6 mm is the value that
  also balances the load at BDC.

## 2. The disagreement

| source | bush–blade film |
|---|---|
| **T02's own simulation** (Fig.6) | **0.28 – 0.74 µm** |
| **this project's model** (our machine, flat film) | **0.89 – 1.18 µm** |
| **J08 measurement** (Fig.8) | **2.1 – 14.5 µm** |

Two independently written models land in the same sub-micron decade; the measurement is
**10–20× thicker**.

**The tilt, by contrast, agrees.** An earlier draft of this document claimed it did not; that
was read off the *pure-hydrodynamic* configuration, where the pad has no gas ramp to tilt it
and sits at ~10⁻³ deg. With the gas boundary and the cavitation fix in place — the current
model — the IN piece reaches **9.6e-4 rad = 0.055°**, inside the measured **0.02–0.085°**
band. (The OUT piece runs 11× flatter at 8.9e-5 rad; whether that asymmetry is physical is
open.) So the disagreement is confined to the **absolute film thickness**, not to the tilt.

Worth noting: J08 came six years after T02, from the same group, and **does not compare its
measurement to T02's simulation**.

## 3. Causes ruled out

* **Grid convergence — excluded.** At the reference conditions the flat film's force is
  converged to **0.002 %** by `n_s = 401` (thin-film case 0.007 %), and the arc film to
  **0.16 %** by `n_beta = 121`; these are the grids in production use. Structurally it cannot
  be the cause either: film force goes as `F ∝ h^-n` with `n ≈ 2–3`, so `δh/h = −(1/n)·δF/F`
  and a 10× error in `h` would need a **10²–10³×** error in force. A 0.2 % force error moves
  `h` by under 0.1 %. Two independently implemented codes agreeing to a decade also rules out
  a shared discretisation artefact.
* **Seat friction moment — VERDICT RETRACTED.** An earlier pass swept `μ_seat` over
  0 / 0.05 / 0.10 / 0.15 and reported no effect (RMS unchanged, `h_u > h_l` failing 16 of 16).
  That verdict is **withdrawn**: the harness it ran in was solving the pad's moment balance by
  root-finding per crank angle and, whenever the root fell outside the bracket, snapping the
  tilt to `±gmax` picked by whichever endpoint had the smaller residual. That is a
  discontinuous selection, and it made the tilt flip sign at **27 of 71** angle steps and
  saturate at the limit in **29 %** of them, with `h0` jumping up to 11.5 µm between adjacent
  angles. The oscillation dominated the RMS, so the sweep could not have resolved the friction
  term either way. Re-tested with a time-integrated harness (§3.1).

  The saturation was specific to that harness. `mochi.film9.dynamics` time-integrates the
  piece attitude as an ODE state, so nothing selects between branches; its `min`/`max` clamps
  on approach and tilt are monotone and, measured over a revolution, **never bind**
  (approach peaks at 6.96 / 8.47 µm against a 9.80 µm limit; tilt-clamp activations 0 of 180
  on both pieces). The one clamp that does bind is the arc eccentricity at 0.99 — already
  documented in PHYSICS.md 4.11, and shown there to be what the load path demands rather than
  an artefact.
* **Wrong pressure reference — found and fixed.** An early pass referenced the film to the
  suction chamber rather than to the bush's immersion (back) pressure. Referencing to the
  immersion, as `mochi.film9.dynamics` already does for our own piece, made the implied
  seat reaction **insensitive to the assumed pad length** (51–60 N across 4.5–8 mm, against
  84–172 N before), and gives a seat contact pressure of **0.1–0.2 MPa** — comfortably
  physical. This corrected a real error in the harness, not in the model.

## 3.1 The three-parameter fit — run properly, and failed

With the oscillating harness replaced by a time-integrated one (two bush freedoms carried as
ODE states, BDF to the periodic orbit — the way `rotor_bush_dynamics` solves ours), the
artefact is gone: **0 sign flips in 72 angles**, against 27 before, and `h_u > h_l` now holds
in every case. So the model could finally be judged on physics.

The three quantities neither paper publishes — flat reference clearance, seat clearance,
effective pad length — were swept over 3x3x3, everything else fixed at published values
(viscosity 2.8 mPa*s and the friction coefficients from T02 Table 2; geometry from T02
Table 3 and J08 Fig.2). Three parameters against **144 measured points** (72 angles x two
edges), with the waveform *shape* having to come out, is a fit with real discriminating power.

**It did not pass.** Best case `C_flat = 20 um, C_seat = 40 um, L_c = 8.0 mm`:

| | measured | model |
|---|---|---|
| `h_u` range | 5.4 – 14.5 um | 11.0 – 16.8 um |
| **`h_u` peak-to-peak** | **9.13 um** | **5.78 um** |
| `h_l` peak-to-peak | 6.43 um | 6.52 um |
| RMS (upper / lower) | — | 6.75 / 2.18 um |
| correlation (upper) | — | 0.639 |

Two things stand out and they are more informative than the RMS:

* **Amplitude, not offset, is the dominant failure.** In **24 of the 27** cases the upper
  edge moves by under 1 um over the whole revolution against a measured 9.13 um — the modelled
  bush sits nearly still. Only opening the seat clearance revives it (0.03 -> 5.78 um going
  from 10 to 40 um), which is the direction J08's own explanation points ("the bush has more
  room, so it tilts more"), but even 40 um falls short.
* **The residual is one-signed.** The model is thicker at 11 of 12 sampled angles, worst
  around 60–90 deg at −9.4 um. That is a systematic error, not scatter.

`C_flat` wants to sit at the bottom of its sweep (RMS degrades monotonically 20 -> 30 -> 40 um)
but cannot go lower without failing to contain the measured 14.5 um peak — the fit is boxed in
structurally, not short of tuning.

So the honest reading is that this is **missing physics, not unfound parameters**: with the
unknowns cut to three and the whole waveform used as the target, it still fails, and it fails
by not moving the bush far enough over the cycle.

## 3.2 The missing physics: the blade moves too

The amplitude failure had a specific cause, and it was in the harness rather than in the film
model. The harness held the blade rigidly on its prescribed path, so only the bush could open
the gap. But the blade is integral with the roller, and the roller rides its crank pin on an
oil film — it wanders. The machine this project models carries exactly that freedom already:
`rotor_bush_dynamics` solves the rotor bore eccentricity `e_j` as two DOF, and over a
revolution its component normal to the pad spans **8.98 µm** — against a measured film swing
of **9.13 µm**. That match in size is what suggested the fix.

Giving the roller its own two freedoms, driven the way the rotor's are (blade gas load,
crank-pin journal film via the same Ocvirk mapping, bush reaction, centrifugal), and letting
the gap follow **both** bodies — `h0 = bush offset − blade offset along the pad normal` —
moves all three indicators together:

| | measured | blade fixed | **blade free** |
|---|---|---|---|
| `h_u` peak-to-peak | 9.13 µm | 5.78 µm | **9.34 µm** |
| RMS (both edges) | — | 5.01 µm | **3.95 µm** |
| correlation (upper) | — | 0.639 | **0.760** |
| residual RMS, upper / lower | — | 6.75 / 2.18 µm | **5.34 / 1.62 µm** |

**Expressing that as a percentage — state the denominator.** A normalised RMS is only
meaningful with its reference named, and the three plausible references give different
numbers. The convention adopted here is **each edge's own measured peak-to-peak**
(upper 9.13 µm, lower 6.43 µm), which is the usual normalisation for waveform tracking:

| | residual RMS | / that edge's peak-to-peak |
|---|---|---|
| upper | 5.34 µm | **58.5 %** |
| lower | 1.62 µm | **25.2 %** |

Two cautions. Dividing instead by each edge's *mean* film (8.48 / 5.33 µm) gives 63.0 % /
30.4 % — the conclusion is insensitive to the choice, so quote either but say which.
And do **not** quote a combined figure of 31.6 %: that used the full span across both
edges (12.5 µm) as the denominator, a larger reference than either edge's own swing, so it
flatters the result and is not the same convention as the per-edge numbers above.

The journal clearance is what controls it: at `c_j = 10 µm` the roller's excursion is 2.2 µm
and the film swings 0.5–6.2 µm; at 20 µm the excursion is 5.9 µm and the swing reaches
9.3–9.5 µm.

### 3.3 …but it does not survive the operating sweeps

That agreement holds at **one operating point only**. J08 also reports how the film moves with
discharge pressure (Fig.10/11) and with speed (Fig.12/13), and states both trends in the text:
pressure up → `h_u` **down** and tilt **down** (nearly parallel at 2.1 MPa); frequency up →
`h_u` **up** and tilt **up**. Running the fitted configuration across both sweeps:

| | `h_u` mean | tilt | J08 says |
|---|---|---|---|
| p_d 1.2 / 1.6 / 2.1 MPa | 13.15 / 13.28 / **14.18** µm | 0.0916 / 0.0923 / **0.0959°** | both should **fall** |
| f 22 / 28 / 37 Hz | 13.65 / 13.28 / 13.34 µm | 0.0938 / 0.0923 / 0.0924° | both should **rise** |

The pressure trend comes out **backwards**, and the frequency response is essentially **flat**
— a 1.75x change in pressure and a 1.68x change in speed move the film by under 5 %.

Instrumenting the roller shows where that comes from, and it is not the obvious places. The
eccentricity ratio never touches its 0.995 clamp (peak 0.741), so it is not saturation; and
the centrifugal term is 22 N against a 312 N gas load, so it is not centrifugal dominance.
What happens is that the **mean** eccentricity responds correctly — 0.517 → 0.657 as the gas
load goes 208 → 442 N, and 0.643 → 0.536 as speed rises — while the **excursion**, which is
what sets the film's amplitude, is pinned at 5.72–5.85 µm in all six conditions. The roller
traces a nearly fixed-size orbit whose centre moves; the film amplitude follows the orbit
size, so it inherits that insensitivity.

The cause of the fixed orbit size was **not identified**. Two of the candidates are unknowns
this harness introduced rather than physics: the journal clearance `c_j`, and the roller bore
radius, which was assumed at `0.45 R_o` with no source and to which the journal's load
capacity goes as the cube.

**So section 3.2's agreement should be read as a single-point fit, not as a validated
mechanism.** Adding the freedom was the right structural move — the blade demonstrably does
move — but the harness reproduces one waveform while failing the trends that would show the
physics is right, and it does so with two ungrounded parameters. Pushing further would be
fitting.

**Nothing in any of this changes this project's model.** The freedom that was missing is one
`rotor_bush_dynamics` already has; what lacked it was the validation harness.

## 4. Causes still open

1. **Runout residual in the measurement.** J08 reports runout of **±0.04 V ≈ ±4.8 µm** on the
   upper sensor — the same size as the thin part of the signal it is measuring. The authors
   state the geometric correction was impossible because of clearances between parts, and fell
   back on **waveform pattern matching**. The quoted ±0.3/0.2 µm error covers **temperature
   drift only**; residual runout is not in it.
2. **What the sensor measures.** The eddy-current sensors and thermocouple sit **~100 µm below
   the bush surface, in epoxy** (J08 §2.1). Differential thermal expansion between the bush
   steel and the epoxy enters the displacement directly — the authors acknowledge it inside
   their temperature-drift correction — and the rig runs at 61 °C while the calibration
   (Fig.4) is at room temperature.
3. **Physics both models omit.** Thermal wedge, surface texture, and bulk elastic deformation
   are absent from T02's model and from ours alike. Elastic deflection is the largest of these
   by scale: at the pressures involved it is micron-order, comparable to the films themselves.
4. **What fixes the roller's orbit size.** Section 3.3: the mean eccentricity tracks load and
   speed correctly, but the excursion is stuck at ~5.8 um in every condition, and that is what
   sets the film amplitude. Until this is understood the harness cannot follow the operating
   sweeps in either direction.
5. **The one-signed offset.** The model sits ~4.8 um thick on the upper edge at every angle of
   the standard case. Its size matches the runout J08 quotes for that sensor (+/-4.8 um), but
   the lower edge — which Fig.6 shows carries comparable runout — is off by only 0.7 um, so
   runout alone does not explain it. Points back at items 1-3.
6. **Two parameters this harness invented.** The journal clearance `c_j` and the roller bore
   radius (assumed `0.45 R_o`, with the journal's capacity going as its cube) are in no
   source. Both bear directly on the amplitude, so the section 3.2 agreement is conditional
   on them.

## 5. What was NOT done

**No parameter in this repository was changed to close the gap.** The seat-friction term was
added to the *validation harness* only, measured to be ineffective, and not carried into
`mochi.film9.dynamics`. Chasing the measurement through the remaining free quantities —
flat clearance, seat clearance, effective pad length, `μ_seat`, blade tilt, runout residual:
six unknowns against two measured waveforms — would be curve fitting, not validation.

The honest status is: **our bush film module agrees with the published model of the same
sliding pair and disagrees with the published measurement of it, by the same factor that
model does.** That is a defensible position to hold, and the open items above are what would
have to be settled to move off it.

On the harness side the status is narrower still: it reproduces the standard-case waveform to
RMS 3.95 um with the blade freed (section 3.2), but **fails the operating sweeps**, getting the
pressure trend backwards and the speed trend flat (section 3.3), with two parameters that have
no source. A harness that matches one waveform and misses the trends has not validated
anything; it has been fitted. That is why the work stops here rather than continuing to
adjust — the next honest step is evidence, not another parameter: the roller bore and journal
clearance from a drawing, and Fig.10/Fig.12 digitised so the trends can be compared as numbers
rather than as signs.

## 6. Data

`results/data/validation/reference_bush_film.dat` (Tecplot ASCII, one point zone over the
revolution) carries, per shaft angle: measured `h_upper`/`h_lower`, the best-fit model's
`h_upper`/`h_lower`, T02's simulated band, the tilt from both, and the two residual columns.
Plotting `residual_upper_um` alone shows the one-signed bias directly.

**Which fit those model columns are** (corrected 2026-09-29; this section previously said
the section 3.1 winner). They are the **section 3.2** result, with the blade freed: the
columns are bit-identical to `refs/fit_roller.npy`, and differ from `refs/fit_best.npy` by
up to 7.27 µm. The parameters behind them were printed to stdout and lost, and were
recovered by re-running the sweep under today's code and matching that file exactly:
**C_flat = 20 µm, C_seat = 40 µm, L_c = 8.0 mm, c_j = 20 µm**. They now live in
`mochi.film9.reference.BEST_FIT`.

`refs/fit_best.npy` came from the earlier, blade-fixed harness (commit `1532bfc`), which was
run out of the working tree and **never committed** -- no script in this repository
reproduces it. Only `fit_roller` is reproducible.

`refs/` holds the two source papers, the page renders used for digitising, and the digitised
Fig.8 (`Fig8.csv` as exported by WebPlotDigitizer, `fig8_grid.npy` resampled onto a 5 deg
grid). The digitisation reproduces the four values J08 quotes in its text to +/-0.05 um on
three of them, and its recomputed tilt matches Fig.9 in both range and peak angle.

---

## 7. The 9-DOF rig model (2026-09, unfinished)

Sections 1-6 are about the **4-DOF harness** (`mochi.film9.reference`), whose tilt is a
saturated limiter rather than a solved degree of freedom. To answer "what does the reference
machine look like when solved the way the production machine is solved", a second model was
built: `mochi.film9.reference`, carrying the same 18 states as
`rotor_bush_dynamics` -- roller eccentricity and attitude deviation, and each bush piece's
centre and attitude, with their nine rates.

**It has never completed a revolution.** Two runs from $\theta = 90°$ stalled at
$\theta = 201.87°$ (swept $111.87°$, identical to the decimal) with
`Required step size is less than spacing between numbers`. What follows is what was
established before stopping, so that resuming does not repeat it. Step counts and the
Jacobian measurements live in `docs/discretization.md` §4.1; this section records the
**physics** findings.

### 7.1 What the model got right

Cross-checked against independent calculation and against T02's own symbol list
($P_0$-$P_3$, $F_1$-$F_4$, $\alpha$, $\varepsilon$):

| Quantity | Value | Check |
|---|---|---|
| Piece mass / inertia about $O_p$ / CM offset | 6.4764 g / $1.4026\times10^{-7}$ kg·m² / 3.6569 mm | matches an independent segment calculation |
| Code offset = blade half-thickness | 2.000 = 2.000 mm | the slot is nominally clearance-free, so $C_\mathrm{flat}$ *is* the curved eccentricity |
| Friction coefficients | $\mu_c = \mu_p = 0.15$ | T02 Table 2, read from the source PDF |
| Bush surface speed (entrainment) | 0.241 m/s peak (rms 0.145) | **higher** than production's 0.17 m/s |
| Seat film load capacity | 191.8 N at $\varepsilon = 0.995$ | carries the required 120 N at $\varepsilon \approx 0.99$ |

At the static equilibrium the tilt lands **inside the measured band with no clamp**:

| | 9-DOF model (static) | J08 measured |
|---|---|---|
| $h_u$ | 4.6 - 4.9 µm | 5.4 - 14.5 µm |
| $h_l$ | 2.65 - 2.68 µm | ~2 - 8 µm |
| **Tilt** | **0.024 - 0.028°** | **0.0167 - 0.0891°** |

That is the point of the exercise: §3.2's agreement came from a limiter, this comes from
moment balance. $h_l$ is inside the band; only $h_u$ falls short of it.

### 7.2 Why it diverges: the equilibrium window is 3.6 - 6 µm wide

A static scan of pad force and of the moment-zeroing tilt against the gap:

| Gap | Pad force | Tilt |
|---|---|---|
| 2.0 µm | $+221.7$ N | $0.008°$ |
| 3.6 µm | $+102.3$ N | $0.024°$ |
| *sign change between 3.6 and 6 µm* | | |
| 6.0 µm | $-286.7$ N | $-0.056°$ |
| $\ge 10$ µm | $-120.0$ N | **no tilt solution** (pad sits parallel) |

**Above ~10 µm no tilt zeroes the pad moment.** The pad goes parallel, a parallel pad
generates no hydrodynamic pressure, and the 0.160 N·m gas ramp then stands alone and spins
the piece. The CM offset of 3.6569 mm converts that rotation into translation
($\boldsymbol\alpha \times \mathbf{r}$), which moves the gap further out of the window -- a
runaway with no restoring branch. An earlier run reached a gap of $-148$ µm, i.e. 1.5 mm
inside the blade.

Two further facts, both unexplained:

- **The discharge piece converges and the suction piece does not**, under the same conditions
  (discharge settles at a gap of 3.6 -> 6.0 µm). The asymmetry has no cause yet.
- **Why the window is only 3.6 - 6 µm wide** is not established. The two unsourced parameters
  are the prime suspects (§4 item 6): the roller bore radius $0.45R_o = 7.56$ mm -- invented by
  the 2026-08-14 harness, and its comment ("bore taken as the crank eccentric radius") is
  wrong, since the throw is $e = 5.2$ mm -- and $c_j = 20$ µm, which is a sweep optimum.
  Ocvirk capacity goes as $R^3$, so $0.45 \to 0.50$ moves it 37 %.

### 7.3 At the stall, all four films sit on the numerical floor

Intercepting `solve_line_pressure` for one right-hand-side call at the checkpoint state:

```
films solved in one rhs call: 4
min film per solve (um): [0.05  0.05  0.05  0.05]
_MIN_FILM_M floor       = 0.05 um
```

All four are at $h_\mathrm{min}$ exactly: the model is running with every interface in deep
contact at $\Lambda = 0.09$, a film of $\sigma/10.6$. (The intercepted array is post-clip, so
equality with the floor *is* the binding signal.)

Greenwood-Tripp there gives $p_\mathrm{asp} = 165$ MPa and
$\partial p_\mathrm{asp}/\partial h = -5.4\times10^{14}$ Pa/m.

**Correction (2026-10-01).** An earlier version of this section argued that the largest
Jacobian eigenvalue, $\lvert\operatorname{Re}\lambda\rvert = 2.3\times10^{14}$, was "real contact
stiffness, not a finite-difference artefact" because it has the same order as the
Greenwood-Tripp slope. That argument does not hold, and the question is **open**. Measured at the
checkpoint state:

| quantity | value |
|---|---|
| $\max_i \lvert f_i\rvert$ | $3.50\times10^{24}$ |
| $\max_{ij} \lvert J_{ij}\rvert$ | $1.30\times10^{26}$ |
| $\lVert J\rVert_F$ | $1.51\times10^{26}$ |
| $\max \lvert\lambda\rvert$ | $2.32\times10^{14}$ |
| $\kappa(J)$ | $3.71\times10^{26}$ |

1. The entries exceed the largest eigenvalue by twelve orders: $J$ is extremely non-normal, so its
   eigenvalues say nothing about the size of its entries, and the match with
   $\partial p_\mathrm{asp}/\partial h$ is a coincidence of orders, not evidence.
2. The state itself is already divergent: the right-hand side returns $\mathbf f$ of order
   $10^{24}$. "Deep contact at $\Lambda = 0.09$" understates it. The perturbation response there
   looks linear only because the films are saturated: one film has 121/121 nodes and another
   98/101 on the floor.

For the same reason the eigenvalue signs are not evidence either. Of the 18 eigenvalues, 7 have
$\operatorname{Re}\lambda > 0$, but they belong to the same non-normal matrix at the same
divergent state. They are recorded, not relied on. The stall is still not attributed to the
temporal scheme. The reason is now the divergent $\mathbf f$, not the spectrum: the state reaches
films on the floor before the step size collapses, and no choice of integrator changes what
$\mathbf f$ returns there. Whether the Jacobian at a *non*-divergent state just before the stall
is genuinely stiff or a finite-difference artefact still has to be measured.

**Update (2026-10-01, `docs/explicit_integrator_study_2026-10.md`).** The rig was re-run with
Jacobian-free explicit schemes (fixed-step RK4 and Runge-Kutta-Chebyshev) on the same
right-hand side. The results:

- **From 90°**, RK4 tracks BDF to within 0.033 µm up to 103.25°.
- **Every method stops where the suction piece's seat film closes**: 105.2-105.5° from a 90°
  start, 181.7° from 180°, 271.6° from 270°. From 270° the seat film closes smoothly from 39 µm
  to 0 in 1.6°.
- **The BDF trajectory had already left the physical domain at about 106°.** The suction seat
  separation is -16 µm at 108° and -5 mm by 200°, so the 201.87° "stall" is the end of 95° of
  integration inside the seat.
- **So the stall is a property of the equations, not the integrator.** The question left open
  above is now answered for the state just before closure: at 92-100° the spectral radius is
  $2.0$-$2.1\times10^{8}$ 1/s, and the $2.6\times10^{14}$ mode appears only after penetration.

### 7.4 Order of work when this resumes

1. **Why the equilibrium window is only 3.6 - 6 µm wide**, in particular why the tilt solution
   disappears above 10 µm. Everything else waits on this.
2. **The suction/discharge asymmetry.**
3. Sensitivity of the window width to the two unsourced parameters ($0.45R_o$, $c_j$).
4. Reconstruct the $\Lambda$ history over crank angle from
   `results/validation/rig_revolution_samples.npz` -- was it closed from the start, or did it
   close en route?
5. Analytic Jacobian (`docs/discretization.md` §4.1 has the feasibility analysis). Only
   meaningful after 1-3.

### 7.5 Coordinate-frame inconsistency (a separate defect)

The 18 states mix two conventions. The roller is stored as a **deviation** from a prescribed
reference, $\mathbf{e}_c = \mathbf{r}_\mathrm{roller} - O_c(\theta)$ with
$O_c = e(\cos\theta, \sin\theta)$ a function of crank angle alone and independent of the
solution, so its values are microns. The pieces are stored as **absolute world coordinates**
(~28 mm), although their nominal position
$\mathbf{r}_\mathrm{pivot} + C_\mathrm{flat}\,\hat{\mathbf{n}}(\psi_\mathrm{ref}(\theta))$ is
equally a solution-independent function of $\theta$ -- the initial condition already uses that
expression. The consequence is in `docs/discretization.md` §1.3: rtol acting on 28 mm fixes the
effective tolerance at 280 nm regardless of atol.

Moving the pieces to deviation coordinates is an exact transformation, not an approximation. The
reference should **not** include $C_\mathrm{flat}$, which is a fitted parameter; the blade-frame
components of $O_p - \mathbf{r}_\mathrm{pivot}$ avoid folding a fit parameter into the coordinate
system, and `piece_loads` already computes that projection. This is a precision defect, not the
cause of the stall.
