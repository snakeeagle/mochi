"""Diagnosis of the flow fluctuation in the dug-bush cases (docs/FLUCTUATION_DIAGNOSIS_SPEC.md).

The solver is not changed. ``integrate_rotor_bush_orbit`` keeps only its final revolution, so this
module replaces the name ``solve_ivp`` inside ``mochi.film9.dynamics`` for the duration of one run: the
same BDF integration with the same arguments, except that it also records

* the state at 720 samples per revolution over the analysed cycles, and every film end flow,
  separation, asperity force, cavitation boundary and mass-balance error at those samples, read
  through the solver's own ``evaluate`` and ``film_probe`` so nothing is derived twice;
* the 9 positions at 180 samples per revolution over all revolutions, for periodicity;
* every accepted BDF step (t, h, LU count), for the step size and the repeated-factorisation check;
* film stiffness and damping by finite differences of the same right-hand side.

    PYTHONPATH=src python scripts/fluctuation_diag.py run            # the queue, resumes
    PYTHONPATH=src python scripts/fluctuation_diag.py one <run name> # one run
    PYTHONPATH=src python scripts/fluctuation_diag.py analyse        # tables, figures, report

Run names are ``<condition>_dig<um>_<label>``. A label is base or a chain of tokens: T2, T4
(tolerances / 10, / 100), G2, G4 (film grids x 2, x 4), K05, K2 (asperity modulus x 0.5, x 2),
P1 (the initial
y of the OUT piece moved by 1 nm, to tell sensitivity to the initial state from a numerical error).
None of these becomes a default.
"""

from __future__ import annotations

import argparse
import math
import os
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

import numpy as np  # noqa: E402
from scipy.integrate import BDF  # noqa: E402
from scipy.integrate import solve_ivp as scipy_solve_ivp  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]

import run_clearance_study as rcs  # noqa: E402

import mochi.film9.dynamics as dyn  # noqa: E402
from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.contact import (  # noqa: E402
    BUSH_CURVED_ASPERITY,
    BUSH_FLAT_ASPERITY,
    E_PRIME_BUSH_ROLLER_PA,
    E_PRIME_BUSH_VANE_PA,
)
from mochi.common.films import LUBRICANT_VISCOSITY_PA_S  # noqa: E402
from mochi.common.geometry import RotaryGeometry, SwingBush  # noqa: E402
from mochi.common.oil import OIL_TEMPERATURE_C, density_kg_m3  # noqa: E402
from mochi.film9.io import physics_fingerprint  # noqa: E402

OUT = ROOT / "results" / "fluctuation_diag"
RUNS = OUT / "runs"
RPM = 3600
SPIN_UP_REVS = 4
ANALYSED_REVS = 10
SAMPLES_PER_REV = 720
PERIOD_SAMPLES_PER_REV = 180
CONDITIONS = ("seer_a", "pc2")
DIGS = (0, 10, 50, 100)
FLUCTUATING_DIGS = (50, 100)
VARIANTS = ("T2", "T4", "G2", "K05", "K2")
# Section 3.1 of the specification: where H1 is supported, H2-H4 use the converged setting, or the
# finest setting tested when none converges. That is the SEER A condition; P1 tests all four cases.
FOLLOW_UP = (
    "seer_a_dig050_G4",
    "seer_a_dig050_G2K05",
    "seer_a_dig050_G2K2",
    "seer_a_dig050_G4K05",
    "seer_a_dig050_G4K2",
    "seer_a_dig100_G4",
    "seer_a_dig100_T4G2",
    "seer_a_dig100_T4G2K05",
    "seer_a_dig100_T4G2K2",
    "seer_a_dig050_P1",
    "seer_a_dig100_P1",
    "pc2_dig050_P1",
    "pc2_dig100_P1",
)
FILMS = ("in_curved", "in_flat", "out_curved", "out_flat")
BASE_RTOL = 1.0e-5
RHO = float(density_kg_m3(OIL_TEMPERATURE_C))
MU = LUBRICANT_VISCOSITY_PA_S
CONTACT_M = 4.0 * 0.53e-6  # contact = separation below 4 sigma, as in the study


class LoggingBDF(BDF):
    """The same BDF, keeping (t, h, cumulative LU count) of every accepted step."""

    log: list[tuple[float, float, int]]

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.log = []

    def _step_impl(self):
        result = super()._step_impl()
        if result[0]:
            self.log.append((float(self.t), float(self.h_abs), int(self.nlu)))
        LoggingBDF.last = self
        return result


def _film_ends(record: dict) -> dict[str, float]:
    """End flows (mg/s), mass balance, cavitation boundary and minimum position of one piece.

    Fluxes are in the frame the solver's source term uses, so that an uncavitated film balances to
    the discretisation error. The reported end flow is the study's own definition (wall frame of
    the piece, the GIF arrows), which differs only by the Couette term.
    """

    side = record["side"]
    out: dict[str, float] = {}
    st = record["curved"]
    f = dyn._curved_film_on_piece(
        st["ecc_x"],
        st["ecc_y"],
        st["ecc_dot_x"],
        st["ecc_dot_y"],
        st["entrainment"],
        st["beta_start"],
        st["beta_end"],
        st["radius"],
        st["height"],
        st["gap"],
        st["n_beta"],
        shear_speed=st["shear_speed"],
        pressure_start_pa=st["pressure_start_pa"],
        pressure_end_pa=st["pressure_end_pa"],
        cavitation_pressure_pa=st["cavitation_pressure_pa"],
        return_field=True,
    )
    r = st["radius"]
    x = side * r * (f.beta_rad - st["piece_center"])  # + toward the chamber on both pieces
    order = np.argsort(x)
    xs, h, p = x[order], f.film_m[order], f.pressure_pa[order]
    grad = np.gradient(p, xs)
    q_p = -(h**3) / (12.0 * MU) * grad
    q = 0.5 * side * r * st["shear_speed"] * h + q_p
    name = "in" if side > 0 else "out"
    scale = RHO * st["height"] * 1.0e6
    out[f"{name}_curved_recess"] = q[0] * scale
    out[f"{name}_curved_chamber"] = q[-1] * scale
    # Mass balance on the solver's own cells and in its own frame (x = r beta, ascending): the
    # face fluxes of its finite-volume split, over the interior nodes it actually solves. An
    # uncavitated film closes this to the discretisation of the gas bias; what the Gumbel clamp
    # destroys or creates shows up as the remainder.
    beta = f.beta_rad
    step = r * (beta[1] - beta[0])
    h_raw, p_raw = f.film_m, f.pressure_pa
    h_face = 0.5 * (h_raw[:-1] + h_raw[1:])
    q_face = r * st["entrainment"] * h_face - h_face**3 / (12.0 * MU) * np.diff(p_raw) / step
    hdot = -(st["ecc_dot_x"] * np.cos(beta) + st["ecc_dot_y"] * np.sin(beta))
    out[f"{name}_curved_mass_error"] = (
        q_face[0] - q_face[-1] - float(np.sum(hdot[1:-1]) * step)
    ) * scale
    cav = np.flatnonzero(p <= st["cavitation_pressure_pa"] + 1.0e-6)
    out[f"{name}_curved_cav_lo"] = float(cav[0]) if cav.size else np.nan
    out[f"{name}_curved_cav_hi"] = float(cav[-1]) if cav.size else np.nan
    out[f"{name}_curved_cav_n"] = float(cav.size)
    out[f"{name}_curved_min_at"] = float(xs[int(np.argmin(h))])

    st = record["flat"]
    g = dyn._flat_film_on_piece(
        st["approach"],
        st["tilt"],
        st["approach_rate"],
        st["tilt_rate"],
        st["slide_speed"],
        st["length"],
        st["height"],
        st["clearance"],
        st["n_s"],
        pressure_start_pa=st["pressure_start_pa"],
        pressure_end_pa=st["pressure_end_pa"],
        cavitation_pressure_pa=st["cavitation_pressure_pa"],
        return_field=True,
        pad_centre=st.get("pad_centre", 0.0),  # records before 2026-12-03: none (pad-local s)
    )
    xs, h, p = g.position_m, g.film_m, g.pressure_pa
    grad = np.gradient(p, xs)
    q_p = -(h**3) / (12.0 * MU) * grad
    u = -st["slide_speed"]
    q = 0.5 * u * h + q_p
    scale = RHO * st["height"] * 1.0e6
    out[f"{name}_flat_recess"] = q[0] * scale
    out[f"{name}_flat_chamber"] = q[-1] * scale
    step = xs[1] - xs[0]
    h_face = 0.5 * (h[:-1] + h[1:])
    q_face = 0.5 * u * h_face - h_face**3 / (12.0 * MU) * np.diff(p) / step
    hdot = -st["approach_rate"] + xs * st["tilt_rate"]
    out[f"{name}_flat_mass_error"] = (
        q_face[0] - q_face[-1] - float(np.sum(hdot[1:-1]) * step)
    ) * scale
    cav = np.flatnonzero(p <= st["cavitation_pressure_pa"] + 1.0e-6)
    out[f"{name}_flat_cav_lo"] = float(cav[0]) if cav.size else np.nan
    out[f"{name}_flat_cav_hi"] = float(cav[-1]) if cav.size else np.nan
    out[f"{name}_flat_cav_n"] = float(cav.size)
    out[f"{name}_flat_min_at"] = float(xs[int(np.argmin(h))])
    out[f"{name}_curved_force"] = math.hypot(*record["forces"]["curved_asperity"])
    out[f"{name}_flat_force"] = math.hypot(*record["forces"]["flat_asperity"])
    return out


def _stiffness(evaluate, omega, t, state, masses) -> list[float]:
    """Film k and c of the OUT piece along its eccentricity, finite differences of the same RHS.

    ``evaluate`` returns the 9 accelerations; force = mass x acceleration on that piece. Returned:
    k_x, c_x, k_y, c_y (rows of the local stiffness and damping).
    """

    theta = omega * t
    i_x, i_y = 6, 7
    out = []
    for i in (i_x, i_y):
        for offset, step in ((0, 1.0e-7), (9, 1.0e-3)):
            up = np.array(state, dtype=float)
            down = np.array(state, dtype=float)
            up[i + offset] += step
            down[i + offset] -= step
            a_up = evaluate(theta, up)[i]
            a_down = evaluate(theta, down)[i]
            out.append(-masses * (a_up - a_down) / (2.0 * step))
    return out  # k_x, c_x, k_y, c_y


def settings_for(label: str) -> dict:
    settings = dict(rcs.SETTINGS)
    settings["revolutions"] = SPIN_UP_REVS + ANALYSED_REVS
    return settings


def run_one(name: str, revs: int | None = None, analysed: int | None = None) -> str:
    """One run; ``revs`` / ``analysed`` shorten it for a pilot."""

    path = RUNS / f"{name}.npz"
    condition, dig_text, label = name.rsplit("_", 2)
    dig = int(dig_text.removeprefix("dig"))
    fingerprint = physics_fingerprint()
    if revs is None and path.exists():
        with np.load(path, allow_pickle=True) as old:
            if str(old["fingerprint"]) == fingerprint:
                return f"{name}: cached"

    cond = rcs.CONDITIONS[condition]
    geometry = replace(RotaryGeometry.default(), frequency_hz=RPM / 60.0)
    bush = rcs.dug_bush(dig)
    mass = dyn.BUSH_PIECE_MASS_KG * rcs.piece_area_m2(bush) / rcs.piece_area_m2(SwingBush())
    settings = settings_for(label)
    if revs is not None:
        settings["revolutions"] = revs
    kept = ANALYSED_REVS if analysed is None else analysed
    period = 1.0 / geometry.frequency_hz
    omega = geometry.angular_speed_rad_s
    captured: dict = {}
    active = {"on": False}
    rows: list[dict] = []

    def probe(record: dict) -> None:
        if active["on"]:
            rows.append(_film_ends(record))

    tokens = set(re.findall(r"T2|T4|G2|G4|K05|K2|P1", label))
    if label != "base" and not tokens:
        raise ValueError(label)

    def wrapped(rhs, span, y0, method, t_eval, rtol, atol):
        t_end = span[1]
        if "P1" in tokens:
            y0 = np.array(y0, dtype=float)
            y0[7] += 1.0e-9
        total = settings["revolutions"]
        analysis = (
            t_end - kept * period + np.arange(kept * SAMPLES_PER_REV) * (period / SAMPLES_PER_REV)
        )
        coarse = span[0] + np.arange(total * PERIOD_SAMPLES_PER_REV) * (
            period / PERIOD_SAMPLES_PER_REV
        )
        times = np.unique(np.r_[t_eval, analysis, coarse])
        times = times[(times >= span[0]) & (times <= t_end)]
        LoggingBDF.last = None
        sol = scipy_solve_ivp(rhs, span, y0, method=LoggingBDF, t_eval=times, rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(sol.message)
        pick = lambda wanted: sol.y[:, np.searchsorted(times, wanted)]  # noqa: E731
        evaluate = rhs.__closure__[rhs.__code__.co_freevars.index("evaluate")].cell_contents
        y_an = pick(analysis)
        active["on"] = True
        for j, t in enumerate(analysis):
            evaluate(float(omega * t), y_an[:, j], want_films=True)
        active["on"] = False
        grid = analysis[:: SAMPLES_PER_REV // 72][-72:]  # every 5 deg, last revolution
        stiff = np.array(
            [_stiffness(evaluate, omega, t, pick(np.array([t]))[:, 0], mass) for t in grid]
        )
        captured.update(
            t=analysis,
            y=y_an,
            coarse_t=coarse,
            coarse_y=pick(coarse)[:9],
            steps=np.array(LoggingBDF.last.log),
            nfev=sol.nfev,
            njev=sol.njev,
            nlu=sol.nlu,
            stiff_theta=np.degrees(omega * grid) % 360.0,
            stiff=stiff,
        )
        return SimpleNamespace(success=True, message="", y=pick(t_eval), t=t_eval)

    extra: dict = {}
    if "T2" in tokens:
        extra.update(rtol=BASE_RTOL / 10, velocity_atol=1.0e-7)
    if "T4" in tokens:
        extra.update(rtol=BASE_RTOL / 100, velocity_atol=1.0e-8)
    grid_factor = 4 if "G4" in tokens else 2 if "G2" in tokens else 1
    settings.update(n_s=grid_factor * settings["n_s"], n_beta=grid_factor * settings["n_beta"])
    if "K05" in tokens or "K2" in tokens:
        factor = 0.5 if "K05" in tokens else 2.0
        # E' scale on BOTH faces from their own pair moduli (factor 1 = production).
        extra["asperity_params"] = replace(
            BUSH_CURVED_ASPERITY, roughness_m=0.53e-6,
            reduced_modulus_pa=E_PRIME_BUSH_ROLLER_PA * factor,
        )
        extra["flat_asperity_params"] = replace(
            BUSH_FLAT_ASPERITY, roughness_m=0.53e-6,
            reduced_modulus_pa=E_PRIME_BUSH_VANE_PA * factor,
        )

    t0 = time.perf_counter()
    saved = dyn.solve_ivp
    dyn.solve_ivp = wrapped
    try:
        orbit = dyn.integrate_rotor_bush_orbit(
            geometry,
            trace=build_cycle_trace(geometry, bush=bush),
            bush=bush,
            piece_mass_kg=mass,
            recess_pressure_pa=cond.recess_pa,
            suction_port_pressure_pa=cond.suction_pa,
            discharge_port_pressure_pa=cond.discharge_pa,
            polytropic_exponent=cond.polytropic_exponent,
            film_probe=probe,
            **settings,
            **extra,
        )
    finally:
        dyn.solve_ivp = saved
    merged = {}
    for prefix in ("in_", "out_"):
        part = [r for r in rows if f"{prefix}flat_recess" in r]
        for key in part[0]:
            merged[key] = np.array([r[key] for r in part])
    elapsed = time.perf_counter() - t0
    RUNS.mkdir(parents=True, exist_ok=True)
    tmp = path if revs is None else RUNS / f"pilot_{name}.npz"
    np.savez_compressed(
        tmp,
        fingerprint=fingerprint,
        elapsed_s=elapsed,
        bush_friction_w=orbit.bush_friction_power_w,
        rtol=extra.get("rtol", BASE_RTOL),
        n_s=settings["n_s"],
        n_beta=settings["n_beta"],
        piece_mass_kg=mass,
        frequency_hz=geometry.frequency_hz,
        **captured,
        **merged,
    )
    return f"{name}: {elapsed:.0f} s, {captured['steps'].shape[0]} steps, nlu {captured['nlu']}"


def queue() -> list[str]:
    """Baselines first, then the variants of the two fluctuating depths."""

    names = [f"{c}_dig{d:03d}_base" for c in CONDITIONS for d in DIGS]
    names += [f"{c}_dig{d:03d}_{v}" for c in CONDITIONS for d in FLUCTUATING_DIGS for v in VARIANTS]
    return names


def run_queue(workers: int, names: tuple[str, ...] | list[str] | None = None) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    log = OUT / "run_log.txt"
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(run_one, name): name for name in (names or queue())}
        for job in as_completed(jobs):
            try:
                line = job.result()
            except Exception as err:  # keep going: a failed variant is itself a result
                line = f"{jobs[job]}: FAILED {type(err).__name__}: {err}"
            stamped = f"{time.strftime('%H:%M:%S')} {line}"
            print(stamped, flush=True)
            with open(log, "a", encoding="utf-8") as handle:
                handle.write(stamped + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    one = sub.add_parser("one")
    one.add_argument("name")
    one.add_argument("--revs", type=int)
    one.add_argument("--analysed", type=int)
    run = sub.add_parser("run")
    run.add_argument("--workers", type=int, default=8)
    follow = sub.add_parser("follow-up")
    follow.add_argument("--workers", type=int, default=8)
    sub.add_parser("analyse")
    args = parser.parse_args()
    if args.command == "one":
        print(run_one(args.name, args.revs, args.analysed))
    elif args.command == "run":
        run_queue(args.workers)
    elif args.command == "follow-up":
        run_queue(args.workers, FOLLOW_UP)
    else:
        from fluctuation_analysis import analyse

        analyse()


if __name__ == "__main__":
    main()
