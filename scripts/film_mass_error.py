# ruff: noqa: E501  (Korean labels and table headers)
"""Mass-balance error of the bush films, end by end (docs/R22_JET_STUDY_SUMMARY_AND_PLAN.md 4.1).

Post-processing only: nothing is integrated and the solver is not changed. Each stored state of
the 14-revolution diagnosis runs (``_base``, last 10 revolutions, 720 samples per revolution) goes
once through the solver's own ``evaluate`` (as ``scripts/inertia_map_q.py`` does), and the four
films are solved again on the exact inputs the solver used.

    python scripts/film_mass_error.py replay [--workers 8]   # per case, resumes
    python scripts/film_mass_error.py analyse                # checks, tables, figures

End-flow split. The bush film solvers (``mochi.common.films.arc_film_force``, ``flat_slider_film``) solve
Reynolds UNCLAMPED, superpose the end-pressure (Poiseuille bias) field, and only then clamp the
total at the Gumbel floor. Reynolds is linear in p, so the unclamped field is exactly the sum of
three solves with the same film and grid:

* pressure  P : end pressures as in the run, no surface speed, no squeeze
* shear     S : surface speed only (wedge), end pressures zero; plus the Couette flow U h / 2
* squeeze   Q : squeeze only, end pressures zero
* cavitation C: what the Gumbel clamp changes, (clamped total) - (P + S + Q)

each taken at the two ends with the study's end-flow definition (``fluctuation_diag._film_ends``:
wall frame of the piece, x + toward the chamber end, so ``_recess`` > 0 is flow from the crank side
into the film and ``_chamber`` > 0 is flow from the film into the chamber).

Film error E = inflow - outflow - dV/dt. ``E_face`` is the stored definition (the solver's own
finite-volume face fluxes, in its frame); ``E_end`` is an independent estimate from the node end
flows (one-sided gradient) and the trapezoid integral of dh/dt over the whole film. The stored
``_mass_error`` must be reproduced by ``E_face``. Units mg/s throughout (rho B q).

Direction-unreliable test (fixed by the plan, not tuned): |E| > 0.1 |Q_end| at that end and frame.
Crank angle: theta = 360 (f t mod 1) deg, the true angle from t.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]

import fluctuation_diag as fd  # noqa: E402
import run_clearance_study as rcs  # noqa: E402

import mochi.film9.dynamics as dyn  # noqa: E402
from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.geometry import RotaryGeometry, SwingBush  # noqa: E402
from mochi.film9.io import physics_fingerprint, write_dat  # noqa: E402

OUT = ROOT / "results" / "film_mass_error"
CASES_DIR = OUT / "cases"
FIG = OUT / "fig"
DIAG_RUNS = ROOT / "results" / "fluctuation_diag" / "runs"
JET_RUNS = ROOT / "results" / "jet_direction" / "runs"
H4_CSV = ROOT / "results" / "fluctuation_diag" / "H4_cavitation.csv"

RHO = fd.RHO
MU = fd.MU
F_ROT = fd.RPM / 60.0
PER_REV = fd.SAMPLES_PER_REV
REVS = fd.ANALYSED_REVS
NO_FLOOR = -1.0e30  # cavitation switched off for the linear part solves
THRESHOLD = 0.1  # |E| > 0.1 |Q_end| -> direction unreliable (plan 4.1)

CONDITIONS = {"pc2": "제품압력", "seer_a": "SEER A"}
CONDITION_DIR = {"pc2": "product", "seer_a": "SEER_A"}
DIGS = (0, 50, 80, 100)
FILMS = ("in_curved", "in_flat", "out_curved", "out_flat")
FILM_LABEL = {
    "in_curved": "흡입 곡면",
    "in_flat": "흡입 평면",
    "out_curved": "토출 곡면",
    "out_flat": "토출 평면",
}
END_LABEL = {"recess": "크랭크 쪽", "chamber": "챔버 쪽"}
PARTS = ("total", "P", "S", "Q", "C")
PART_LABEL = {"total": "전체", "P": "압력", "S": "전단", "Q": "압착", "C": "캐비테이션 보정"}
# Jet windows of the experiment (true crank angle): discharge side 0-90 deg, suction 180-270 deg.
JET_WINDOWS = {"out": (0.0, 90.0), "in": (180.0, 270.0)}


def run_path(condition: str, dig: int) -> Path:
    return (JET_RUNS if dig == 80 else DIAG_RUNS) / f"{condition}_dig{dig:03d}_base.npz"


def case_path(condition: str, dig: int) -> Path:
    return CASES_DIR / f"{condition}_d{dig:03d}.npz"


def theta_deg(t: np.ndarray) -> np.ndarray:
    return 360.0 * np.mod(F_ROT * np.asarray(t), 1.0)


# ---------------------------------------------------------------- one frame, one film


def _curved(st: dict, **ch):
    u = {**st, **ch}
    return dyn._curved_film_on_piece(
        u["ecc_x"], u["ecc_y"], u["ecc_dot_x"], u["ecc_dot_y"], u["entrainment"],
        u["beta_start"], u["beta_end"], u["radius"], u["height"], u["gap"], u["n_beta"],
        shear_speed=u["shear_speed"], pressure_start_pa=u["pressure_start_pa"],
        pressure_end_pa=u["pressure_end_pa"], cavitation_pressure_pa=u["cavitation_pressure_pa"],
        return_field=True,
    )


def _flat(st: dict, **ch):
    u = {**st, **ch}
    return dyn._flat_film_on_piece(
        u["approach"], u["tilt"], u["approach_rate"], u["tilt_rate"], u["slide_speed"],
        u["length"], u["height"], u["clearance"], u["n_s"],
        pressure_start_pa=u["pressure_start_pa"], pressure_end_pa=u["pressure_end_pa"],
        cavitation_pressure_pa=u["cavitation_pressure_pa"], return_field=True,
        pad_centre=u.get("pad_centre", 0.0),  # records before 2026-12-03: none (pad-local s)
    )


def _end_flows(xs: np.ndarray, h: np.ndarray, p: np.ndarray, couette: float) -> tuple[float, float]:
    """Wall-frame end flows per unit height (m2/s) with the study's operator (np.gradient)."""

    q = couette * h - (h**3) / (12.0 * MU) * np.gradient(p, xs)
    return float(q[0]), float(q[-1])


def curved_frame(st: dict, side: float) -> dict:
    """End-flow parts, E_face, E_end and cavitation of one curved film (mg/s)."""

    r, scale = st["radius"], RHO * st["height"] * 1.0e6
    full = _curved(st)
    beta = full.beta_rad
    x = side * r * (beta - st["piece_center"])
    order = np.argsort(x)
    xs, h = x[order], full.film_m[order]
    zero_ends = {"pressure_start_pa": 0.0, "pressure_end_pa": 0.0}
    fields = {
        "total": (full.pressure_pa, 0.5 * side * r * st["shear_speed"]),
        "P": (_curved(st, entrainment=0.0, ecc_dot_x=0.0, ecc_dot_y=0.0, cavitation_pressure_pa=NO_FLOOR).pressure_pa, 0.0),
        "S": (_curved(st, ecc_dot_x=0.0, ecc_dot_y=0.0, cavitation_pressure_pa=NO_FLOOR, **zero_ends).pressure_pa, 0.5 * side * r * st["shear_speed"]),
        "Q": (_curved(st, entrainment=0.0, cavitation_pressure_pa=NO_FLOOR, **zero_ends).pressure_pa, 0.0),
    }
    unclamped = _curved(st, cavitation_pressure_pa=NO_FLOOR).pressure_pa
    out: dict[str, float] = {}
    for part, (p, couette) in fields.items():
        a, b = _end_flows(xs, h, p[order], couette)
        out[f"recess_{part}"], out[f"chamber_{part}"] = a * scale, b * scale
    for end in ("recess", "chamber"):
        out[f"{end}_C"] = out[f"{end}_total"] - out[f"{end}_P"] - out[f"{end}_S"] - out[f"{end}_Q"]
    lin = sum(fields[k][0] for k in ("P", "S", "Q"))
    out["superposition_err_pa"] = float(np.max(np.abs(lin - unclamped)))
    out["p_scale_pa"] = float(np.max(np.abs(unclamped)))
    # E_face: the stored definition (fluctuation_diag._film_ends), the solver's frame.
    step = r * (beta[1] - beta[0])
    p_raw, h_raw = full.pressure_pa, full.film_m
    hdot = -(st["ecc_dot_x"] * np.cos(beta) + st["ecc_dot_y"] * np.sin(beta))

    def e_face(p_):
        hf = 0.5 * (h_raw[:-1] + h_raw[1:])
        qf = r * st["entrainment"] * hf - hf**3 / (12.0 * MU) * np.diff(p_) / step
        return (qf[0] - qf[-1] - float(np.sum(hdot[1:-1]) * step)) * scale

    out["E_face"] = e_face(p_raw)
    out["E_face_unclamped"] = e_face(unclamped)
    # E_end: node end flows (one-sided gradient) and the whole-film trapezoid of dh/dt.
    qn = r * st["entrainment"] * h_raw - h_raw**3 / (12.0 * MU) * np.gradient(p_raw, step)
    out["E_end"] = (qn[0] - qn[-1] - float(np.trapezoid(hdot, dx=step))) * scale
    cav = p_raw <= st["cavitation_pressure_pa"] + 1.0e-6
    out["cav_n"] = float(cav.sum())
    out["cav_floor_pa"] = float(st["cavitation_pressure_pa"])
    out["dV_dt"] = float(np.trapezoid(hdot, dx=step)) * scale
    return out


def flat_frame(st: dict) -> dict:
    scale = RHO * st["height"] * 1.0e6
    full = _flat(st)
    xs, h = full.position_m, full.film_m
    u = -st["slide_speed"]
    zero_ends = {"pressure_start_pa": 0.0, "pressure_end_pa": 0.0}
    fields = {
        "total": (full.pressure_pa, 0.5 * u),
        "P": (_flat(st, slide_speed=0.0, approach_rate=0.0, tilt_rate=0.0, cavitation_pressure_pa=NO_FLOOR).pressure_pa, 0.0),
        "S": (_flat(st, approach_rate=0.0, tilt_rate=0.0, cavitation_pressure_pa=NO_FLOOR, **zero_ends).pressure_pa, 0.5 * u),
        "Q": (_flat(st, slide_speed=0.0, cavitation_pressure_pa=NO_FLOOR, **zero_ends).pressure_pa, 0.0),
    }
    unclamped = _flat(st, cavitation_pressure_pa=NO_FLOOR).pressure_pa
    out: dict[str, float] = {}
    for part, (p, couette) in fields.items():
        a, b = _end_flows(xs, h, p, couette)
        out[f"recess_{part}"], out[f"chamber_{part}"] = a * scale, b * scale
    for end in ("recess", "chamber"):
        out[f"{end}_C"] = out[f"{end}_total"] - out[f"{end}_P"] - out[f"{end}_S"] - out[f"{end}_Q"]
    lin = sum(fields[k][0] for k in ("P", "S", "Q"))
    out["superposition_err_pa"] = float(np.max(np.abs(lin - unclamped)))
    out["p_scale_pa"] = float(np.max(np.abs(unclamped)))
    step = xs[1] - xs[0]
    hdot = -st["approach_rate"] + xs * st["tilt_rate"]

    def e_face(p_):
        hf = 0.5 * (h[:-1] + h[1:])
        qf = 0.5 * u * hf - hf**3 / (12.0 * MU) * np.diff(p_) / step
        return (qf[0] - qf[-1] - float(np.sum(hdot[1:-1]) * step)) * scale

    out["E_face"] = e_face(full.pressure_pa)
    out["E_face_unclamped"] = e_face(unclamped)
    qn = 0.5 * u * h - h**3 / (12.0 * MU) * np.gradient(full.pressure_pa, step)
    out["E_end"] = (qn[0] - qn[-1] - float(np.trapezoid(hdot, dx=step))) * scale
    cav = full.pressure_pa <= st["cavitation_pressure_pa"] + 1.0e-6
    out["cav_n"] = float(cav.sum())
    out["cav_floor_pa"] = float(st["cavitation_pressure_pa"])
    out["dV_dt"] = float(np.trapezoid(hdot, dx=step)) * scale
    return out


# ---------------------------------------------------------------- replay of one run


class _Done(Exception):
    pass


def replay_case(condition: str, dig: int) -> str:
    target = case_path(condition, dig)
    if target.exists():
        return f"{target.name}: cached"
    with np.load(run_path(condition, dig), allow_pickle=True) as z:
        t, y = z["t"], z["y"]
        n_s, n_beta = int(z["n_s"]), int(z["n_beta"])
        if str(z["fingerprint"]) != physics_fingerprint():
            raise RuntimeError("run fingerprint differs from the current physics")
    cond = rcs.CONDITIONS[condition]
    geometry = replace(RotaryGeometry.default(), frequency_hz=F_ROT)
    bush = rcs.dug_bush(dig)
    mass = dyn.BUSH_PIECE_MASS_KG * rcs.piece_area_m2(bush) / rcs.piece_area_m2(SwingBush())
    omega = geometry.angular_speed_rad_s
    settings = fd.settings_for("base")
    settings.update(n_s=n_s, n_beta=n_beta)
    rows: list[dict[str, float]] = []
    pending: list[dict] = []

    def probe(record: dict) -> None:
        pending.append(record)

    def wrapped(rhs, span, y0, method, t_eval, rtol, atol):
        evaluate = rhs.__closure__[rhs.__code__.co_freevars.index("evaluate")].cell_contents
        for j, tj in enumerate(t):
            pending.clear()
            evaluate(float(omega * tj), y[:, j], want_films=True)
            row: dict[str, float] = {}
            for k, record in enumerate(pending[:2]):
                side = record["side"]
                if (side > 0.0) != (k == 0):
                    raise RuntimeError("piece order changed")
                name = "in" if side > 0.0 else "out"
                for key, val in curved_frame(record["curved"], side).items():
                    row[f"{name}_curved__{key}"] = val
                for key, val in flat_frame(record["flat"]).items():
                    row[f"{name}_flat__{key}"] = val
            rows.append(row)
        raise _Done

    saved = dyn.solve_ivp
    dyn.solve_ivp = wrapped
    try:
        dyn.integrate_rotor_bush_orbit(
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
        )
    except _Done:
        pass
    finally:
        dyn.solve_ivp = saved
    CASES_DIR.mkdir(parents=True, exist_ok=True)
    arrays = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    np.savez_compressed(target, t=t, **arrays)
    return f"{target.name}: {t.size} frames"


def replay_all(workers: int) -> None:
    jobs_in = [(c, d) for c in CONDITIONS for d in DIGS if not case_path(c, d).exists()]
    print(f"{len(jobs_in)} cases to replay", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(replay_case, *c): c for c in jobs_in}
        for job in as_completed(jobs):
            try:
                print(job.result(), flush=True)
            except Exception as err:
                print(f"{jobs[job]}: FAILED {type(err).__name__}: {err}", flush=True)


# ---------------------------------------------------------------- analysis


def intervals(theta_sorted: np.ndarray, flag_sorted: np.ndarray, step: float = 0.5) -> list[tuple[float, float]]:
    """Contiguous crank-angle intervals (deg) where the flag holds, the 0/360 seam joined."""

    if not flag_sorted.any():
        return []
    if flag_sorted.all():
        return [(0.0, 360.0)]
    out = []
    start = None
    for th, f in zip(theta_sorted, flag_sorted, strict=True):
        if f and start is None:
            start = th
        if not f and start is not None:
            out.append([start, th - step])
            start = None
    if start is not None:
        out.append([start, theta_sorted[-1]])
    # join across the seam
    if len(out) > 1 and flag_sorted[0] and flag_sorted[-1]:
        first = out.pop(0)
        out[-1][1] = first[1] + 360.0
    return [(round(a, 2), round(b, 2)) for a, b in out]


def fmt_intervals(iv: list[tuple[float, float]], limit: int = 12) -> str:
    if not iv:
        return "없음"
    parts = [f"{a:.1f}–{(b % 360.0) if b > 360.0 else b:.1f}" for a, b in iv]
    if len(parts) > limit:
        parts = parts[:limit] + [f"… 외 {len(iv) - limit}구간"]
    return ", ".join(parts)


def window_mask(theta: np.ndarray, lo: float, hi: float) -> np.ndarray:
    return (theta >= lo) & (theta <= hi)


def _setup_plot():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["axes.formatter.use_mathtext"] = True
    plt.rcParams["font.size"] = 12
    return plt


def _legend_above(ax, ncol):
    # mathtext strings do not use the font fallback: Hangul legends name the Hangul face.
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=ncol, frameon=False,
              prop={"family": "Malgun Gothic", "size": 9.5})


def analyse() -> dict:
    plt = _setup_plot()
    FIG.mkdir(parents=True, exist_ok=True)
    summary: dict = {"checks": {}, "cases": {}}
    h4_old = {(r["condition"], int(r["dig_um"])): r for r in csv.DictReader(open(H4_CSV, encoding="utf-8-sig")) if r["setting"] == "base"}
    rel_rows, jet_rows, cav_rows, jfo_rows, h4_rows, check_rows = [], [], [], [], [], []
    for condition, clabel in CONDITIONS.items():
        for dig in DIGS:
            with np.load(case_path(condition, dig)) as z:
                d = {k: z[k] for k in z.files}
            with np.load(run_path(condition, dig), allow_pickle=True) as z:
                run = {k: z[k] for k in z.files if not k.startswith(("steps", "stiff", "coarse"))}
            t = d["t"]
            theta = theta_deg(t)
            order = np.argsort(theta[:PER_REV])
            th_bins = theta[:PER_REV][order]
            per, per_g = {}, {}
            # ---------------- checks against the stored run
            for film in FILMS:
                stored_e = run[f"{film}_mass_error"]
                e_face = d[f"{film}__E_face"]
                e_end = d[f"{film}__E_end"]
                rms = lambda a: math.sqrt(float(np.mean(np.asarray(a) ** 2)))  # noqa: E731
                row = {"condition": clabel, "delta_um": dig, "film": FILM_LABEL[film]}
                for end in ("recess", "chamber"):
                    a, b = d[f"{film}__{end}_total"], run[f"{film}_{end}"]
                    row[f"{end}_flow_max_rel_err"] = float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-30))
                row["E_face_vs_stored_max_abs_mg_s"] = float(np.max(np.abs(e_face - stored_e)))
                row["E_face_vs_stored_rel_rms"] = rms(e_face - stored_e) / max(rms(stored_e), 1e-30)
                row["E_end_vs_stored_rel_rms"] = rms(e_end - stored_e) / max(rms(stored_e), 1e-30)
                row["E_end_vs_stored_corr"] = float(np.corrcoef(e_end, stored_e)[0, 1]) if rms(stored_e) > 0 else float("nan")
                row["E_unclamped_rms_over_E_rms"] = rms(d[f"{film}__E_face_unclamped"]) / max(rms(stored_e), 1e-30)
                row["superposition_max_rel"] = float(np.max(d[f"{film}__superposition_err_pa"] / np.maximum(d[f"{film}__p_scale_pa"], 1.0)))
                row["cav_floor_pa_values"] = ";".join(f"{v:g}" for v in np.unique(d[f"{film}__cav_floor_pa"]))
                cav_match = np.array_equal(d[f"{film}__cav_n"], run[f"{film}_cav_n"])
                row["cav_n_matches_stored"] = bool(cav_match)
                check_rows.append(row)
                # H4 reproduction: rms(E) / rms([Q_recess, Q_chamber]) over the 10 revolutions
                ends = np.r_[run[f"{film}_recess"], run[f"{film}_chamber"]]
                ratio_stored = rms(stored_e) / rms(ends)
                ratio_new = rms(e_face) / rms(np.r_[d[f"{film}__recess_total"], d[f"{film}__chamber_total"]])
                old = h4_old.get((condition, dig))
                h4_rows.append({
                    "condition": clabel, "delta_um": dig, "film": FILM_LABEL[film],
                    "E_over_Q_H4_csv": float(old[f"{film}_E_over_Q"]) if old else float("nan"),
                    "E_over_Q_stored_recomputed": ratio_stored,
                    "E_over_Q_replay": ratio_new,
                })
                # ---------------- per end: reliability
                e = e_face
                # Gumbel part: what the clamp changes in the same balance (E is linear in p).
                e_g = e_face - d[f"{film}__E_face_unclamped"]
                cav = d[f"{film}__cav_n"] > 0
                for end in ("recess", "chamber"):
                    q = d[f"{film}__{end}_total"]
                    bad = np.abs(e) > THRESHOLD * np.abs(q)
                    bad_g = np.abs(e_g) > THRESHOLD * np.abs(q)
                    share_g = bad_g.reshape(REVS, PER_REV).mean(axis=0)[order]
                    bad_rev = bad.reshape(REVS, PER_REV)
                    share = bad_rev.mean(axis=0)[order]  # share of revolutions unreliable, per bin
                    reliable_bins = share == 0.0
                    iv_ok = intervals(th_bins, reliable_bins)
                    iv_bad = intervals(th_bins, share > 0.0)
                    bad_cav = bad & cav
                    key = f"{film}_{end}"
                    per[key] = share
                    per_g[key] = share_g
                    side = film.split("_")[0]
                    lo, hi = JET_WINDOWS[side]
                    wm = window_mask(theta, lo, hi)
                    wmb = window_mask(th_bins, lo, hi)
                    rel_rows.append({
                        "condition": clabel, "delta_um": dig, "film": FILM_LABEL[film], "end": END_LABEL[end],
                        "reliable_share_of_frames": float(1.0 - bad.mean()),
                        "reliable_share_of_cycle_all_revs": float(reliable_bins.mean()),
                        "reliable_intervals_deg": fmt_intervals(iv_ok, 40),
                        "unreliable_intervals_deg": fmt_intervals(iv_bad, 40),
                        "unreliable_frames_cavitated_share": float(bad_cav.sum() / bad.sum()) if bad.any() else float("nan"),
                        "rms_E_mg_s": rms(e),
                        "rms_E_gumbel_mg_s": rms(e_g),
                        "rms_Q_end_mg_s": rms(q),
                        "gumbel_only_reliable_share_of_frames": float(1.0 - bad_g.mean()),
                        "gumbel_only_unreliable_intervals_deg": fmt_intervals(intervals(th_bins, share_g > 0.0), 40),
                    })
                    for wside, (wlo, whi) in JET_WINDOWS.items():
                        wmm = window_mask(theta, wlo, whi)
                        wbb = window_mask(th_bins, wlo, whi)
                        jet_rows.append({
                            "condition": clabel, "delta_um": dig, "film": FILM_LABEL[film], "end": END_LABEL[end],
                            "window": "토출 0–90°" if wside == "out" else "흡입 180–270°",
                            "own_side_window": wside == side,
                            "reliable_share_of_frames": float(1.0 - bad[wmm].mean()),
                            "all_revs_reliable_share_of_window": float(reliable_bins[wbb].mean()),
                            "verdict": "신뢰" if not bad[wmm].any() else ("신뢰 불가" if bad[wmm].mean() > 0.5 else "부분 신뢰"),
                            "gumbel_only_reliable_share_of_frames": float(1.0 - bad_g[wmm].mean()),
                            "gumbel_only_verdict": "신뢰" if not bad_g[wmm].any() else ("신뢰 불가" if bad_g[wmm].mean() > 0.5 else "부분 신뢰"),
                            "unreliable_intervals_in_window_deg": fmt_intervals(intervals(th_bins[wbb], share[wbb] > 0.0), 40),
                            "mean_Q_end_mg_s": float(np.mean(q[wmm])),
                            "sign_consistent_share": float(max(np.mean(q[wmm] > 0), np.mean(q[wmm] < 0))),
                        })
                    # JFO need: unreliable frames that are cavitated (the Gumbel clamp at work)
                    jfo_rows.append({
                        "condition": clabel, "delta_um": dig, "film": FILM_LABEL[film], "end": END_LABEL[end],
                        "unreliable_share_of_frames": float(bad.mean()),
                        "unreliable_and_cavitated_share_of_frames": float(bad_cav.mean()),
                        "gumbel_unreliable_share_of_frames": float(bad_g.mean()),
                        "gumbel_unreliable_in_own_jet_window_share": float(bad_g[wm].mean()),
                        "gumbel_unreliable_intervals_deg": fmt_intervals(intervals(th_bins, share_g > 0.0), 40),
                        "needs_JFO": bool(bad_g.any()),
                        # Priority (decisions.md 15): at least 1 % of all frames or of the own jet window.
                        "JFO_priority": bool(bad_g.mean() >= 0.01 or bad_g[wm].mean() >= 0.01),
                        "own_window_bins_unreliable_gumbel": int((share_g[wmb] > 0).sum()),
                    })
                # ---------------- cavitation intervals of the film
                cshare = cav.reshape(REVS, PER_REV).mean(axis=0)[order]
                cav_rows.append({
                    "condition": clabel, "delta_um": dig, "film": FILM_LABEL[film],
                    "cav_share_of_frames": float(cav.mean()),
                    "cav_intervals_any_rev_deg": fmt_intervals(intervals(th_bins, cshare > 0.0), 40),
                    "cav_intervals_all_revs_deg": fmt_intervals(intervals(th_bins, cshare >= 1.0), 40),
                    "cav_nodes_max": int(d[f"{film}__cav_n"].max()),
                    "cavitation_pressure_pa": row["cav_floor_pa_values"],
                })
            summary["cases"][f"{condition}_d{dig:03d}"] = {"frames": int(t.size)}
            # ---------------- trust map figure: 8 film ends x crank angle
            keys = [f"{f}_{e}" for f in FILMS for e in ("recess", "chamber")]
            for variant, src in (("", per), ("_gumbel", per_g)):
                _trust_map(plt, keys, th_bins, np.array([src[k] for k in keys]), condition, dig, variant)
            # ---------------- per-film figures: E and end flows (last revolution)
            last = slice(t.size - PER_REV, t.size)
            th_last = theta[last]
            o = np.argsort(th_last)
            for film in FILMS:
                stem = f"E_{film}_{CONDITION_DIR[condition]}_d{dig:03d}"
                fig, ax = plt.subplots(figsize=(5.8, 3.6), dpi=200)
                series = {
                    "E": d[f"{film}__E_face"][last][o],
                    "Q_recess": d[f"{film}__recess_total"][last][o],
                    "Q_chamber": d[f"{film}__chamber_total"][last][o],
                }
                ax.plot(th_last[o], np.abs(series["Q_recess"]), color="#1F5BD8", lw=1.0, label=r"$|Q_\mathrm{end}|$ 크랭크 쪽")
                ax.plot(th_last[o], np.abs(series["Q_chamber"]), color="#E8400C", lw=1.0, label=r"$|Q_\mathrm{end}|$ 챔버 쪽")
                ax.plot(th_last[o], np.abs(series["E"]), color="k", lw=1.2, label=r"$|E|$")
                ax.set_yscale("log")
                ax.set_ylim(bottom=max(1e-3, 1e-6 * float(np.max(np.abs(series["Q_chamber"])) + 1e-12)))
                ax.set_xlim(0, 360)
                ax.set_xticks(range(0, 361, 90))
                ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
                ax.set_ylabel("유량 (mg/s)", fontfamily="Malgun Gothic")
                ax.grid(alpha=0.3, which="major")
                _legend_above(ax, 3)
                fig.tight_layout()
                fig.savefig(FIG / f"{stem}.png")
                plt.close(fig)
                cols = [th_last[o]] + [series[k] for k in ("E", "Q_recess", "Q_chamber")] + [d[f"{film}__cav_n"][last][o]]
                write_dat(FIG / f"{stem}.dat", ["theta_deg", "E_mg_s", "Q_recess_mg_s", "Q_chamber_mg_s", "cav_nodes"],
                          [_zone("last_revolution", cols)],
                          title=f"{film} {condition} delta {dig} um: film mass error E = in - out - dV/dt (stored definition) and end flows, last revolution")
                for end in ("recess", "chamber"):
                    stem = f"parts_{film}_{end}_{CONDITION_DIR[condition]}_d{dig:03d}"
                    fig, ax = plt.subplots(figsize=(5.8, 3.6), dpi=200)
                    styles = {"total": ("k", "-", 1.5), "P": ("#1F5BD8", "--", 1.1), "S": ("#2E9E44", "-.", 1.1),
                              "Q": ("#8E44AD", ":", 1.3), "C": ("#E8400C", "-", 0.9)}
                    cols = [th_last[o]]
                    for part in PARTS:
                        val = d[f"{film}__{end}_{part}"][last][o]
                        c, ls_, lw = styles[part]
                        ax.plot(th_last[o], val, color=c, ls=ls_, lw=lw, label=PART_LABEL[part])
                        cols.append(val)
                    ax.set_yscale("symlog", linthresh=max(1.0, 1e-3 * float(np.max(np.abs(cols[1])))))
                    ax.set_xlim(0, 360)
                    ax.set_xticks(range(0, 361, 90))
                    ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
                    ax.set_ylabel(f"{END_LABEL[end]} 끝 유량 (mg/s)", fontfamily="Malgun Gothic")
                    ax.grid(alpha=0.3)
                    _legend_above(ax, 5)
                    fig.tight_layout()
                    fig.savefig(FIG / f"{stem}.png")
                    plt.close(fig)
                    write_dat(FIG / f"{stem}.dat", ["theta_deg", "Q_total_mg_s", "Q_pressure_mg_s", "Q_shear_mg_s", "Q_squeeze_mg_s", "Q_cavitation_mg_s"],
                              [_zone("last_revolution", cols)],
                              title=f"{film} {end} end flow split, {condition} delta {dig} um, last revolution; + toward the chamber end")
            # ---------------- component table (cycle statistics, 10 revolutions)
            for film in FILMS:
                for end in ("recess", "chamber"):
                    tot = d[f"{film}__{end}_total"]
                    for part in PARTS:
                        val = d[f"{film}__{end}_{part}"]
                        summary["cases"][f"{condition}_d{dig:03d}"][f"{film}_{end}_{part}_rms"] = float(np.sqrt(np.mean(val**2)))
                        summary["cases"][f"{condition}_d{dig:03d}"][f"{film}_{end}_{part}_mean"] = float(np.mean(val))
                    summary["cases"][f"{condition}_d{dig:03d}"][f"{film}_{end}_total_rms_check"] = float(np.sqrt(np.mean(tot**2)))

    def write(name, rows, note):
        with open(OUT / name, "w", newline="", encoding="utf-8-sig") as h:
            w = csv.writer(h)
            w.writerow([f"# {note}"])
            dw = csv.DictWriter(h, fieldnames=list(rows[0]))
            dw.writeheader()
            for r in rows:
                dw.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})

    write("checks.csv", check_rows, "재생(적분 없음)과 저장된 진단 실행의 일치: 막 끝 유량, 질량 오차, 중첩, 캐비테이션 절점 수")
    write("h4_reproduction.csv", h4_rows, "H4 재현: rms(E) / rms([크랭크 쪽, 챔버 쪽 유량]), 10 회전")
    write("reliability.csv", rel_rows, "막 끝별 방향 신뢰: |E| > 0.1|Q_end|이면 신뢰 불가, 크랭크각은 참값")
    write("jet_windows.csv", jet_rows, "실험 제트 구간(토출 0–90°, 흡입 180–270°)의 막 끝별 신뢰")
    write("cavitation.csv", cav_rows, "막별 캐비테이션 크랭크각 구간(참값), 캐비테이션 압력은 해석기 값")
    write("jfo_list.csv", jfo_rows, "JFO(Jakobsson–Floberg–Olsson) 교체 필요: 방향 신뢰 불가이면서 그 프레임에 캐비테이션이 있는 막 끝")
    comp = []
    for key, val in summary["cases"].items():
        for film in FILMS:
            for end in ("recess", "chamber"):
                comp.append({
                    "case": key, "film": FILM_LABEL[film], "end": END_LABEL[end],
                    **{f"rms_{p}_mg_s": val[f"{film}_{end}_{p}_rms"] for p in PARTS},
                    **{f"mean_{p}_mg_s": val[f"{film}_{end}_{p}_mean"] for p in PARTS},
                })
    write("components.csv", comp, "막 끝 유량 성분(10 회전 rms와 평균, mg/s): 전체 = 압력 + 전단 + 압착 + 캐비테이션 보정")
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    return summary


def _trust_map(plt, keys, th_bins, grid, condition, dig, variant) -> None:
    """Film end x crank angle map of the share of revolutions with |E| > 0.1 |Q_end|."""

    stem = f"trust_map{variant}_{CONDITION_DIR[condition]}_d{dig:03d}"
    what = "Gümbel 부분 $E_G$" if variant else "$E$"
    fig, ax = plt.subplots(figsize=(7.2, 3.8), dpi=200)
    mesh = ax.pcolormesh(np.r_[th_bins - 0.25, th_bins[-1] + 0.25], np.arange(len(keys) + 1), grid,
                         cmap="Greys", vmin=0.0, vmax=1.0, shading="flat")
    ax.set_yticks(np.arange(len(keys)) + 0.5)
    ax.set_yticklabels([f"{FILM_LABEL[k.rsplit('_', 1)[0]]} {END_LABEL[k.rsplit('_', 1)[1]]}" for k in keys],
                       fontfamily="Malgun Gothic", fontsize=9)
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 45))
    ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
    for lo_, hi_ in JET_WINDOWS.values():
        ax.axvline(lo_, color="#E8400C", lw=0.8, ls="--")
        ax.axvline(hi_, color="#E8400C", lw=0.8, ls="--")
    cb = fig.colorbar(mesh, ax=ax, pad=0.02)
    sym = r"|E_G|" if variant else r"|E|"
    cb.set_label(f"방향 신뢰 불가 회전 비율 (${sym} > 0.1\\,|Q_\\mathrm{{end}}|$)", fontfamily="Malgun Gothic", fontsize=9)
    ax.set_title(f"{CONDITIONS[condition]}, $\\delta$ = {dig} µm, 오차: {what}", fontfamily="Malgun Gothic", fontsize=10)
    ax.invert_yaxis()
    fig.tight_layout()
    fig.savefig(FIG / f"{stem}.png")
    plt.close(fig)
    _write_map_dat(FIG / f"{stem}.dat", th_bins, keys, grid, condition, dig)
    with open(OUT / f"{stem}.csv", "w", newline="", encoding="utf-8-sig") as h:
        w = csv.writer(h)
        which = "Gümbel 부분 E_G" if variant else "저장된 정의의 E"
        w.writerow([f"# 막 끝 × 크랭크각(참값) 신뢰 지도: 10 회전 중 |오차| > 0.1|Q_end|인 회전의 비율 (0 = 모든 회전에서 방향 신뢰), 오차 = {which}"])
        w.writerow(["theta_deg", *keys])
        for i, th in enumerate(th_bins):
            w.writerow([f"{th:.2f}", *[f"{grid[k, i]:.2f}" for k in range(len(keys))]])


def _zone(title: str, cols: list[np.ndarray]):
    from mochi.film9.io import point_zone

    return point_zone(title, cols)


def _write_map_dat(path: Path, theta: np.ndarray, keys: list[str], grid: np.ndarray, condition: str, dig: int) -> None:
    """Ordered 2-D zone: I = crank angle, J = film end index (1..8)."""

    lines = [
        f'TITLE = "Trust map {condition} delta {dig} um: share of 10 revolutions with |E| > 0.1 |Q_end|"',
        'VARIABLES = "theta_deg" "end_index" "unreliable_share"',
        f'DATASETAUXDATA physics="{physics_fingerprint()}"',
        f'DATASETAUXDATA ends="{";".join(f"{i + 1}={k}" for i, k in enumerate(keys))}"',
        f'ZONE T="trust_map", I={theta.size}, J={len(keys)}, ZONETYPE=ORDERED, DATAPACKING=POINT',
    ]
    for j in range(len(keys)):
        for i, th in enumerate(theta):
            lines.append(f"{th:.4f} {j + 1} {grid[j, i]:.4f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    rep = sub.add_parser("replay")
    rep.add_argument("--workers", type=int, default=8)
    sub.add_parser("analyse")
    args = parser.parse_args()
    if args.command == "replay":
        replay_all(args.workers)
    else:
        analyse()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
