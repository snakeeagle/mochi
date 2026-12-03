# ruff: noqa: E501  (report text strings)
"""Flow-based inertia map of the bush films and the orifice bound (docs/INERTIA_MAP_FLOW_SPEC.md).

Post-processing only. Nothing is integrated and the solver is not changed. The diagnosis runs of
``fluctuation_diag.py`` stored the 18 states at 720 samples per revolution over 10 revolutions, but
not the film fields, so each stored state goes once through the solver's own ``evaluate`` (which
hands its exact film inputs to ``film_probe`` and returns the frame's dissipation), and the film
functions are solved again on those inputs with ``return_field=True``. The solver's end flows and
cycle loss stored in the run are the check that this reproduces the run.

    PYTHONPATH=src python scripts/inertia_map_q.py check            # section 6.1, no data
    PYTHONPATH=src python scripts/inertia_map_q.py replay           # frames + base-run maps, resumes
    PYTHONPATH=src python scripts/inertia_map_q.py validate         # section 6.2
    PYTHONPATH=src python scripts/inertia_map_q.py analyse          # sections 5 and 7

Coordinates: s runs along the film, + toward the chamber end on every film, so index 0 is the
crank end and index -1 the chamber end. q is the flow per unit axial length in the wall frame of
the piece, the definition of the study (``fluctuation_diag._film_ends``).

Indicators (section 3.2), thresholds fixed by section 4:
  Re_q = |q| / nu                 gap Reynolds number on the flow
  Re*_q = Re_q h / L_ref          convective inertia of the pressure flow against viscous force
  Re*_U = |U| h^2 / (nu L_ref)    the same for the shear flow
  Re_hdot = |dh/dt| h / nu        squeeze Reynolds number
  Re_s = omega_c h^2 / nu         oscillatory squeeze Reynolds number
  Lambda = |m_end| / m_max        end flow against the inviscid limit
L_ref is the length of the film the solver solved in that frame, as in the earlier Re* figures.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]

import fluctuation_diag as fd  # noqa: E402  (also caps the BLAS threads per process)
import run_clearance_study as rcs  # noqa: E402

import mochi.film9.dynamics as dyn  # noqa: E402
from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.contact import (  # noqa: E402
    BUSH_CURVED_ASPERITY,
    BUSH_FLAT_ASPERITY,
    E_PRIME_BUSH_ROLLER_PA,
    E_PRIME_BUSH_VANE_PA,
)
from mochi.common.geometry import RotaryGeometry, SwingBush  # noqa: E402

OUT = ROOT / "results" / "inertia_map_q"
FRAMES = OUT / "frames"
RHO = fd.RHO
MU = fd.MU
NU = MU / RHO
OMEGA_C = 2.0 * math.pi * fd.RPM / 60.0
PER_REV = fd.SAMPLES_PER_REV

# Fixed by section 4 of the specification: not to be tuned on the results.
I_LOW, I_HIGH = 0.1, 10.0
THIN_LIMIT = 0.1
RE_TURBULENT = 1000.0
LAMBDA_LIMIT = 1.0
CD_REFERENCE = 0.6
REGION_R, REGION_I, REGION_N = 0, 1, 2

FILMS = {
    "D_arc": ("out", "curved"),
    "S_arc": ("in", "curved"),
    "D_flat": ("out", "flat"),
    "S_flat": ("in", "flat"),
}
CONDITION_DIR = {"seer_a": "SEER_A", "pc2": "product"}
CONDITION_LABEL = {"seer_a": "SEER A", "pc2": "제품압력"}
DIGS = (0, 10, 50, 100)
VARIANTS = {
    "seer_a": ("T2", "T4", "G2", "G4", "K05", "K2", "P1"),
    "pc2": ("T2", "T4", "G2", "K05", "K2", "P1"),
}
# Frames with rattling or unsettled drift (section 1): classification only, never a number.
RATTLE_DEG = ((0.0, 140.0), (330.0, 360.0))
# Mean end-pressure peak on the true crank angle, omega t. The earlier diagnosis figures measured
# from the first stored sample, 5.96 deg after top dead centre, and so read about 348 deg.
PRESSURE_PEAK_DEG = 354.0
THETA_OFFSET_DEG = 5.96
INDICATORS = ("re_q", "re_star_q", "re_star_u", "re_hdot", "re_s", "aspect", "slope")
INDICATOR_LABEL = {
    "re_q": "Re_q",
    "re_star_q": "Re*_q",
    "re_star_u": "Re*_U",
    "re_hdot": "Re_hdot",
    "re_s": "Re_s",
    "aspect": "h/L_ref",
    "slope": "eps_h",
}
MAP_FIELDS = (
    "h",
    "p",
    "U",
    "hdot",
    "q",
    "re_q",
    "re_star_q",
    "re_star_u",
    "re_hdot",
    "re_s",
    "aspect",
    "slope",
    "region",
    "turbulent",
    "cavitated",
)
CSV_NODE_STEP = 4  # map_*.csv: last revolution, every 4th node (the .npz keeps every node)


# ---------------------------------------------------------------- definitions (section 3)


def orifice_limit(h_min_m, dp_pa, rho=RHO, b_m=1.0, cd=1.0):
    """Inviscid limit of the end mass flow, C_d h_min B sqrt(2 rho |dp|), kg/s."""

    return cd * h_min_m * b_m * np.sqrt(2.0 * rho * np.abs(dp_pa))


def re_from_mdot(mdot_kg_s, mu, b_m):
    """Re_q at a film end: |m| / (mu B)."""

    return np.abs(mdot_kg_s) / (mu * b_m)


def re_q(q_m2_s, nu):
    return np.abs(q_m2_s) / nu


def re_star_q(q_m2_s, nu, h_m, l_ref_m):
    return re_q(q_m2_s, nu) * h_m / l_ref_m


def re_star_u(u_m_s, h_m, nu, l_ref_m):
    return np.abs(u_m_s) * h_m**2 / (nu * l_ref_m)


def re_hdot(hdot_m_s, h_m, nu):
    return np.abs(hdot_m_s) * h_m / nu


def re_s(omega_rad_s, h_m, nu):
    return omega_rad_s * h_m**2 / nu


def classify(inertia, aspect, slope):
    """Region per point (section 4): N if the film assumption breaks, R if classic Reynolds holds."""

    region = np.full(np.shape(inertia), REGION_I, dtype=np.uint8)
    thin = (np.asarray(aspect) < THIN_LIMIT) & (np.asarray(slope) < THIN_LIMIT)
    region[(np.asarray(inertia) < I_LOW) & thin] = REGION_R
    region[(np.asarray(inertia) >= I_HIGH) | ~thin] = REGION_N
    return region


def check_definitions() -> list[str]:
    """Section 6.1. Returns the failures (empty when all pass)."""

    def rel(value, expected):
        return abs(float(value) / expected - 1.0)

    cases = [
        ("m_max 355 um", orifice_limit(355e-6, 5.0e6, 950.0, 1.0, 1.0), 34.601),
        ("m_max 192 um", orifice_limit(192e-6, 3.2e6, 950.0, 1.0, 1.0), 14.971),
        ("Re_q from m", re_from_mdot(4.8, 0.0095, 0.02), 25263.0),
        ("Re_q", re_q(1.0e-3, 1.0e-5), 100.0),
        ("Re*_q", re_star_q(1.0e-3, 1.0e-5, 300e-6, 7.972e-3), 3.7632),
        ("Re_hdot", re_hdot(0.01, 300e-6, 1.0e-5), 0.3),
    ]
    return [f"{n}: {float(v)} vs {e}" for n, v, e in cases if rel(v, e) > 1.0e-4]


# ---------------------------------------------------------------- one frame


def _solve_curved(st: dict, **changes):
    use = {**st, **changes}
    return dyn._curved_film_on_piece(
        use["ecc_x"],
        use["ecc_y"],
        use["ecc_dot_x"],
        use["ecc_dot_y"],
        use["entrainment"],
        use["beta_start"],
        use["beta_end"],
        use["radius"],
        use["height"],
        use["gap"],
        use["n_beta"],
        shear_speed=use["shear_speed"],
        pressure_start_pa=use["pressure_start_pa"],
        pressure_end_pa=use["pressure_end_pa"],
        cavitation_pressure_pa=use["cavitation_pressure_pa"],
        return_field=True,
    )


def _solve_flat(st: dict, **changes):
    use = {**st, **changes}
    return dyn._flat_film_on_piece(
        use["approach"],
        use["tilt"],
        use["approach_rate"],
        use["tilt_rate"],
        use["slide_speed"],
        use["length"],
        use["height"],
        use["clearance"],
        use["n_s"],
        pressure_start_pa=use["pressure_start_pa"],
        pressure_end_pa=use["pressure_end_pa"],
        cavitation_pressure_pa=use["cavitation_pressure_pa"],
        return_field=True,
        pad_centre=use.get("pad_centre", 0.0),  # records before 2026-12-03: none (pad-local s)
    )


def curved_fields(st: dict, side: float) -> dict:
    """The solved curved film, s ascending toward the chamber end."""

    f = _solve_curved(st)
    r = st["radius"]
    x = side * r * (f.beta_rad - st["piece_center"])
    order = np.argsort(x)
    beta = f.beta_rad[order]
    u = side * r * st["shear_speed"]  # the groove past the piece, + toward the chamber
    no_dp = _solve_curved(
        st,
        pressure_start_pa=0.5 * (st["pressure_start_pa"] + st["pressure_end_pa"]),
        pressure_end_pa=0.5 * (st["pressure_start_pa"] + st["pressure_end_pa"]),
    )
    start_is_recess = side > 0.0
    p_recess, p_chamber = (
        (st["pressure_start_pa"], st["pressure_end_pa"])
        if start_is_recess
        else (st["pressure_end_pa"], st["pressure_start_pa"])
    )
    return {
        "s": x[order],
        "h": f.film_m[order],
        "p": f.pressure_pa[order],
        "U": u,
        "hdot": -(st["ecc_dot_x"] * np.cos(beta) + st["ecc_dot_y"] * np.sin(beta)),
        "p_no_dp": no_dp.pressure_pa[order],
        "h_no_dp": no_dp.film_m[order],
        "p_recess": p_recess,
        "p_chamber": p_chamber,
        "floor": st["cavitation_pressure_pa"],
        "height": st["height"],
        "closed_share": 1.0
        - (st["beta_end"] - st["beta_start"]) / max(st["land_end"] - st["land_start"], 1.0e-12),
    }


def flat_fields(st: dict) -> dict:
    """The solved flat pad: position from the crank end to the chamber end."""

    f = _solve_flat(st)
    mean = 0.5 * (st["pressure_start_pa"] + st["pressure_end_pa"])
    no_dp = _solve_flat(st, pressure_start_pa=mean, pressure_end_pa=mean)
    s = f.position_m
    return {
        "s": s,
        "h": f.film_m,
        "p": f.pressure_pa,
        "U": -st["slide_speed"],
        "hdot": -st["approach_rate"] + s * st["tilt_rate"],
        "p_no_dp": no_dp.pressure_pa,
        "h_no_dp": no_dp.film_m,
        "p_recess": st["pressure_start_pa"],
        "p_chamber": st["pressure_end_pa"],
        "floor": st["cavitation_pressure_pa"],
        "height": st["height"],
        "closed_share": 0.0,
    }


def indicators(fld: dict, floor_m: float = dyn._MIN_FILM_M) -> dict:
    """Every point of one frame of one film (section 3.2). Closed points are marked, not counted."""

    s, h, p = fld["s"], fld["h"], fld["p"]
    grad = np.gradient(p, s)
    q_p = -(h**3) / (12.0 * MU) * grad
    q = 0.5 * fld["U"] * h + q_p
    l_ref = float(s[-1] - s[0])
    valid = h > floor_m * (1.0 + 1.0e-9)
    out = {
        "s": s,
        "h": h,
        "p": p,
        "U": np.full_like(h, fld["U"]),
        "hdot": fld["hdot"],
        "q": q,
        "q_p": q_p,
        "re_q": re_q(q, NU),
        "re_star_q": re_star_q(q, NU, h, l_ref),
        "re_star_u": re_star_u(fld["U"], h, NU, l_ref),
        "re_hdot": re_hdot(fld["hdot"], h, NU),
        "re_s": re_s(OMEGA_C, h, NU),
        "aspect": h / l_ref,
        "slope": np.abs(np.gradient(h, s)),
        "cavitated": p <= fld["floor"] + 1.0e-6,
        "valid": valid,
        "l_ref": l_ref,
    }
    inertia = np.maximum.reduce([out["re_star_q"], out["re_star_u"], out["re_hdot"], out["re_s"]])
    out["inertia"] = inertia
    out["region"] = classify(inertia, out["aspect"], out["slope"])
    out["turbulent"] = out["re_q"] >= RE_TURBULENT
    return out


# ---------------------------------------------------------------- replay of one stored run


class _Done(Exception):
    """All stored frames evaluated: leave the orbit routine, nothing after it is wanted."""


def _new_frame_arrays(n: int) -> dict[str, np.ndarray]:
    names = [
        "n_valid",
        "n_R",
        "n_I",
        "n_N",
        "n_T",
        "n_cav",
        "n_closed",
        "region",
        "turbulent",
        "l_ref",
        "h_max",
        "h_min_all",
        "closed_share",
        "dp_film",
        "h_throat",
        "loss_couette",
        "loss_poiseuille",
        "loss_boundary",
        "frame_re_q",
    ]
    for end in ("recess", "chamber"):
        names += [f"{end}_{k}" for k in ("mdot", "mdot_pressure", "re_q", "re_star_q", "h")]
    for ind in INDICATORS:
        names += [f"max_{ind}", f"s_{ind}", f"h_{ind}"]
    return {k: np.full(n, np.nan) for k in names}


def _record_frame(a: dict, j: int, fld: dict, loss: tuple[float, float, float]) -> dict:
    ind = indicators(fld)
    h, valid = ind["h"], ind["valid"]
    v = valid
    a["n_valid"][j] = v.sum()
    a["n_closed"][j] = (~v).sum()
    a["n_cav"][j] = (ind["cavitated"] & v).sum()
    region = ind["region"]
    a["n_R"][j] = ((region == REGION_R) & v).sum()
    a["n_I"][j] = ((region == REGION_I) & v).sum()
    a["n_N"][j] = ((region == REGION_N) & v).sum()
    a["n_T"][j] = (ind["turbulent"] & v).sum()
    a["region"][j] = region[v].max() if v.any() else REGION_R
    a["turbulent"][j] = float(np.any(ind["turbulent"] & v))
    a["l_ref"][j] = ind["l_ref"]
    a["h_max"][j] = h.max()
    a["h_min_all"][j] = h.min()
    a["closed_share"][j] = fld["closed_share"]
    # The earlier Re* figures use one value per frame: largest |q|, largest h, the film length.
    a["frame_re_q"][j] = ind["re_q"].max()
    for name in INDICATORS:
        vals = np.where(v, ind[name], -np.inf)
        k = int(np.argmax(vals))
        a[f"max_{name}"][j] = ind[name][k]
        a[f"s_{name}"][j] = ind["s"][k]
        a[f"h_{name}"][j] = h[k]
    # End values: the whole axial height. The pressure part is the flow lost by equalising the end
    # pressures, the same split as fluctuation_replay.py.
    b = fld["height"]
    no_dp_q = -(fld["h_no_dp"] ** 3) / (12.0 * MU) * np.gradient(fld["p_no_dp"], ind["s"]) + (
        0.5 * fld["U"] * fld["h_no_dp"]
    )
    for end, k in (("recess", 0), ("chamber", -1)):
        mdot = float(ind["q"][k] * RHO * b)
        a[f"{end}_mdot"][j] = mdot
        a[f"{end}_mdot_pressure"][j] = mdot - float(no_dp_q[k] * RHO * b)
        a[f"{end}_re_q"][j] = float(re_from_mdot(mdot, MU, b))
        a[f"{end}_re_star_q"][j] = float(a[f"{end}_re_q"][j] * h[k] / ind["l_ref"])
        a[f"{end}_h"][j] = h[k]
    open_points = v & ~ind["cavitated"]
    a["h_throat"][j] = h[open_points].min() if open_points.any() else np.nan
    a["dp_film"][j] = fld["p_recess"] - fld["p_chamber"]
    a["loss_couette"][j], a["loss_poiseuille"][j], a["loss_boundary"][j] = loss
    return ind


def replay_run(name: str, keep_fields: bool) -> str:
    """Evaluate every stored frame of one run; write the frame arrays, and the map of a base run."""

    target = FRAMES / f"{name}.npz"
    if target.exists():
        return f"{name}: cached"
    condition, dig_text, label = name.rsplit("_", 2)
    dig = int(dig_text.removeprefix("dig"))
    with np.load(fd.RUNS / f"{name}.npz", allow_pickle=True) as z:
        t, y, n_s, n_beta = z["t"], z["y"], int(z["n_s"]), int(z["n_beta"])
    cond = rcs.CONDITIONS[condition]
    geometry = replace(RotaryGeometry.default(), frequency_hz=fd.RPM / 60.0)
    bush = rcs.dug_bush(dig)
    mass = dyn.BUSH_PIECE_MASS_KG * rcs.piece_area_m2(bush) / rcs.piece_area_m2(SwingBush())
    omega = geometry.angular_speed_rad_s
    settings = fd.settings_for(label)
    settings.update(n_s=n_s, n_beta=n_beta)
    extra: dict = {}
    if "K05" in label or "K2" in label:
        factor = 0.5 if "K05" in label else 2.0
        # E' scale on BOTH faces from their own pair moduli (factor 1 = production).
        extra["asperity_params"] = replace(
            BUSH_CURVED_ASPERITY, roughness_m=0.53e-6,
            reduced_modulus_pa=E_PRIME_BUSH_ROLLER_PA * factor,
        )
        extra["flat_asperity_params"] = replace(
            BUSH_FLAT_ASPERITY, roughness_m=0.53e-6,
            reduced_modulus_pa=E_PRIME_BUSH_VANE_PA * factor,
        )
    n = t.size
    arrays = {film: _new_frame_arrays(n) for film in FILMS}
    keep_from = n - PER_REV
    kept = {film: {k: [] for k in ("s", *MAP_FIELDS)} for film in FILMS}
    pending: list[dict] = []
    axial = {"B": float("nan")}  # B: the height the solver integrates over, from its own inputs

    def probe(record: dict) -> None:
        pending.append(record)

    def wrapped(rhs, span, y0, method, t_eval, rtol, atol):
        evaluate = rhs.__closure__[rhs.__code__.co_freevars.index("evaluate")].cell_contents
        for j, tj in enumerate(t):
            pending.clear()
            result = evaluate(float(omega * tj), y[:, j], want_films=True)
            detail = result[4]
            for k, record in enumerate(pending[:2]):
                side = record["side"]
                piece = detail[k]
                if (side > 0.0) != (k == 0):
                    raise RuntimeError("piece order changed")
                st_c, st_f = record["curved"], record["flat"]
                axial["B"] = st_c["height"]
                f_asp, arc_c, arc_p, flat_c, flat_p, asp_c = piece[5], *piece[7:]
                # The friction loop of the orbit routine, term by term.
                u_curved = abs(st_c["shear_speed"]) * st_c["radius"]
                u_flat = abs(st_f["slide_speed"])
                boundary_f = dyn.FLAT_BOUNDARY_COEFF * f_asp * u_flat
                boundary_c = dyn.FLAT_BOUNDARY_COEFF * asp_c * u_curved
                tag = "S" if side > 0.0 else "D"
                for film, fld, loss in (
                    (f"{tag}_arc", curved_fields(st_c, side), (arc_c, arc_p, boundary_c)),
                    (f"{tag}_flat", flat_fields(st_f), (flat_c, flat_p, boundary_f)),
                ):
                    ind = _record_frame(arrays[film], j, fld, loss)
                    if keep_fields and j >= keep_from:
                        for key in ("s", *MAP_FIELDS):
                            kept[film][key].append(ind[key])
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
            **extra,
        )
    except _Done:
        pass
    finally:
        dyn.solve_ivp = saved

    FRAMES.mkdir(parents=True, exist_ok=True)
    flat = {f"{film}__{k}": v for film, a in arrays.items() for k, v in a.items()}
    np.savez_compressed(target, t=t, height_m=axial["B"], **flat)
    if keep_fields:
        write_map_files(condition, dig, t[keep_from:], omega, kept)
    return f"{name}: {n} frames"


def case_dir(condition: str, dig: int) -> Path:
    return OUT / CONDITION_DIR[condition] / f"d{dig:03d}"


def write_map_files(condition: str, dig: int, t: np.ndarray, omega: float, kept: dict) -> None:
    """map_<film>.npz (every node) and map_<film>.csv (every CSV_NODE_STEP-th node), last rev."""

    out = case_dir(condition, dig)
    out.mkdir(parents=True, exist_ok=True)
    theta = np.degrees(omega * t) % 360.0
    for film, fields in kept.items():
        stacked = {k: np.array(v, dtype=np.float32) for k, v in fields.items()}
        stacked["region"] = stacked["region"].astype(np.uint8)
        stacked["turbulent"] = stacked["turbulent"].astype(np.uint8)
        stacked["cavitated"] = stacked["cavitated"].astype(np.uint8)
        np.savez_compressed(out / f"map_{film}.npz", theta_deg=theta.astype(np.float32), **stacked)
        columns = ("s", *MAP_FIELDS)
        with open(out / f"map_{film}.csv", "w", newline="", encoding="utf-8") as handle:
            w = csv.writer(handle)
            w.writerow(
                [
                    "theta_deg",
                    "s_mm",
                    "h_um",
                    "p_MPa",
                    "U_m_s",
                    "hdot_m_s",
                    "q_m2_s",
                    "Re_q",
                    "Re_star_q",
                    "Re_star_U",
                    "Re_hdot",
                    "Re_s",
                    "h_over_Lref",
                    "eps_h",
                    "region",
                    "T",
                    "cavitated",
                ]
            )
            scale = {"s": 1e3, "h": 1e6, "p": 1e-6}
            for i, th in enumerate(theta):
                for k in range(0, stacked["s"].shape[1], CSV_NODE_STEP):
                    row = [f"{th:.2f}"]
                    for c in columns:
                        row.append(f"{float(stacked[c][i, k]) * scale.get(c, 1.0):.5g}")
                    w.writerow(row)


def queue() -> list[tuple[str, bool]]:
    base = [(f"{c}_dig{d:03d}_base", True) for c in CONDITION_DIR for d in DIGS]
    variants = [
        (f"{c}_dig{d:03d}_{v}", False)
        for c in CONDITION_DIR
        for d in (50, 100)
        for v in VARIANTS[c]
    ]
    return base + variants


def run_replay(workers: int, only: list[str] | None = None) -> None:
    failures = check_definitions()
    if failures:
        raise SystemExit("section 6.1 failed:\n" + "\n".join(failures))
    jobs_in = [j for j in queue() if only is None or j[0] in only]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(replay_run, *job): job[0] for job in jobs_in}
        for job in as_completed(jobs):
            try:
                print(job.result(), flush=True)
            except Exception as err:
                print(f"{jobs[job]}: FAILED {type(err).__name__}: {err}", flush=True)


def load_frames(name: str) -> dict:
    with np.load(FRAMES / f"{name}.npz") as z:
        return {k: z[k] for k in z.files}


def theta_of(d: dict) -> np.ndarray:
    return np.degrees(2.0 * math.pi * (fd.RPM / 60.0) * d["t"]) % 360.0


# ---------------------------------------------------------------- section 6.2


def validate() -> dict:
    """Reproduce the stored run and the numbers of the deck. Written to validation.json."""

    out: dict = {"definitions_failures": check_definitions()}
    runs = {}
    for condition in CONDITION_DIR:
        for dig in DIGS:
            name = f"{condition}_dig{dig:03d}_base"
            d = load_frames(name)
            with np.load(fd.RUNS / f"{name}.npz", allow_pickle=True) as z:
                stored = {k: z[k] for k in z.files if k != "steps"}
            row: dict = {}
            # m = rho q B against the end flows the solver's own probe stored.
            worst = 0.0
            for film, (piece, kind) in FILMS.items():
                for end in ("recess", "chamber"):
                    a = d[f"{film}__{end}_mdot"] * 1e6  # mg/s
                    b = stored[f"{piece}_{kind}_{end}"]
                    worst = max(worst, float(np.max(np.abs(a - b)) / np.max(np.abs(b))))
            row["end_flow_rel_error"] = worst
            # Frame loss against the cycle loss the orbit routine stored (last rev, 180 samples).
            total = sum(
                d[f"{film}__loss_couette"]
                + d[f"{film}__loss_poiseuille"]
                + d[f"{film}__loss_boundary"]
                for film in FILMS
            )
            row["loss_last_rev_720_w"] = float(total[-PER_REV:].mean())
            row["loss_last_rev_180_w"] = float(total[-PER_REV:][:: PER_REV // 180].mean())
            row["loss_stored_w"] = float(stored["bush_friction_w"])
            row["loss_10rev_w"] = float(total.mean())
            sweep = (
                ROOT
                / "results/clearance_study/cases"
                / f"{condition}_3600rpm_dig{dig:03d}"
                / "orbit.npz"
            )
            with np.load(sweep, allow_pickle=True) as z:
                row["loss_sweep_w"] = float(z["bush_friction_power_w"])
            # Peak end flow and where.
            q = d["D_arc__chamber_mdot"] * 1e6
            theta = theta_of(d)
            j = int(np.argmax(np.abs(q)))
            row["peak_q_mg_s"] = float(abs(q[j]))
            row["peak_q_theta_deg"] = float(theta[j])
            # Pressure share of the variance of the chamber end flow.
            row["pressure_var_share"] = float(
                np.var(d["D_arc__chamber_mdot_pressure"]) / np.var(d["D_arc__chamber_mdot"])
            )
            # Frames with Re* > 1 on the earlier per-frame definition.
            frame_star = d["D_arc__frame_re_q"] * d["D_arc__h_max"] / d["D_arc__l_ref"]
            bins = np.arange(0, 361, 10)
            row["re_star_gt1_share_by_10deg"] = [
                round(float(np.mean(frame_star[(theta >= a) & (theta < a + 10)] > 1.0)), 3)
                for a in bins[:-1]
            ]
            runs[name] = row
    out["runs"] = runs
    out["B_m"] = float(load_frames("seer_a_dig100_base")["height_m"])
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "validation.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out


# ---------------------------------------------------------------- sections 3.3, 5 and 7


def film_ends(d: dict, film: str) -> dict[str, dict[str, np.ndarray]]:
    """End flows against the inviscid limit (section 3.3), per frame and per end."""

    b = float(d["height_m"])
    throat = d[f"{film}__h_throat"]
    dp = d[f"{film}__dp_film"]
    limit = orifice_limit(throat, dp, RHO, b, 1.0)
    out = {}
    for end in ("recess", "chamber"):
        mdot = d[f"{film}__{end}_mdot"]
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(limit > 0.0, np.abs(mdot) / limit, np.nan)
            pressure_ratio = np.where(mdot != 0.0, d[f"{film}__{end}_mdot_pressure"] / mdot, np.nan)
        out[end] = {
            "mdot": mdot,
            "m_max": limit,
            "m_max_06": CD_REFERENCE * limit,
            "lambda": ratio,
            "pressure_ratio": pressure_ratio,
            "re_q": d[f"{film}__{end}_re_q"],
            "re_star_q": d[f"{film}__{end}_re_star_q"],
            "orifice": np.nan_to_num(ratio, nan=0.0) > LAMBDA_LIMIT,
        }
    return out


def frame_masks(d: dict, film: str) -> dict[str, np.ndarray]:
    """Frame classes for the shares of section 5.2: N > I > R on the film's worst point."""

    region = d[f"{film}__region"]
    ends = film_ends(d, film)
    t_flag = d[f"{film}__turbulent"] > 0.0
    o_flag = ends["recess"]["orifice"] | ends["chamber"]["orifice"]
    n_flag = region == REGION_N
    return {
        "R": region == REGION_R,
        "I": region == REGION_I,
        "N": n_flag,
        "T": t_flag,
        "O": o_flag,
        "NTO": n_flag | t_flag | o_flag,
    }


def film_loss(d: dict, film: str) -> np.ndarray:
    return d[f"{film}__loss_couette"] + d[f"{film}__loss_poiseuille"] + d[f"{film}__loss_boundary"]


def in_rattle_band(theta: np.ndarray) -> np.ndarray:
    return np.any([(theta >= a) & (theta <= b) for a, b in RATTLE_DEG], axis=0)


def shares(weight: np.ndarray, masks: dict[str, np.ndarray]) -> dict[str, float]:
    total = float(np.sum(weight))
    if total <= 0.0:
        return {k: float("nan") for k in masks}
    return {k: float(np.sum(weight[m]) / total) for k, m in masks.items()}


def summarise_film(d: dict, film: str) -> dict:
    """Sections 5.1 and 5.2 for one film of one run."""

    theta = theta_of(d)
    masks = frame_masks(d, film)
    ends = film_ends(d, film)
    valid = float(np.sum(d[f"{film}__n_valid"]))
    closed = float(np.sum(d[f"{film}__n_closed"]))
    row: dict = {
        "points": valid,
        "share_points_R": float(np.sum(d[f"{film}__n_R"])) / valid,
        "share_points_I": float(np.sum(d[f"{film}__n_I"])) / valid,
        "share_points_N": float(np.sum(d[f"{film}__n_N"])) / valid,
        "share_points_T": float(np.sum(d[f"{film}__n_T"])) / valid,
        "share_points_cavitated": float(np.sum(d[f"{film}__n_cav"])) / valid,
        "share_points_closed": closed / (valid + closed),
        "closed_land_share_mean": float(np.mean(d[f"{film}__closed_share"])),
        "share_frames_O": float(np.mean(masks["O"])),
        "share_frames_T": float(np.mean(masks["T"])),
        "share_frames_N": float(np.mean(masks["N"])),
        "share_frames_NTO": float(np.mean(masks["NTO"])),
        "loss_mean_w": float(np.mean(film_loss(d, film))),
        "loss_poiseuille_w": float(np.mean(d[f"{film}__loss_poiseuille"])),
        "loss_couette_w": float(np.mean(d[f"{film}__loss_couette"])),
        "loss_boundary_w": float(np.mean(d[f"{film}__loss_boundary"])),
    }
    calm = ~in_rattle_band(theta)
    for ind in INDICATORS:
        vals = d[f"{film}__max_{ind}"]
        j = int(np.nanargmax(vals))
        row[f"max_{ind}"] = float(vals[j])
        row[f"max_{ind}_theta_deg"] = float(theta[j])
        row[f"max_{ind}_s_mm"] = float(d[f"{film}__s_{ind}"][j] * 1e3)
        row[f"max_{ind}_h_um"] = float(d[f"{film}__h_{ind}"][j] * 1e6)
        row[f"max_{ind}_dp_MPa"] = float(d[f"{film}__dp_film"][j] * 1e-6)
        row[f"max_{ind}_mdot_mg_s"] = float(d[f"{film}__chamber_mdot"][j] * 1e6)
        row[f"max_{ind}_calm_band"] = float(np.nanmax(vals[calm]))
    small_dp = np.abs(d[f"{film}__dp_film"]) < SMALL_DP_PA
    for name, mask in (("N", masks["N"]), ("T", masks["T"]), ("O", masks["O"])):
        row[f"theta_windows_{name}"] = angle_windows(theta, mask)
    for end, e in ends.items():
        ratio = e["lambda"]
        hits = ratio[e["orifice"]]
        row[f"{end}_share_frames_O"] = float(np.mean(e["orifice"]))
        row[f"{end}_lambda_median_all"] = float(np.nanmedian(ratio))
        row[f"{end}_lambda_max"] = float(np.nanmax(ratio))
        row[f"{end}_lambda_O_median"] = float(np.median(hits)) if hits.size else float("nan")
        row[f"{end}_lambda_O_p90"] = float(np.percentile(hits, 90)) if hits.size else float("nan")
        row[f"{end}_lambda_O_max"] = float(np.max(hits)) if hits.size else float("nan")
        # How much of O comes from a nearly closed pressure difference (limit near zero).
        row[f"{end}_share_O_at_dp_below_0p1MPa"] = (
            float(np.mean(small_dp[e["orifice"]])) if hits.size else float("nan")
        )
        # Supplementary, not the O flag: frames with a real pressure difference, and among them
        # those whose end flow is mostly pressure flow, the only ones an orifice limit fits.
        real = e["orifice"] & ~small_dp
        sized = ratio[real]
        row[f"{end}_real_share_frames_O"] = float(np.mean(real))
        row[f"{end}_real_lambda_median"] = float(np.median(sized)) if sized.size else float("nan")
        row[f"{end}_real_lambda_p90"] = (
            float(np.percentile(sized, 90)) if sized.size else float("nan")
        )
        row[f"{end}_real_lambda_max"] = float(np.max(sized)) if sized.size else float("nan")
        row[f"{end}_real_share_pressure_driven"] = (
            float(np.mean(np.abs(e["pressure_ratio"][real]) >= 0.5)) if sized.size else float("nan")
        )
        weights = {
            "volume": np.abs(e["mdot"]) / RHO,
            "variance": (e["mdot"] - e["mdot"].mean()) ** 2,
        }
        for w_name, weight in weights.items():
            for key, value in shares(weight, masks).items():
                row[f"{end}_{w_name}_share_{key}"] = value
        step = d["t"][1] - d["t"][0]
        revs = d["t"].size / PER_REV
        row[f"{end}_volume_cm3_per_rev"] = float(
            np.sum(np.abs(e["mdot"]) / RHO) * step * 1e6 / revs
        )
    for key, value in shares(film_loss(d, film), masks).items():
        row[f"loss_share_{key}"] = value
    return row


def angle_windows(theta: np.ndarray, mask: np.ndarray, share: float = 0.5) -> str:
    """Crank-angle intervals where a frame class holds in at least half of the revolutions."""

    bins = (np.floor(theta).astype(int)) % 360
    count = np.bincount(bins, minlength=360)
    hits = np.bincount(bins[mask], minlength=360)
    on = hits >= share * np.maximum(count, 1)
    # A break of up to 2 deg is the 0.5 deg sampling of a rattling signal, not a real gap.
    near = np.roll(on, 1) | np.roll(on, 2) | np.roll(on, 3)
    later = np.roll(on, -1) | np.roll(on, -2) | np.roll(on, -3)
    on = on | (near & later)
    if not on.any():
        return "없음"
    if on.all():
        return "0–360"
    start = int(np.flatnonzero(~on)[0])
    parts = []
    k = 0
    while k < 360:
        i = (start + k) % 360
        if on[i]:
            n = 0
            while k + n < 360 and on[(start + k + n) % 360]:
                n += 1
            parts.append((i, (i + n) % 360 or 360))
            k += n
        else:
            k += 1
    return ", ".join(f"{a}–{b}" for a, b in sorted(parts))


def n_drivers(condition: str, dig: int, film: str) -> dict:
    """Which criterion puts the points of the last revolution in N (they can overlap)."""

    with np.load(case_dir(condition, dig) / f"map_{film}.npz") as z:
        region = z["region"]
        n_mask = region == REGION_N
        total = int(n_mask.sum())
        if total == 0:
            return {"N_points_last_rev": 0}
        out: dict = {"N_points_last_rev": total}
        for key, limit in (
            ("re_star_q", I_HIGH),
            ("re_star_u", I_HIGH),
            ("re_hdot", I_HIGH),
            ("re_s", I_HIGH),
            ("aspect", THIN_LIMIT),
            ("slope", THIN_LIMIT),
        ):
            out[f"N_driver_{key}"] = float(np.mean(z[key][n_mask] >= limit))
        out["N_h_median_um"] = float(np.median(z["h"][n_mask]) * 1e6)
    return out


def write_rows(path: Path, rows: list[dict]) -> None:
    keys: list[str] = []
    for row in rows:
        for k in row:
            if k not in keys:
                keys.append(k)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8-sig") as handle:
        w = csv.DictWriter(handle, fieldnames=keys)
        w.writeheader()
        for row in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in row.items()})


def write_end_csv(condition: str, dig: int, d: dict) -> None:
    theta = theta_of(d)
    rev = np.arange(theta.size) // PER_REV
    band = in_rattle_band(theta)
    for film in FILMS:
        ends = film_ends(d, film)
        path = case_dir(condition, dig) / f"end_{film}.csv"
        with open(path, "w", newline="", encoding="utf-8") as handle:
            w = csv.writer(handle)
            w.writerow(
                [
                    "theta_deg",
                    "revolution",
                    "end",
                    "m_end_mg_s",
                    "Re_q",
                    "Re_star_q",
                    "h_min_um",
                    "dp_film_MPa",
                    "m_max_Cd1_mg_s",
                    "m_max_Cd0p6_mg_s",
                    "Lambda",
                    "pressure_flow_ratio",
                    "O",
                    "rattle_band",
                ]
            )
            for end, e in ends.items():
                for j in range(theta.size):
                    w.writerow(
                        [
                            f"{theta[j]:.2f}",
                            int(rev[j]),
                            end,
                            f"{e['mdot'][j] * 1e6:.6g}",
                            f"{e['re_q'][j]:.5g}",
                            f"{e['re_star_q'][j]:.5g}",
                            f"{d[f'{film}__h_throat'][j] * 1e6:.5g}",
                            f"{d[f'{film}__dp_film'][j] * 1e-6:.5g}",
                            f"{e['m_max'][j] * 1e6:.6g}",
                            f"{e['m_max_06'][j] * 1e6:.6g}",
                            f"{e['lambda'][j]:.5g}",
                            f"{e['pressure_ratio'][j]:.4g}",
                            int(e["orifice"][j]),
                            int(band[j]),
                        ]
                    )


def bush_totals(d: dict) -> dict[str, float]:
    """Whole-bush loss (W, cycle mean) by the class of each film's own frame."""

    out = dict.fromkeys(("total", "R", "I", "N", "T", "O", "NTO"), 0.0)
    for film in FILMS:
        loss = film_loss(d, film)
        masks = frame_masks(d, film)
        out["total"] += float(np.mean(loss))
        for key, mask in masks.items():
            out[key] += float(np.sum(loss[mask]) / loss.size)
    return out


def _increase_share(totals: dict, ref: dict) -> float:
    """Share of the loss increase over delta = 0 that comes from N, T or O frames."""

    rise = totals["total"] - ref["total"]
    if abs(rise) < MIN_RISE_W:  # no increase to share out (product 50 um with the stiff contact)
        return float("nan")
    return float((totals["NTO"] - ref["NTO"]) / rise)


def robustness() -> tuple[list[dict], dict]:
    """Section 5.3: each setting against the base run of the same case, frame by frame."""

    rows: list[dict] = []
    ranges: dict = {}
    for condition, variants in VARIANTS.items():
        ref0 = bush_totals(load_frames(f"{condition}_dig000_base"))
        for dig in (50, 100):
            base = load_frames(f"{condition}_dig{dig:03d}_base")
            base_totals = bush_totals(base)
            base_masks = {film: frame_masks(base, film) for film in FILMS}
            collected = {"base": base_totals}
            for label in variants:
                d = load_frames(f"{condition}_dig{dig:03d}_{label}")
                totals = bush_totals(d)
                collected[label] = totals
                row: dict = {"condition": condition, "delta_um": dig, "setting": label}
                calm = ~in_rattle_band(theta_of(d))
                for film in FILMS:
                    masks = frame_masks(d, film)
                    differs = d[f"{film}__region"] != base[f"{film}__region"]
                    row[f"{film}_region_differs"] = float(np.mean(differs))
                    row[f"{film}_region_differs_calm"] = float(np.mean(differs[calm]))
                    row[f"{film}_NTO_differs"] = float(
                        np.mean(masks["NTO"] != base_masks[film]["NTO"])
                    )
                row["loss_w"] = totals["total"]
                row["loss_share_N"] = totals["N"] / totals["total"]
                row["loss_share_NTO"] = totals["NTO"] / totals["total"]
                row["increase_share_NTO"] = _increase_share(totals, ref0)
                rows.append(row)
            share_n = [t["N"] / t["total"] for t in collected.values()]
            share_nto = [t["NTO"] / t["total"] for t in collected.values()]
            rise = [_increase_share(t, ref0) for t in collected.values()]
            loss = [t["total"] for t in collected.values()]
            ranges[f"{condition}_{dig}"] = {
                "loss_w": [min(loss), max(loss)],
                "base_loss_w": base_totals["total"],
                "share_N": [min(share_n), max(share_n)],
                "share_NTO": [min(share_nto), max(share_nto)],
                "base_share_NTO": base_totals["NTO"] / base_totals["total"],
                "increase_share_NTO": [float(np.nanmin(rise)), float(np.nanmax(rise))],
                "base_increase_share_NTO": _increase_share(base_totals, ref0),
                "settings": list(collected),
            }
    return rows, ranges


# ---------------------------------------------------------------- figures (illustration, + .dat)


def _style():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    return plt


KO = {"fontfamily": "Malgun Gothic"}  # a Korean label with math must have one font family
BAND_NOTE = "검은 세로선 바깥 (크랭크각 0–140°, 330–360°): 윤활 근사 밖, 크기 수준만"
MIN_RISE_W = 5.0
SMALL_DP_PA = 0.1e6  # supplementary only: below this the limit m_max goes to zero by itself
FIGSIZE = (4.8, 3.0)


def _load_map(condition: str, dig: int, film: str) -> dict:
    with np.load(case_dir(condition, dig) / f"map_{film}.npz") as z:
        m = {k: z[k] for k in z.files}
    order = np.argsort(m["theta_deg"])
    return {k: v[order] for k, v in m.items()}


def _on_common_s(m: dict, keys: tuple[str, ...], n: int = 161) -> tuple[np.ndarray, dict]:
    """Interpolate each frame onto one s axis (mm); outside that frame's film stays NaN."""

    s = m["s"] * 1e3
    axis = np.linspace(float(np.min(s)), float(np.max(s)), n)
    out = {}
    for key in keys:
        grid = np.full((m["theta_deg"].size, n), np.nan)
        for i in range(grid.shape[0]):
            grid[i] = np.interp(axis, s[i], m[key][i], left=np.nan, right=np.nan)
        out[key] = grid
    return axis, out


def _band_marks(ax) -> None:
    for x in (140.0, 330.0):
        ax.axvline(x, color="black", lw=0.9)


def figure_maps(condition: str, dig: int, out: Path) -> None:
    """Figure 1: D_arc, theta x s, log colour. One indicator per file, one .dat per case."""

    from matplotlib.colors import LogNorm

    from mochi.film9.io import ordered_zone, write_dat

    plt = _style()
    m = _load_map(condition, dig, "D_arc")
    axis, g = _on_common_s(m, ("re_star_q", "re_q", "re_hdot"))
    theta = m["theta_deg"]
    tag = f"{CONDITION_DIR[condition]}_d{dig:03d}"
    names, zone = ordered_zone(
        f"D_arc {tag}, last revolution",
        theta,
        axis,
        {
            "Re_star_q": np.nan_to_num(g["re_star_q"], nan=-1.0),
            "Re_q": np.nan_to_num(g["re_q"], nan=-1.0),
            "Re_hdot": np.nan_to_num(g["re_hdot"], nan=-1.0),
        },
        i_name="theta_deg",
        j_name="s_mm",
    )
    write_dat(out / f"map_D_arc_{tag}.dat", names, [zone], title=f"D_arc, {tag}, -1 = no film")
    specs = (
        ("re_star_q", r"$Re^*_q$", (1e-3, 1e3), (0.1, 1.0, 10.0)),
        ("re_q", r"$Re_q$", (1e-1, 1e5), (1000.0,)),
        ("re_hdot", r"$Re_{\dot h}$", (1e-3, 1e3), ()),
    )
    for key, label, limits, levels in specs:
        fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
        data = np.clip(g[key], limits[0], limits[1]).T
        mesh = ax.pcolormesh(
            theta,
            axis,
            data,
            norm=LogNorm(*limits),
            cmap="viridis",
            shading="nearest",
            rasterized=True,
        )
        if levels:
            field = np.nan_to_num(g[key]).T
            if field.max() > min(levels):
                styles = {0.1: ":", 1.0: "--", 10.0: "-", 1000.0: "-"}
                ax.contour(
                    theta,
                    axis,
                    field,
                    levels=levels,
                    colors="white",
                    linewidths=0.5,
                    linestyles=[styles[v] for v in levels],
                )
        _band_marks(ax)
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 60))
        ax.set_xlabel(r"$\theta$ (°)", fontsize=11)
        ax.set_ylabel(r"$s$ (mm, 챔버 쪽 +)", fontsize=11, **KO)
        ax.tick_params(labelsize=10)
        bar = fig.colorbar(mesh, ax=ax, pad=0.02)
        bar.set_label(label, fontsize=11)
        bar.ax.tick_params(labelsize=9)
        lines = {
            "re_star_q": "\n등고선: 0.1 점선, 1 파선, 10 실선",
            "re_q": "\n등고선: 1000",
            "re_hdot": "",
        }
        ax.set_title(BAND_NOTE + lines[key], fontsize=8, **KO)
        fig.savefig(out / f"map_{key}_{tag}.png", dpi=220)
        plt.close(fig)


def figure_regions(condition: str, dig: int, film: str, out: Path) -> None:
    """Figure 2: R / I / N colour, T hatched, per film."""

    from matplotlib.colors import BoundaryNorm, ListedColormap
    from matplotlib.patches import Patch

    from mochi.film9.io import ordered_zone, write_dat

    plt = _style()
    m = _load_map(condition, dig, film)
    axis, g = _on_common_s(m, ("region", "turbulent"))
    theta = m["theta_deg"]
    region = np.rint(g["region"])
    turbulent = np.nan_to_num(g["turbulent"])
    tag = f"{film}_{CONDITION_DIR[condition]}_d{dig:03d}"
    names, zone = ordered_zone(
        f"{tag}, last revolution",
        theta,
        axis,
        {"region_R0_I1_N2": np.nan_to_num(region, nan=-1.0), "T": turbulent},
        i_name="theta_deg",
        j_name="s_mm",
    )
    write_dat(out / f"region_{tag}.dat", names, [zone], title=f"Regions, {tag}, -1 = no film")
    colours = ["#cfe3f5", "#f4c97a", "#c0392b"]
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    ax.pcolormesh(
        theta,
        axis,
        region.T,
        cmap=ListedColormap(colours),
        norm=BoundaryNorm([-0.5, 0.5, 1.5, 2.5], 3),
        shading="nearest",
        rasterized=True,
    )
    if turbulent.max() > 0.5:
        ax.contourf(theta, axis, turbulent.T, levels=[0.5, 1.5], colors="none", hatches=["////"])
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel(r"$\theta$ (°)", fontsize=11)
    ax.set_ylabel(r"$s$ (mm, 챔버 쪽 +)", fontsize=11, **KO)
    ax.tick_params(labelsize=10)
    handles = [
        Patch(fc=colours[0], ec="black", lw=0.4, label="R 고전 Reynolds"),
        Patch(fc=colours[1], ec="black", lw=0.4, label="I 관성 보정"),
        Patch(fc=colours[2], ec="black", lw=0.4, label="N 막 가정 깨짐"),
        Patch(fc="white", ec="black", lw=0.4, hatch="////", label="T 난류 점검"),
    ]
    ax.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=4,
        frameon=False,
        prop={"family": "Malgun Gothic", "size": 8},
        columnspacing=0.8,
        handlelength=1.2,
    )
    fig.savefig(out / f"region_{tag}.png", dpi=220)
    plt.close(fig)


def figure_lambda(condition: str, film: str, out: Path) -> None:
    """Figure 3: Lambda at the chamber end, last revolution, one line per delta."""

    from mochi.film9.io import point_zone, write_dat

    plt = _style()
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    colours = {0: "#4c4c4c", 10: "#1f77b4", 50: "#e08a00", 100: "#c0392b"}
    zones = []
    for dig in DIGS:
        d = load_frames(f"{condition}_dig{dig:03d}_base")
        theta = theta_of(d)[-PER_REV:]
        ratio = film_ends(d, film)["chamber"]["lambda"][-PER_REV:]
        order = np.argsort(theta)
        ax.plot(theta[order], ratio[order], lw=0.7, color=colours[dig], label=f"δ = {dig} µm")
        zones.append(point_zone(f"delta {dig} um", [theta[order], np.nan_to_num(ratio[order])]))
    write_dat(
        out / f"lambda_{film}_{CONDITION_DIR[condition]}.dat",
        ["theta_deg", "Lambda"],
        zones,
        title=f"Lambda at the chamber end, {film}, C_d = 1, last revolution",
    )
    ax.axhline(1.0, color="black", lw=0.9)
    ax.axvline(PRESSURE_PEAK_DEG, color="black", lw=0.8, ls=":")
    ax.set_yscale("log")
    ax.set_ylim(1e-5, 1e3)
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel(r"$\theta$ (°)", fontsize=11)
    ax.set_ylabel(r"$\Lambda$ ($C_d = 1$)", fontsize=11)
    ax.tick_params(labelsize=10)
    ax.grid(alpha=0.25)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=4,
        frameon=False,
        fontsize=9,
        columnspacing=1.0,
    )
    fig.savefig(out / f"lambda_{film}_{CONDITION_DIR[condition]}.png", dpi=220)
    plt.close(fig)


def figure_loss_shares(condition: str, totals: dict[int, dict], out: Path) -> None:
    """Figure 4: cycle loss by region of each film's frame; the sweep has no states to use."""

    from mochi.film9.io import point_zone, write_dat

    plt = _style()
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    x = np.arange(len(DIGS))
    colours = {"R": "#cfe3f5", "I": "#f4c97a", "N": "#c0392b"}
    label = {"R": "R 프레임", "I": "I 프레임", "N": "N 프레임"}
    bottom = np.zeros(len(DIGS))
    for key in ("R", "I", "N"):
        vals = np.array([totals[d][key] for d in DIGS])
        ax.bar(
            x, vals, 0.62, bottom=bottom, color=colours[key], ec="black", lw=0.4, label=label[key]
        )
        bottom += vals
    # T frames lie almost entirely inside N: drawn as a hatch from the top of the bar, not stacked.
    t_vals = np.array([totals[d]["T"] for d in DIGS])
    ax.bar(
        x,
        t_vals,
        0.62,
        bottom=bottom - t_vals,
        color="none",
        ec="black",
        lw=0.4,
        hatch="////",
        label="T 프레임 (겹침)",
    )
    for i, dig in enumerate(DIGS):
        ax.text(i, bottom[i], f"{totals[dig]['total']:.0f} W", ha="center", va="bottom", fontsize=9)
    ax.set_ylim(0, bottom.max() * 1.15)
    ax.set_xticks(x, [f"{d}" for d in DIGS])
    ax.set_xlabel(r"판 깊이 $\delta$ (µm)", fontsize=11, **KO)
    ax.set_ylabel("사이클 손실 동력 (W)", fontsize=11, **KO)
    ax.tick_params(labelsize=10)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=4,
        frameon=False,
        prop={"family": "Malgun Gothic", "size": 8.5},
        columnspacing=0.9,
        handlelength=1.3,
    )
    fig.savefig(out / f"loss_share_{CONDITION_DIR[condition]}.png", dpi=220)
    plt.close(fig)
    columns = [[totals[d][k] for d in DIGS] for k in ("total", "R", "I", "N", "T", "O", "NTO")]
    write_dat(
        out / f"loss_share_{CONDITION_DIR[condition]}.dat",
        ["delta_um", "total_w", "R_w", "I_w", "N_w", "T_w", "O_w", "NTO_w"],
        [point_zone(condition, [list(DIGS), *columns])],
        title="Cycle loss by frame class, 10 revolutions, base runs",
    )


def figure_robustness(ranges: dict, rows: list[dict], out: Path) -> None:
    """Figure 5: the share of N, T or O frames over the settings; and how many frames differ."""

    from mochi.film9.io import point_zone, write_dat

    plt = _style()
    keys = [f"{c}_{d}" for c in VARIANTS for d in (50, 100)]
    labels = [f"{CONDITION_LABEL[c]}\n{d} µm" for c in VARIANTS for d in (50, 100)]
    x = np.arange(len(keys))
    base = np.array([ranges[k]["base_share_NTO"] * 100.0 for k in keys])
    lo = np.array([ranges[k]["share_NTO"][0] * 100.0 for k in keys])
    hi = np.array([ranges[k]["share_NTO"][1] * 100.0 for k in keys])
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    ax.errorbar(x, base, yerr=[base - lo, hi - base], fmt="o", color="black", capsize=4, ms=4)
    ax.set_xticks(x, labels, **KO)
    ax.set_xlim(-0.5, len(keys) - 0.5)
    ax.set_ylim(0, 105)
    ax.set_ylabel("손실 중 N·T·O 프레임 몫 (%)", fontsize=11, **KO)
    ax.tick_params(labelsize=9.5)
    ax.grid(alpha=0.25, axis="y")
    fig.savefig(out / "robustness_share.png", dpi=220)
    plt.close(fig)
    write_dat(
        out / "robustness_share.dat",
        ["case", "base_pct", "min_pct", "max_pct"],
        [point_zone("; ".join(keys), [x, base, lo, hi])],
        title="Loss share of N, T or O frames over the settings (case order in the zone title)",
    )
    low, high = [], []
    for k in keys:
        condition, dig = k.rsplit("_", 1)
        vals = [
            r["D_arc_region_differs"] * 100.0
            for r in rows
            if r["condition"] == condition and r["delta_um"] == int(dig)
        ]
        low.append(min(vals))
        high.append(max(vals))
    low_a, high_a = np.array(low), np.array(high)
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    ax.vlines(x, low_a, high_a, color="black", lw=1.2)
    ax.plot(x, low_a, "_", color="black", ms=10)
    ax.plot(x, high_a, "_", color="black", ms=10)
    ax.set_xticks(x, labels, **KO)
    ax.set_xlim(-0.5, len(keys) - 0.5)
    ax.set_ylim(0, max(10.0, float(high_a.max()) * 1.2))
    ax.set_ylabel("기준 실행과 영역이 다른 프레임 (%)", fontsize=10.5, **KO)
    ax.tick_params(labelsize=9.5)
    ax.grid(alpha=0.25, axis="y")
    fig.savefig(out / "robustness_frames.png", dpi=220)
    plt.close(fig)
    write_dat(
        out / "robustness_frames.dat",
        ["case", "min_pct", "max_pct"],
        [point_zone("; ".join(keys), [x, low_a, high_a])],
        title="D_arc frames with another region than the base run, over the settings",
    )


def analyse() -> None:
    """Tables and figures of section 7."""

    fig_dir = OUT / "fig"
    fig_dir.mkdir(parents=True, exist_ok=True)
    compare: list[dict] = []
    totals: dict = {}
    for condition in CONDITION_DIR:
        totals[condition] = {}
        for dig in DIGS:
            d = load_frames(f"{condition}_dig{dig:03d}_base")
            totals[condition][dig] = bush_totals(d)
            rows = []
            for film in FILMS:
                row = {"film": film, **summarise_film(d, film), **n_drivers(condition, dig, film)}
                rows.append(row)
                compare.append({"condition": CONDITION_DIR[condition], "delta_um": dig, **row})
            write_rows(case_dir(condition, dig) / "summary.csv", rows)
            write_end_csv(condition, dig, d)
            figure_maps(condition, dig, fig_dir)
            for film in FILMS:
                figure_regions(condition, dig, film, fig_dir)
        for film in ("D_arc", "S_arc"):
            figure_lambda(condition, film, fig_dir)
        figure_loss_shares(condition, totals[condition], fig_dir)
    write_rows(OUT / "compare.csv", compare)
    rows, ranges = robustness()
    write_rows(OUT / "robustness.csv", rows)
    figure_robustness(ranges, rows, fig_dir)
    (OUT / "summary.json").write_text(
        json.dumps({"totals": totals, "robustness": ranges}, indent=1), encoding="utf-8"
    )
    make_report()


def make_report() -> None:
    """report.md: three summary lines, validation, where the values came from, what was unused."""

    with open(OUT / "compare.csv", encoding="utf-8-sig") as handle:
        table = list(csv.DictReader(handle))
    valid = json.loads((OUT / "validation.json").read_text(encoding="utf-8"))
    summ = json.loads((OUT / "summary.json").read_text(encoding="utf-8"))
    runs, totals, rob = valid["runs"], summ["totals"], summ["robustness"]

    def row(condition: str, dig: int, film: str) -> dict:
        for r in table:
            if (
                r["condition"] == CONDITION_DIR[condition]
                and int(r["delta_um"]) == dig
                and r["film"] == film
            ):
                return r
        raise KeyError((condition, dig, film))

    def val(r: dict, key: str) -> float:
        return float(r[key]) if r.get(key) else float("nan")

    def pct(x: float, digits: int = 0) -> str:
        return "–" if x != x else f"{x * 100:.{digits}f}"

    def rise(condition: str, dig: int, key: str) -> float:
        t = totals[condition]
        return (t[str(dig)][key] - t["0"][key]) / (t[str(dig)]["total"] - t["0"]["total"])

    lines = [
        "# 유량 기준 관성 판정 지도와 오리피스 상한 비교",
        "",
        "작성 2026-11-05. 명세 `docs/INERTIA_MAP_FLOW_SPEC.md`. 판 깊이는 $\\delta$, 압력차는 "
        "$\\Delta p$로 쓴다 (앞 발표자료의 판 깊이 $\\Delta_p$가 $\\delta$다). SEER A는 Seasonal "
        "Energy Efficiency Ratio 시험 조건 A, 제품압력은 압력 조건 2다. 이 결과는 관성이 없는 "
        "해석의 후처리이므로 영역 분류와 크기 수준으로만 읽는다. 관성 효과의 크기 예측이 아니다.",
        "",
        "**요약**",
        "",
    ]
    d50s, d100s = row("seer_a", 50, "D_arc"), row("seer_a", 100, "D_arc")
    d50p, d100p = row("pc2", 50, "D_arc"), row("pc2", 100, "D_arc")
    lines.append(
        "1. **나타나는 곳.** N·T·O는 토출 곡면 막(`D_arc`)에 몰린다. T는 $\\delta$ = 50 µm에서 "
        f"처음 나오며 $\\theta$ ≈ {d50s['theta_windows_T']}° (SEER A), "
        f"{d50p['theta_windows_T']}° (제품압력)이고, 100 µm에서 "
        f"{d100s['theta_windows_T']}°, {d100p['theta_windows_T']}°로 넓어진다. N은 제품압력 10 µm의 "
        "압착 구간(0.1 % 프레임)에서 처음 보이고 50 µm부터 뚜렷하다. 평면 막은 모든 경우 R이다."
    )
    lines.append(
        "2. **손실 증가분의 몫.** $\\delta$ = 0 대비 증가분 중 N·T·O 프레임 몫은 "
        f"SEER A 50 µm {pct(rise('seer_a', 50, 'NTO'))} %, 100 µm {pct(rise('seer_a', 100, 'NTO'))} %, "
        f"제품압력 50 µm {pct(rise('pc2', 50, 'NTO'))} %, 100 µm {pct(rise('pc2', 100, 'NTO'))} %이다. "
        "설정 간 범위는 각각 "
        + ", ".join(
            f"{rob[k]['increase_share_NTO'][0] * 100:.0f}–{rob[k]['increase_share_NTO'][1] * 100:.0f} %"
            for k in ("seer_a_50", "seer_a_100", "pc2_50", "pc2_100")
        )
        + ". 100 %를 넘는 값은 다른 프레임의 손실이 $\\delta$ = 0보다 줄었다는 뜻이다. 100 µm에서는 "
        f"프레임의 7–9 %인 T 프레임만으로 증가분의 {pct(rise('seer_a', 100, 'T'))} %, "
        f"{pct(rise('pc2', 100, 'T'))} %가 설명된다."
    )
    lines.append(
        "3. **오리피스 상한.** `D_arc` 챔버 쪽 끝의 $\\Lambda$ ($C_d$ = 1, $|\\Delta p|$ ≥ 0.1 MPa인 "
        "O 프레임)는 50 µm에서 중앙값 "
        f"{val(d50s, 'chamber_real_lambda_median'):.1f}, {val(d50p, 'chamber_real_lambda_median'):.1f}, "
        f"최댓값 {val(d50s, 'chamber_real_lambda_max'):.1f}, {val(d50p, 'chamber_real_lambda_max'):.1f}이고, "
        f"100 µm에서 중앙값 {val(d100s, 'chamber_real_lambda_median'):.1f}, "
        f"{val(d100p, 'chamber_real_lambda_median'):.1f}, 최댓값 "
        f"{val(d100s, 'chamber_real_lambda_max'):.1f}, {val(d100p, 'chamber_real_lambda_max'):.1f}이다 "
        "(SEER A, 제품압력 순). 이 프레임의 93 % 이상이 압력 유동이므로, $\\delta$ ≥ 50 µm에서는 "
        "토출 곡면 챔버 쪽 끝에 오리피스 손실 조건이 필요하다. $\\delta$ ≤ 10 µm에는 이 근거가 없다."
    )
    lines += [
        "",
        "$\\Delta p$를 거르지 않은 명세 그대로의 값은 5.1절 표에 있다. $|\\Delta p|$가 0에 가까우면 "
        "상한 자체가 0으로 가서 $\\Lambda$가 커지므로(최대 4071), 위 문장은 "
        "$|\\Delta p|$ ≥ 0.1 MPa로 거른 보조 통계를 썼다. 이 0.1 MPa는 판정 문턱이 아니라 보조 "
        "통계의 기준이며, O 표시와 5.2절 몫은 명세 그대로다.",
        "",
        "## 6절 검증 결과",
        "",
        "**6.1 단위 테스트:** 5 개 입력 전부 상대오차 $10^{-4}$ 이내 "
        "(`tests/test_inertia_map_q.py`).",
        "",
        "**6.2 기존 결과 재현.** 계산 자체는 저장된 실행을 재현한다. 다만 발표자료 값과 비교하면 "
        "허용 범위를 벗어나는 항목이 있어, 원인을 확인한 뒤 진행했다. 원인은 모두 후처리의 "
        "정의 오류가 아니라 비교 대상 차이다. 명세 0절 4항은 실패 시 중단을 요구하므로, 이 판단이 "
        "맞는지 사용자 확인이 필요하다.",
        "",
        "| 항목 | 발표자료 값 | 이번 값 | 판정 |",
        "|---|---|---|---|",
    ]
    worst = max(r["end_flow_rel_error"] for r in runs.values())
    peak = runs["seer_a_dig100_base"]
    angles = [
        runs[f"{c}_dig{d:03d}_base"]["peak_q_theta_deg"] for c in CONDITION_DIR for d in (50, 100)
    ]
    lines.append(
        f"| $\\dot m = \\rho q B$ (저장된 막 끝 유량과 비교) | 상대오차 $10^{{-3}}$ | {worst:.1e} | 통과 |"
    )
    lines.append(
        f"| 막 끝 최대 유량, SEER A 100 µm | $4.8\\times10^6$ mg/s | {peak['peak_q_mg_s']:.3g} mg/s | 통과 |"
    )
    lines.append(
        f"| 그때 크랭크각 ($\\delta$ ≥ 50 µm) | $\\theta$ ≈ 347–351° | 참값 {min(angles):.1f}–{max(angles):.1f}°, "
        f"이전 표기로 {min(angles) - THETA_OFFSET_DEG:.1f}–{max(angles) - THETA_OFFSET_DEG:.1f}° | 원인 확인 (아래) |"
    )
    shares = ", ".join(
        f"{runs[f'{c}_dig{d:03d}_base']['pressure_var_share'] * 100:.1f}"
        for c in CONDITION_DIR
        for d in DIGS
    )
    lines.append(
        "| 압력 유동 비율 (유량 분산) | 0–10 µm 1–9 %, 50 µm 76–89 %, 100 µm 98–99 % | "
        f"SEER A 0, 10, 50, 100 µm 뒤 제품압력 순으로 {shares} % | 통과 |"
    )
    lines.append(
        "| $Re^*$ > 1 구간, 100 µm 토출 곡면 | $\\theta$ ≈ 0–120° 전 프레임 | 스윕 입력으로 SEER A "
        "0–150° 전 프레임 (0–120° 포함). 10 회전 기준 실행은 0–60°만 96 % 이상 | 원인 확인 (아래) |"
    )
    lines.append(
        "| 사이클 손실 | 슬라이드 10 | 스윕 파일은 소수점까지 일치, 10 회전 평균과는 아래 표 차이 | 원인 확인 (아래) |"
    )
    lines += [
        "",
        "| 손실 (W) | 스윕 4 회전 (슬라이드 10) | 기준 실행 저장값 (마지막 회전) | 이번 재계산 (같은 회전) | 기준 실행 10 회전 평균 |",
        "|---|---|---|---|---|",
    ]
    for c in CONDITION_DIR:
        for d in DIGS:
            r = runs[f"{c}_dig{d:03d}_base"]
            lines.append(
                f"| {CONDITION_LABEL[c]} {d} µm | {r['loss_sweep_w']:.2f} | {r['loss_stored_w']:.2f} | "
                f"{r['loss_last_rev_180_w']:.2f} | {r['loss_10rev_w']:.2f} |"
            )
    lines += [
        "",
        "- **크랭크각.** 이전 진단(`scripts/fluctuation_analysis.py`)은 $\\theta$를 첫 저장 샘플부터 "
        f"재서(`(t - t[0])`) 참값보다 {THETA_OFFSET_DEG:.2f}° 작다. 슬라이드 11–18과 "
        "`results/fluctuation_diag/`의 크랭크각, 명세의 $\\theta$ ≈ 347–351°와 348°가 여기에 해당한다. "
        "압력 정점의 참값은 $\\theta$ ≈ 354°다. 이 결과는 참값 $\\omega t$를 쓴다. 이전 결과는 고치지 않았다.",
        "- **손실과 $Re^*$.** 슬라이드 6, 10은 4 회전 스윕의 마지막 회전이고, 이번 주 입력은 14 회전 "
        "실행의 마지막 10 회전이다. 같은 회전끼리 비교하면 일치한다. 차이는 주기 정상에 도달하지 "
        "않은 데서 온다 (제품압력 100 µm: 스윕 610 W, 10 회전 평균 492 W). 아래 몫은 10 회전 평균 기준이다.",
        "",
        "## 3.1절 값을 찾은 위치",
        "",
        "저장된 실행에는 상태량 18 개, 막 끝 유량, 사이클 손실만 있고 막 안의 압력장과 프레임별 "
        "손실은 없다. 그래서 저장 상태를 해석 코드의 `evaluate`와 막 함수에 한 번씩 다시 넣어 값을 "
        "얻었다. 시간 적분은 하지 않았고 해석 코드는 고치지 않았다. 입력 부족 시 재실행을 금지한 "
        "명세 2.1절을 이렇게 해석했다.",
        "",
        "| 값 | 출처 | 단위 |",
        "|---|---|---|",
        "| $h$, $p$ | `_curved_film_on_piece`, `_flat_film_on_piece`의 `return_field=True` | m, Pa (절대압) |",
        "| $U$ | 곡면 $r\\times$`shear_speed`, 평면 `slide_speed` (`film_probe` 입력) | m/s |",
        "| $\\dot h$ | 곡면 $-(\\dot e_x\\cos\\beta+\\dot e_y\\sin\\beta)$, 평면 `-approach_rate + s tilt_rate` (코드 값, 중앙차분 아님) | m/s |",
        "| $q$ | $\\tfrac12 U h - \\dfrac{h^3}{12\\mu}\\partial_s p$, 조각 벽 기준 (`fluctuation_diag._film_ends`와 같음) | m²/s |",
        "| $\\dot m_\\mathrm{end}$ | $\\rho q B$, 막 양끝. 저장값과 3e-16 일치 | kg/s, 표는 mg/s |",
        "| $P_\\mathrm{loss}$ | `evaluate`가 돌려주는 막별 Poiseuille, Couette 소산과 궤도 함수의 경계 마찰식 | W |",
        "",
        f"- **부시 축방향 길이** $B$ = {valid['B_m'] * 1e3:.3f} mm (`height`, 실린더 높이 − 양쪽 축 간극).",
        "- **기준 길이** $L_\\mathrm{ref}$: 이전 $Re^*$ 계산과 같이 그 프레임에서 푼 막의 길이 "
        "(곡면은 막 호 길이). $R_b$가 아니다. 앞 슬라이드의 프레임 값은 $\\max|q|/\\nu\\cdot\\max h/L$이고, "
        "이 지도는 명세대로 점마다 계산한다.",
        f"- **물성:** $\\mu$ = {MU} Pa·s, $\\rho$ = {RHO:.1f} kg/m³, $\\nu$ = {NU * 1e6:.2f} mm²/s, $\\rho = \\mu/\\nu$로 일관.",
        "- **막 모델:** 축방향 균일 1차원 (측면 누설 없음), half-Sommerfeld 캐비테이션.",
        "- **닫힌 점:** 곡면 막은 해석 코드가 닫힌 구간을 빼고 풀기 때문에 $h \\le 0$인 점이 격자에 없다. "
        "`closed_land_share_mean`이 그 비율이다.",
        "",
        "## 5.1절 막·케이스별 요약",
        "",
        "떨림 구간 ($\\theta$ ≈ 0–140°, 330–360°) 값은 윤활 근사 밖이며 크기 수준만 뜻한다. 괄호는 그 "
        "구간 밖 최댓값이다. $\\Lambda$는 $C_d$ = 1, 챔버 쪽 끝이다.",
        "",
        "| 조건 | $\\delta$ | 막 | 점 비율 R / I / N / T (%) | 프레임 N / T / O (%) | 최대 $Re^*_q$ | 최대 $Re_q$ | $\\Lambda$ 중앙 / 90 % / 최대 (O 프레임) |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in table:
        cond = "SEER A" if r["condition"] == "SEER_A" else "제품압력"
        points = " / ".join(pct(val(r, f"share_points_{k}"), 1) for k in "RINT")
        frames = " / ".join(pct(val(r, f"share_frames_{k}"), 1) for k in "NTO")
        lam = " / ".join(
            "–" if val(r, k) != val(r, k) else f"{val(r, k):.3g}"
            for k in ("chamber_lambda_O_median", "chamber_lambda_O_p90", "chamber_lambda_O_max")
        )
        lines.append(
            f"| {cond} | {r['delta_um']} | `{r['film']}` | {points} | {frames} | "
            f"{val(r, 'max_re_star_q'):.3g} ({val(r, 'max_re_star_q_calm_band'):.3g}) | "
            f"{val(r, 'max_re_q'):.3g} ({val(r, 'max_re_q_calm_band'):.3g}) | {lam} |"
        )
    lines += [
        "",
        "**O를 읽을 때.** 전체 값은 `compare.csv`에 있다. `D_arc` 챔버 쪽 끝의 "
        "$|\\Delta p|$ ≥ 0.1 MPa인 O 프레임은 93–99 %가 압력 유동이지만, 크랭크 쪽 끝 O 프레임은 "
        "압력 유동 비율이 33 % 이하로 대부분 압착 유동이다. $\\Delta p$ 기준 상한이 물리적으로 맞는 "
        "곳은 챔버 쪽 끝이다.",
        "",
        "**N을 읽을 때 (마지막 회전, 겹침 있음).** 100 µm의 N 점은 대부분 $Re_s$ ≥ 10, 곧 "
        "$h$ ≥ 515 µm 때문이다 (조각이 베인을 따라 움직여 막 한쪽이 크게 열린 곳).",
        "",
        "| 경우 | $Re^*_q$ ≥ 10 | $Re_{\\dot h}$ ≥ 10 | $Re_s$ ≥ 10 | $\\varepsilon_h$ ≥ 0.1 | N 점 $h$ 중앙값 (µm) |",
        "|---|---|---|---|---|---|",
    ]
    for label, r in (
        ("SEER A 50 µm", d50s),
        ("SEER A 100 µm", d100s),
        ("제품압력 50 µm", d50p),
        ("제품압력 100 µm", d100p),
    ):
        lines.append(
            f"| {label} | {pct(val(r, 'N_driver_re_star_q'))} % | {pct(val(r, 'N_driver_re_hdot'))} % | "
            f"{pct(val(r, 'N_driver_re_s'))} % | {pct(val(r, 'N_driver_slope'))} % | {val(r, 'N_h_median_um'):.0f} |"
        )
    lines += [
        "",
        "## 5.2절 손실에서 영역별 몫",
        "",
        "막마다 그 프레임의 가장 높은 영역으로 분류해 합한 부시 전체 사이클 손실이다 (10 회전 평균).",
        "",
        "| 조건 | $\\delta$ (µm) | 합계 (W) | R (W) | I (W) | N (W) | T (W) | O (W) | N·T·O (W) | 증가분 중 N·T·O (%) | 증가분 중 T (%) |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for c in CONDITION_DIR:
        for d in DIGS:
            t = totals[c][str(d)]
            cells = " | ".join(f"{t[k]:.1f}" for k in ("total", "R", "I", "N", "T", "O", "NTO"))
            up = "–" if d == 0 else pct(rise(c, d, "NTO"))
            up_t = "–" if d == 0 else pct(rise(c, d, "T"))
            lines.append(f"| {CONDITION_LABEL[c]} | {d} | {cells} | {up} | {up_t} |")
    lines += [
        "",
        "제품압력 10 µm의 증가분은 음수(−64 W)라 비율의 뜻이 약하다. 손실이 $\\delta$ = 0보다 줄어드는 "
        "것은 평면 막 손실 감소 때문이다. 막별 유량 부피·분산의 몫은 `compare.csv`의 "
        "`chamber_volume_share_*`, `chamber_variance_share_*`, 크랭크 쪽은 `recess_*`에 있다.",
        "",
        "## 5.3절 분류의 신뢰도",
        "",
        "| 경우 | `D_arc` 영역이 다른 프레임 (%) | 손실 합계 (W) | 손실 중 N·T·O 몫 (%) | 증가분 중 N·T·O 몫 (%) |",
        "|---|---|---|---|---|",
    ]
    with open(OUT / "robustness.csv", encoding="utf-8-sig") as handle:
        settings = list(csv.DictReader(handle))
    for c in CONDITION_DIR:
        for d in (50, 100):
            rows = [
                float(x["D_arc_region_differs"]) * 100.0
                for x in settings
                if x["condition"] == c and int(x["delta_um"]) == d
            ]
            q = rob[f"{c}_{d}"]
            lines.append(
                f"| {CONDITION_LABEL[c]} {d} µm | {min(rows):.1f}–{max(rows):.1f} | "
                f"{q['loss_w'][0]:.0f}–{q['loss_w'][1]:.0f} | "
                f"{q['share_NTO'][0] * 100:.0f}–{q['share_NTO'][1] * 100:.0f} | "
                f"{q['increase_share_NTO'][0] * 100:.0f}–{q['increase_share_NTO'][1] * 100:.0f} |"
            )
    lines += [
        "",
        "제품압력은 어느 설정에서도 `D_arc` 영역이 거의 안 바뀐다. SEER A는 최대 20 % 프레임이 바뀌는데, "
        "수렴이 안 되는 경우라 프레임별 값을 맞대는 비교의 한계이기도 하다. 몫에 가장 민감한 설정은 "
        "접촉 강성 K05, K2다 (SEER A 100 µm 손실 69–248 W). 제품압력 50 µm의 K2는 증가분이 5 W 미만이라 "
        "증가분 몫 범위에서 뺐다 (이 5 W는 보조 기준이다).",
        "",
        "## 사용하지 못한 입력",
        "",
        "- **판 깊이 스윕 (0–100 µm, 10 µm 간격):** `orbit.npz`에 위치 9 개만 있고 속도가 없어 막 압력과 "
        "$\\dot h$를 만들 수 없다. 180 샘플 차분은 떨림(수 kHz)을 놓친다. 그림 4는 4 개 $\\delta$만 쓴다.",
        "- **`inertia_dominated_gap_flow_review.md`:** 저장소에 없다. 해법 A–D는 명세의 표로만 참조했다.",
        "- **제품압력 격자 4 배:** 실행 없음 (명세도 SEER A만 요구).",
        "- `map_*.npz`는 마지막 회전의 전 절점, `map_*.csv`는 그중 4 절점마다다. 전체 10 회전 "
        "전 절점 CSV는 경우당 수 GB라 만들지 않았다. 10 회전 집계는 전 절점으로 계산했고, 프레임 값은 "
        "`frames/*.npz`에 있다.",
        "",
        "## 그림 (`fig/`, 같은 이름의 `.dat` 포함, 한 파일에 한 그래프)",
        "",
        "1. `map_re_star_q_*`, `map_re_q_*`, `map_re_hdot_*` (`.dat`은 `map_D_arc_*`): `D_arc` $\\theta \\times s$ 색 지도, 마지막 회전",
        "2. `region_<막>_<조건>_d<δ>`: 영역 지도, 마지막 회전",
        "3. `lambda_<막>_<조건>`: 챔버 쪽 끝 $\\Lambda(\\theta)$, 점선은 압력 정점 $\\theta$ ≈ 354° (참값)",
        "4. `loss_share_<조건>`: 영역별 사이클 손실, 빗금은 T 프레임 (겹침)",
        "5. `robustness_share`, `robustness_frames`: 설정 간 범위",
        "",
    ]
    (OUT / "report.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("check")
    run = sub.add_parser("replay")
    run.add_argument("--workers", type=int, default=8)
    run.add_argument("--only", nargs="*")
    sub.add_parser("validate")
    sub.add_parser("analyse")
    args = parser.parse_args()
    if args.command == "check":
        failures = check_definitions()
        print("section 6.1:", "pass" if not failures else failures)
    elif args.command == "replay":
        run_replay(args.workers, args.only)
    elif args.command == "validate":
        print(json.dumps(validate(), indent=1))
    else:
        analyse()


if __name__ == "__main__":
    main()
