"""9-DOF reference orbits for the film-less contact model (docs/BUSH_6DOF_CONTACT_MODEL_SPEC.md 4, 6, 7.5).

Re-runs the clearance-study delta = 0 cases (``run_clearance_study.py``: drawing bush, 3600 rpm,
film grids n_s 162 / n_beta 242, production settings) with a ``film_probe`` so that every
film's exact solver inputs at every output sample are captured, then re-solves each film once
with ``return_field=True``. That gives, per crank angle and per face:

* the true separation h(s) / h(beta) over the whole land / wetted flat (7.5);
* the load the film and the asperity contact carry ABOVE the linear gas distribution the
  film-less model applies in their place -- ``p_film + p_asp - p_lin`` -- integrated to a
  distributed normal load and a pressure centre (6.1). That excess is the quantity the
  film-less model's contact force replaces, so the two are compared like for like;
* the piece and rotor kinematics (positions and velocities).

Only the output sampling differs from the cached case (720 instead of 180 samples); the solver
steps do not depend on ``t_eval``, and the script checks every 4th sample against the cached
``results/clearance_study/cases/<case>/orbit.npz`` to 1e-9 m.

    PYTHONPATH=src python scripts/bush6_reference_9dof.py seer_a pc2
"""

from __future__ import annotations

import json
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import run_clearance_study as rcs  # noqa: E402

from mochi.common import frames  # noqa: E402
from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.contact import (  # noqa: E402
    BUSH_CURVED_ASPERITY,
    BUSH_FLAT_ASPERITY,
    greenwood_tripp_pressure,
)
from mochi.common.geometry import RotaryGeometry, SwingBush  # noqa: E402
from mochi.film9.dynamics import (  # noqa: E402
    _curved_film_on_piece,
    _flat_film_on_piece,
    integrate_rotor_bush_orbit,
)
from mochi.film9.io import physics_fingerprint  # noqa: E402

OUT = ROOT / "results" / "bush6_contact"
SAMPLES = 720
N_BETA_OUT = 121  # common output grid (7.5)
N_S_OUT = 81


def _land_profile(probe: dict) -> dict:
    c = probe["curved"]
    side = probe["side"]
    beta = np.linspace(c["land_start"], c["land_end"], c["n_beta"])
    h = frames.curved_gap(beta, c["ecc_x"], c["ecc_y"], c["gap"])
    asp = greenwood_tripp_pressure(h, BUSH_CURVED_ASPERITY)
    arc = _curved_film_on_piece(
        c["ecc_x"],
        c["ecc_y"],
        c["ecc_dot_x"],
        c["ecc_dot_y"],
        c["entrainment"],
        c["beta_start"],
        c["beta_end"],
        c["radius"],
        c["height"],
        c["gap"],
        c["n_beta"],
        shear_speed=c["shear_speed"],
        pressure_start_pa=c["pressure_start_pa"],
        pressure_end_pa=c["pressure_end_pa"],
        cavitation_pressure_pa=c["cavitation_pressure_pa"],
        return_field=True,
    )
    film_p = np.interp(beta, arc.beta_rad, arc.pressure_pa, left=np.nan, right=np.nan)
    film_p = np.where((beta >= arc.beta_rad[0]) & (beta <= arc.beta_rad[-1]), film_p, 0.0)
    lin = c["pressure_start_pa"] + (c["pressure_end_pa"] - c["pressure_start_pa"]) * (
        (beta - beta[0]) / (beta[-1] - beta[0])
    )
    beta_mp = side * (beta - c["piece_center"])  # + toward the chamber on both pieces
    return {
        "beta": beta,
        "beta_mp": beta_mp,
        "h": h,
        "p_film": film_p,
        "p_asp": asp,
        "p_lin": lin,
        "radius": c["radius"],
        "height": c["height"],
    }


def _flat_profile(probe: dict) -> dict:
    f = probe["flat"]
    slider = _flat_film_on_piece(
        f["approach"],
        f["tilt"],
        f["approach_rate"],
        f["tilt_rate"],
        f["slide_speed"],
        f["length"],
        f["height"],
        f["clearance"],
        f["n_s"],
        pressure_start_pa=f["pressure_start_pa"],
        pressure_end_pa=f["pressure_end_pa"],
        cavitation_pressure_pa=f["cavitation_pressure_pa"],
        return_field=True,
        pad_centre=f.get("pad_centre", 0.0),  # records before 2026-12-03: none (pad-local s)
    )
    s = np.asarray(slider.position_m, dtype=float)
    # Same h(s) the EOM's asperity call builds (dynamics._flat_asperity_contact).
    h = (f["clearance"] - f["approach"]) + s * f["tilt"]
    asp = greenwood_tripp_pressure(h, BUSH_FLAT_ASPERITY)
    lin = f["pressure_start_pa"] + (f["pressure_end_pa"] - f["pressure_start_pa"]) * (
        (s - s[0]) / (s[-1] - s[0])
    )
    return {
        "s": s,
        "h": h,
        "p_film": np.asarray(slider.pressure_pa, dtype=float),
        "p_asp": asp,
        "p_lin": lin,
        "length": f["length"],
        "height": f["height"],
    }


def _excess_load(x: np.ndarray, excess: np.ndarray, width: float) -> tuple[float, float]:
    """Distributed normal load (per unit H, times width factor) and centre in [-1, 1]."""

    load = float(np.trapezoid(excess, x)) * width
    if abs(load) < 1e-12:
        return load, float("nan")
    first = float(np.trapezoid(excess * x, x)) * width
    mid = 0.5 * (x[0] + x[-1])
    half = 0.5 * (x[-1] - x[0])
    return load, (first / load - mid) / half


def run(key: str) -> Path:
    cond = rcs.CONDITIONS[key]
    case = f"{key}_3600rpm_dig000"
    geometry = replace(RotaryGeometry.default(), frequency_hz=60.0)
    bush = SwingBush()
    settings = dict(rcs.SETTINGS)
    settings["samples"] = SAMPLES
    probes: list[dict] = []
    started = time.perf_counter()
    orbit = integrate_rotor_bush_orbit(
        geometry,
        trace=build_cycle_trace(geometry, bush=bush),
        bush=bush,
        recess_pressure_pa=cond.recess_pa,
        suction_port_pressure_pa=cond.suction_pa,
        discharge_port_pressure_pa=cond.discharge_pa,
        polytropic_exponent=cond.polytropic_exponent,
        film_probe=probes.append,
        **settings,
    )
    wall = time.perf_counter() - started
    if len(probes) != 2 * SAMPLES:
        raise RuntimeError(f"expected {2 * SAMPLES} probes, got {len(probes)}")

    theta = np.asarray(orbit.crank_angle_rad)
    names = ("in", "out")
    rec: dict[str, np.ndarray] = {"theta_rad": theta}
    for k, name in enumerate(names):
        curved_h = np.empty((SAMPLES, N_BETA_OUT))
        curved_bmp = np.empty((SAMPLES, N_BETA_OUT))
        flat_h = np.empty((SAMPLES, N_S_OUT))
        flat_s = np.empty((SAMPLES, N_S_OUT))
        n_c = np.empty(SAMPLES)
        xi_c = np.empty(SAMPLES)
        n_f = np.empty(SAMPLES)
        xi_f = np.empty(SAMPLES)
        asp_c = np.empty(SAMPLES)
        asp_f = np.empty(SAMPLES)
        hmin_c = np.empty(SAMPLES)
        hmin_f = np.empty(SAMPLES)
        land = np.empty((SAMPLES, 2))
        for j in range(SAMPLES):
            probe = probes[2 * j + k]
            assert abs(probe["theta_rad"] % (2 * np.pi) - theta[j]) < 1e-9
            cp = _land_profile(probe)
            fp = _flat_profile(probe)
            exc_c = cp["p_film"] + cp["p_asp"] - cp["p_lin"]
            # beta_mp axis is + toward the chamber; sort ascending in it
            order = np.argsort(cp["beta_mp"])
            bmp = cp["beta_mp"][order]
            load_c, xi = _excess_load(bmp, exc_c[order], cp["radius"] * cp["height"])
            n_c[j], xi_c[j] = load_c, xi
            asp_c[j] = float(np.trapezoid(cp["p_asp"][order], bmp)) * cp["radius"] * cp["height"]
            load_f, xi2 = _excess_load(fp["s"], fp["p_film"] + fp["p_asp"] - fp["p_lin"], fp["height"])
            n_f[j], xi_f[j] = load_f, xi2
            asp_f[j] = float(np.trapezoid(fp["p_asp"], fp["s"])) * fp["height"]
            hmin_c[j] = float(cp["h"].min())
            hmin_f[j] = float(fp["h"].min())
            g_b = np.linspace(bmp[0], bmp[-1], N_BETA_OUT)
            curved_bmp[j] = g_b
            curved_h[j] = np.interp(g_b, bmp, cp["h"][order])
            g_s = np.linspace(fp["s"][0], fp["s"][-1], N_S_OUT)
            flat_s[j] = g_s
            flat_h[j] = np.interp(g_s, fp["s"], fp["h"])
            land[j] = (bmp[0], bmp[-1])
        rec.update(
            {
                f"{name}_curved_h_m": curved_h,
                f"{name}_curved_beta_mp_rad": curved_bmp,
                f"{name}_flat_h_m": flat_h,
                f"{name}_flat_s_m": flat_s,
                f"{name}_curved_N_n": n_c,
                f"{name}_curved_xi": xi_c,
                f"{name}_flat_N_n": n_f,
                f"{name}_flat_xi": xi_f,
                f"{name}_curved_asp_n": asp_c,
                f"{name}_flat_asp_n": asp_f,
                f"{name}_curved_hmin_m": hmin_c,
                f"{name}_flat_hmin_m": hmin_f,
                f"{name}_land_bmp_rad": land,
            }
        )
    for field in (
        "eccentricity_x_m",
        "eccentricity_y_m",
        "rotor_attitude_deviation_rad",
        "in_piece_x_m",
        "in_piece_y_m",
        "in_piece_attitude_rad",
        "out_piece_x_m",
        "out_piece_y_m",
        "out_piece_attitude_rad",
        "in_curved_separation_m",
        "out_curved_separation_m",
        "in_flat_separation_m",
        "out_flat_separation_m",
        "seal_normal_force_n",
    ):
        rec[field] = np.asarray(getattr(orbit, field), dtype=float)
    for ch, values in (orbit.sample_channels or {}).items():
        rec[f"ch_{ch}"] = np.asarray(values, dtype=float)
    scalars = {
        "curved_friction_power_w": orbit.curved_friction_power_w,
        "flat_friction_power_w": orbit.flat_friction_power_w,
        "bush_friction_power_w": orbit.bush_friction_power_w,
        "journal_friction_power_w": orbit.journal_friction_power_w,
        "seal_contact_friction_power_w": orbit.seal_contact_friction_power_w,
        "piece_friction_power_w": orbit.piece_friction_power_w,
        "wall_s": wall,
        "fingerprint": physics_fingerprint(),
        "settings": settings,
        "case": case,
    }

    # Check against the cached 180-sample case: every 4th sample is the same t_eval.
    cached = np.load(ROOT / "results" / "clearance_study" / "cases" / case / "orbit.npz")
    check = {}
    for field in ("in_piece_x_m", "in_piece_y_m", "out_piece_x_m", "rotor_attitude_deviation_rad"):
        diff = float(np.max(np.abs(rec[field][::4] - cached[field])))
        check[field] = diff
    scalars["cache_check_max_abs_diff"] = check
    # True separation recomputed here vs the solver's own *_separation_m (7.5: 1e-9 m)
    sep_check = {}
    for name in names:
        sep_check[f"{name}_curved"] = float(
            np.max(np.abs(rec[f"{name}_curved_hmin_m"] - rec[f"{name}_curved_separation_m"]))
        )
        sep_check[f"{name}_flat"] = float(
            np.max(np.abs(rec[f"{name}_flat_hmin_m"] - rec[f"{name}_flat_separation_m"]))
        )
    scalars["separation_check_max_abs_diff_m"] = sep_check

    folder = OUT / key / "9dof"
    folder.mkdir(parents=True, exist_ok=True)
    np.savez(folder / "reference.npz", **rec)
    (folder / "reference_meta.json").write_text(json.dumps(scalars, indent=1), encoding="utf-8")
    return folder


if __name__ == "__main__":
    for key in sys.argv[1:] or ("seer_a", "pc2"):
        t0 = time.perf_counter()
        print(key, "->", run(key), f"{time.perf_counter() - t0:.0f} s", flush=True)
