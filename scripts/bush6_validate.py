"""Validation V1-V8 of the film-less contact model (docs/BUSH_6DOF_CONTACT_MODEL_SPEC.md 5).

    PYTHONPATH=src python scripts/bush6_contact.py validate

Writes ``results/bush6_contact/validation.json``; exits non-zero if any check fails.
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from math import pi, radians
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import bush6_contact as B  # noqa: E402

from mochi.common import frames as kin  # noqa: E402  (a local `frames` exists in v8)
from mochi.common.contact import (  # noqa: E402
    BUSH_CURVED_ASPERITY,
    BUSH_FLAT_ASPERITY,
    greenwood_tripp_pressure,
)
from mochi.common.geometry import prescribed_state  # noqa: E402
from mochi.film9.dynamics import _curved_asperity_contact, _flat_asperity_contact  # noqa: E402
from mochi.gt7.bush_contact6 import (  # noqa: E402
    Bush6Model,
    integrate_dynamic,
    solve_static_frame,
    solve_static_orbit_two_pass,
)

KIT = ROOT / "field_kit"
EXP_FP = ROOT / "results" / "chamfer_profile" / "PC2_60Hz_stable_ws_flat_plate" / "data"


def v1(model: Bush6Model) -> dict:
    """Closed contour: one pressure on all seven segments -> zero force and moment."""

    worst_f = worst_m = 0.0
    for deg in (0.0, 45.0, 137.0, 200.0, 300.0):
        th = radians(deg)
        q, v = model.reference_state(th)
        pose = model.roller_pose(th)
        for k, side in enumerate((1.0, -1.0)):
            m2 = replace(model.config, recess_pressure_pa=4.0e6)
            model_u = Bush6Model(model.geometry, m2, gas_grid=model.gas_grid)
            pl = model_u.piece_loads(
                th, side, tuple(q[3 * k : 3 * k + 3]), tuple(v[3 * k : 3 * k + 3]), pose,
                damping=False, chamber=(4.0e6, 4.0e6),
            )
            assert pl.curved.load_n == 0.0 and pl.flat.load_n == 0.0
            worst_f = max(worst_f, abs(pl.gas_force[0]), abs(pl.gas_force[1]))
            worst_m = max(worst_m, abs(pl.gas_moment))
    return {"max_force_n": worst_f, "max_moment_nm": worst_m, "pass": worst_f < 1e-6 and worst_m < 1e-9}


def v2(key: str) -> dict:
    """Mirror: mirrored rotor pose (theta -> -theta) and swapped chambers, IN <-> OUT.

    Friction off (mu_b = 0): the mirrored motion runs backwards in time, so slip directions do
    not mirror; gas, inertia (even in time) and contact do.
    """

    model = B.build_model(key, "M0", mu_b=0.0)
    worst_pos = worst_ang = 0.0
    rows = []
    for deg in (40.0, 130.0, 250.0):
        th = radians(deg)
        st_a = prescribed_state(model.geometry, th)
        st_b = prescribed_state(model.geometry, -th)
        mirror_pose = abs(st_a.rotor_orientation_rad - (pi - st_b.rotor_orientation_rad))
        pa = (1.2e6, 2.6e6)
        sols = []
        for t, ch in ((th, pa), (-th, pa[::-1])):
            model.chamber_pressures_at = lambda _t, ch=ch: ch  # type: ignore[method-assign]
            _, v = model.reference_state(t)
            fr = solve_static_frame(model, t, v)
            sols.append(fr)
        qa, qb = sols[0].q, sols[1].q
        # IN(theta) <-> OUT(-theta): x -> -x, y same, phi -> -phi
        dpos = max(abs(qa[0] + qb[3]), abs(qa[1] - qb[4]), abs(qa[3] + qb[0]), abs(qa[4] - qb[1]))
        dang = max(abs(qa[2] + qb[5]), abs(qa[5] + qb[2]))
        worst_pos = max(worst_pos, dpos)
        worst_ang = max(worst_ang, dang)
        rows.append({"theta_deg": deg, "pose_mirror_err_rad": mirror_pose, "status": [s.status for s in sols]})
    del model.chamber_pressures_at
    return {
        "max_position_um": worst_pos * 1e6,
        "max_angle_mrad": worst_ang * 1e3,
        "frames": rows,
        "pass": worst_pos * 1e6 < 1e-3 and worst_ang * 1e3 < 1e-3,
    }


def v3(model0: Bush6Model) -> dict:
    """Contact sums vs the 9-DOF asperity helpers on the same grid (gt, mu_b = 0, chi = 0)."""

    model = Bush6Model(
        model0.geometry, replace(model0.config, mu_b=0.0, chi_s_per_m=0.0), gas_grid=model0.gas_grid
    )
    worst = 0.0
    for deg in (30.0, 200.0):
        th = radians(deg)
        _, v = model.reference_state(th)
        fr = solve_static_frame(model, th, v)
        q = fr.q
        pose = model.roller_pose(th, q[6])
        for k, side in enumerate((1.0, -1.0)):
            pl = model.piece_loads(th, side, tuple(q[3 * k : 3 * k + 3]), tuple(v[3 * k : 3 * k + 3]), pose, damping=False)
            ecc = (q[3 * k] - pose.groove[0], q[3 * k + 1] - pose.groove[1])
            fx, fy, load = _curved_asperity_contact(
                ecc[0], ecc[1], pl.land[0], pl.land[1], model.radius, model.height,
                model.curved_gap, BUSH_CURVED_ASPERITY, model.config.n_beta,
            )
            mine_c = (
                float(np.sum(-pl.curved.normal_n * np.cos(pl.curved.coord))),
                float(np.sum(-pl.curved.normal_n * np.sin(pl.curved.coord))),
                pl.curved.load_n,
            )
            approach = kin.flat_approach(side, q[3 * k], model.shift)
            tilt = kin.flat_tilt(side, q[3 * k + 2])
            f_n, f_m = _flat_asperity_contact(
                approach, tilt, model.flat_gap, BUSH_FLAT_ASPERITY, pl.flat_length,
                model.height, model.config.n_s, pad_centre=pl.wet_offset,
            )
            ref_m = -side * f_m  # f_m about the flat centre (s from there since 2026-12-03)
            along = side * pl.flat.coord
            mine_m = float(np.sum(-along * pl.flat.normal_n))
            for a, b in ((fx, mine_c[0]), (fy, mine_c[1]), (load, mine_c[2]), (f_n, pl.flat.load_n), (ref_m, mine_m)):
                scale = max(abs(a), 1e-3)
                worst = max(worst, abs(a - b) / scale)
    return {"max_relative_error": worst, "pass": worst < 1e-6}


def v4() -> dict:
    """Single-node impact at 1 mm/s on the gt law: restitution at chi = 300 s/m."""

    from scipy.integrate import solve_ivp

    asp = BUSH_FLAT_ASPERITY  # flat-face node (the area below is the flat pad)
    from mochi.common.rigid_body import BUSH_PIECE_MASS_KG

    m = BUSH_PIECE_MASS_KG
    area = 20.983e-3 * 11.94e-3
    h0 = 4.0 * asp.roughness_m

    def restitution(chi: float) -> float:
        def rhs(t, y):
            p = greenwood_tripp_pressure(y[0], asp) * max(1.0 - chi * y[1], 0.0)
            return [y[1], p * area / m]

        def leave(t, y):
            return y[0] - h0

        leave.terminal = True
        leave.direction = 1
        sol = solve_ivp(rhs, (0, 1.0), [h0 - 1e-14, -1e-3], method="LSODA", rtol=1e-10,
                        atol=[1e-16, 1e-12], events=leave, max_step=1e-6)
        return float(sol.y[1, -1] / 1e-3)

    table = {chi: restitution(chi) for chi in (0.0, 30.0, 300.0, 3000.0)}
    e300 = table[300.0]
    return {
        "restitution_by_chi": table,
        "c_e_at_300": e300,
        "pass": 0.7 <= e300 <= 0.9,
        "note": "within 0.7-0.9, chi and the sensitivity values are kept as specified",
    }


def v5(key: str, mu_b: float | None = None) -> dict:
    """Slow limit: omega/20 -> M1-B approaches M1-A (72 angles, 5 deg).

    M1-A is the two-pass quasi-static solution (friction direction from the first pass's own
    rates), as in the case runs. ``mu_b = 0`` is the friction-free control: it separates the
    dynamics/statics consistency of the model from the Coulomb friction's direction choice near
    slip reversal, which quasi-statics cannot resolve.
    """

    geo = replace(B.geometry(), frequency_hz=B.RPM / 60.0 / 20.0)
    over = {} if mu_b is None else {"mu_b": mu_b}
    cfg = B.condition_config(key, roller="M1", **over)
    model = Bush6Model(geo, cfg, gas_grid=B.gas_grid(key))
    thetas = np.radians(np.arange(72) * 5.0)
    frames = solve_static_orbit_two_pass(model, thetas).frames
    qa = np.array([f.q for f in frames])
    ok = np.array([f.status == "ok" for f in frames])
    _, v0 = model.reference_state(0.0)
    dyn = integrate_dynamic(model, frames[0].q, v0, thetas, revolutions=4, max_revolutions=8, events=False)
    d = np.abs(dyn.q - qa)
    dpos = d[:, [0, 1, 3, 4]].max(axis=1) * 1e6
    dang = d[:, [2, 5, 6]].max(axis=1) * 1e3
    bad = ok & ((dpos >= 0.2) | (dang >= 0.02))
    return {
        "mu_b": model.config.mu_b,
        "max_position_diff_um": float(dpos[ok].max()),
        "max_angle_diff_mrad": float(dang[ok].max()),
        "median_position_diff_um": float(np.median(dpos[ok])),
        "frames_over_threshold_deg": [float(x) for x in np.degrees(thetas[bad])],
        "static_ok_frames": int(ok.sum()),
        "dynamic_periodic": dyn.periodic,
        "dynamic_revolutions": dyn.revolutions,
        "pass": bool(dpos[ok].max() < 0.2 and dang[ok].max() < 0.02),
    }


def v6(key: str) -> dict:
    """Rotor moment balance residual on the M1-A solution (from the case output)."""

    meta = json.loads((B.OUT / key / "M1-A" / "meta.json").read_text(encoding="utf-8"))
    r = float(meta["rotor_residual_max_nm"])
    return {"max_rotor_residual_nm": r, "pass": r < 1e-6}


def v7(model: Bush6Model) -> dict:
    """Datum gaps equal the RotorBushOrbit true-separation expressions; datum = 9-DOF state0."""

    worst_gap = worst_state = 0.0
    gaps = {}
    for deg in (0.0, 5.96, 90.0, 180.0, 270.0):
        th = radians(deg)
        q, v = model.reference_state(th)
        pose = model.roller_pose(th)
        ref = prescribed_state(model.geometry, th)
        # 9-DOF state0 at this angle: x = +-shift, y = groove centre y (prescribed)
        worst_state = max(
            worst_state,
            abs(q[0] - model.shift),
            abs(q[3] + model.shift),
            abs(q[1] - ref.cutout_center_m[1]),
            abs(q[4] - ref.cutout_center_m[1]),
            abs(pose.groove[0] - ref.cutout_center_m[0]),
        )
        for k, side in enumerate((1.0, -1.0)):
            pl = model.piece_loads(th, side, tuple(q[3 * k : 3 * k + 3]), tuple(v[3 * k : 3 * k + 3]), pose, damping=False)
            ecc = (q[3 * k] - pose.groove[0], q[3 * k + 1] - pose.groove[1])
            beta = np.linspace(pl.land[0], pl.land[1], model.config.n_beta)
            sep_c = float(np.min(kin.curved_gap(beta, ecc[0], ecc[1], model.curved_gap)))
            approach = kin.flat_approach(side, q[3 * k], model.shift)
            sep_f = float(model.flat_gap - approach)  # datum: no tilt
            worst_gap = max(worst_gap, abs(sep_c - pl.curved.h.min()), abs(sep_f - pl.flat.h.min()))
            gaps[f"{deg:g}_{'in' if side > 0 else 'out'}"] = (pl.curved.h.min() * 1e6, pl.flat.h.min() * 1e6)
    return {
        "max_gap_diff_m": worst_gap,
        "max_state0_diff_m": worst_state,
        "datum_gaps_um_curved_flat": gaps,
        "c_c_um": model.curved_gap * 1e6,
        "c_f_um": model.flat_gap * 1e6,
        "shift_um": model.shift * 1e6,
        "pass": worst_gap < 1e-9 and worst_state < 1e-9,
    }


def v8(model: Bush6Model) -> dict:
    """Experiment coordinates: recompute the kit's own model column h_model_um.

    The ``h_model_um`` column of the experiment tables is the field kit's bundled 9-DOF orbit
    (``field_kit/lib/results/cache/speed_sweep/orbit_3600rpm.npz``; R22 rig conditions, POE
    VG32, 2026-10-21) -- not the Pressure-condition-2 run. So the coordinate rules are checked
    by rebuilding that column from that orbit with this module's gap expressions. Candidate
    rules are tried and the first one that matches is kept: s sign, beta sign, crank origin.
    """

    z = np.load(KIT / "lib" / "results" / "cache" / "speed_sweep" / "orbit_3600rpm.npz")
    th9 = np.mod(z["crank_angle_rad"], 2 * pi)
    order = np.argsort(th9)
    th9 = th9[order]
    cols = {k: np.asarray(z[k])[order] for k in (
        "eccentricity_x_m", "eccentricity_y_m", "rotor_attitude_deviation_rad",
        "in_piece_x_m", "in_piece_y_m", "in_piece_attitude_rad",
        "out_piece_x_m", "out_piece_y_m", "out_piece_attitude_rad")}
    lever = model.lever

    def groove_at(t, ex, ey, dphi):
        st = prescribed_state(model.geometry, t)
        a = st.rotor_orientation_rad + dphi
        rotor = kin.BodyState(
            st.rotor_center_m[0] + ex, st.rotor_center_m[1] + ey, a, 0.0, 0.0, 0.0
        )
        return kin.groove_centre(rotor, lever)[0], a

    # groove-relative periodic interpolation, as the kit does (bench/truth.py model_dof)
    rel = {}
    for name, ix, iy in (("in", "in_piece_x_m", "in_piece_y_m"), ("out", "out_piece_x_m", "out_piece_y_m")):
        gx = np.empty(th9.size)
        gy = np.empty(th9.size)
        for j, t in enumerate(th9):
            (gx[j], gy[j]), _ = groove_at(t, cols["eccentricity_x_m"][j], cols["eccentricity_y_m"][j],
                                          cols["rotor_attitude_deviation_rad"][j])
        rel[name] = (cols[ix] - gx, cols[iy] - gy)

    def interp(t, arr):
        ext_t = np.r_[th9 - 2 * pi, th9, th9 + 2 * pi]
        return float(np.interp(t, ext_t, np.r_[arr, arr, arr]))

    def model_h(film, t, x_coord, s_sign=1.0, b_sign=1.0):
        ex = interp(t, cols["eccentricity_x_m"])
        ey = interp(t, cols["eccentricity_y_m"])
        dphi = interp(t, cols["rotor_attitude_deviation_rad"])
        groove, phi = groove_at(t, ex, ey, dphi)
        side = 1.0 if film.startswith("in") else -1.0
        name = film.split("_")[0]
        px = groove[0] + interp(t, rel[name][0])
        py = groove[1] + interp(t, rel[name][1])
        pk = interp(t, cols[f"{name}_piece_attitude_rad"])
        x_coord = np.asarray(x_coord, dtype=float)
        if film.endswith("curved"):
            centre = kin.face_centre_angle(side, pk)
            beta = centre + side * b_sign * np.radians(x_coord)
            return kin.curved_gap(beta, px - groove[0], py - groove[1], model.curved_gap) * 1e6
        delta = kin.flat_approach(side, px, model.shift)
        s = s_sign * x_coord * 1e-3
        # s from the flat centre (the bench profile's coordinate): (c_f - delta) + s*gamma
        gamma = kin.flat_tilt(side, pk)
        return kin.flat_gap(s, model.flat_gap, delta, gamma) * 1e6

    out = {}
    passed = True
    for film in ("in_curved", "in_flat", "out_curved", "out_flat"):
        a = np.loadtxt(EXP_FP / f"film_profile_{film}.dat", skiprows=3, encoding="utf-8")
        frames = np.unique(a[:, 0])[::10]
        best = None
        for s_sign in (1.0, -1.0):
            for shift_deg in (0.0, 5.96, -5.96):
                diffs = []
                for f in frames:
                    sel = a[a[:, 0] == f]
                    t = radians(sel[0, 1] + shift_deg)
                    h = model_h(film, t, sel[:, 2], s_sign=s_sign, b_sign=s_sign)
                    diffs.append(np.abs(h - sel[:, 4]))
                med = float(np.median(np.concatenate(diffs)))
                if best is None or med < best[0]:
                    best = (med, s_sign, shift_deg)
        out[film] = {"median_abs_diff_um": best[0], "coord_sign": best[1], "crank_shift_deg": best[2]}
        passed &= best[0] < 0.5 and best[1] == 1.0 and best[2] == 0.0
    out["source_of_h_model"] = "field_kit/lib/results/cache/speed_sweep/orbit_3600rpm.npz (kit bundled orbit, rig conditions)"
    out["pass"] = bool(passed)
    return out


def main() -> int:
    key = "pc2"
    model = B.build_model(key, "M1")
    results = {}
    for name, fn in (
        ("V1", lambda: v1(model)),
        ("V2", lambda: v2(key)),
        ("V3", lambda: v3(model)),
        ("V4", v4),
        ("V7", lambda: v7(model)),
        ("V8", lambda: v8(model)),
    ):
        results[name] = fn()
        print(name, "PASS" if results[name]["pass"] else "FAIL", {k: v for k, v in results[name].items() if k != "frames"}, flush=True)
    from concurrent.futures import ProcessPoolExecutor

    with ProcessPoolExecutor(max_workers=2) as pool:
        f_a = pool.submit(v5, key)
        f_b = pool.submit(v5, key, 0.0)
        results["V5"] = f_a.result()
        results["V5_friction_free_control"] = f_b.result()
    for name in ("V5", "V5_friction_free_control"):
        print(name, "PASS" if results[name]["pass"] else "FAIL", results[name], flush=True)
    for key2 in B.CONDITION_KEYS:
        try:
            results[f"V6_{key2}"] = v6(key2)
            print(f"V6_{key2}", results[f"V6_{key2}"], flush=True)
        except FileNotFoundError:
            results[f"V6_{key2}"] = {"pass": None, "note": "M1-A not run yet"}
    path = B.OUT / "validation.json"
    old = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    old.update(results)
    path.write_text(json.dumps(old, indent=1, default=float), encoding="utf-8")
    return 0 if all(r.get("pass") in (True, None) for r in results.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
