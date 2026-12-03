"""Closed-system and region checks for the rotor groove-arc gas fix (docs/GROOVE_ARC_GAS_FIX.md 3).

    PYTHONPATH=src python scripts/groove_gas_validate.py

G1  7-DOF (film-less, linear land): one uniform pressure on every gas and contact off; net force
    and moment on the rotor and on each piece.
G2  9-DOF (film): the same uniform pressure, the film boundary at it, at rest; rotor gas + film
    reaction, and each piece.
G3  the groove arc = 2 wetted lands + channel side + chamber sides, no gap or overlap.
G4  Pressure condition 2, reference pose, compression range 220-340 deg: groove-arc moment of
    the 7-DOF model, force and moment of the off-land arc.
G5  mirror symmetry of the groove-arc integral (suction <-> compression, x -> -x).

Writes results/groove_gas_fix/validation.json.
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from math import degrees, hypot, pi, radians
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import run_clearance_study as rcs  # noqa: E402

import mochi.common.chamber as ch  # noqa: E402
import mochi.film9.dynamics as dyn  # noqa: E402
from mochi.common.films import AXIAL_CLEARANCE_M  # noqa: E402
from mochi.common.geometry import RotaryGeometry, SwingBush, prescribed_state  # noqa: E402
from mochi.gt7.bush_contact6 import Bush6Config, Bush6Model  # noqa: E402

OUT = ROOT / "results" / "groove_gas_fix"
P0 = 2.0e6
GEOM = replace(RotaryGeometry.default(), frequency_hz=60.0)
BUSH = SwingBush()


class _Uniform:
    """Stand-in for port_timed_pressures: one pressure in both chambers."""

    def __init__(self, p):
        self.suction_pressure_pa = p
        self.compression_pressure_pa = p


def _uniform_ports(p):
    saved = ch.port_timed_pressures
    ch.port_timed_pressures = lambda *a, **k: _Uniform(p)
    return saved


def g1() -> dict:
    saved = _uniform_ports(P0)
    try:
        model = Bush6Model(GEOM, Bush6Config(recess_pressure_pa=P0, grid_samples=24))
    finally:
        ch.port_timed_pressures = saved
    worst = {"rotor_F": 0.0, "rotor_M": 0.0, "piece_F": 0.0, "piece_M": 0.0}
    for deg in (30.0, 120.0, 200.0, 300.0):
        th = radians(deg)
        q, v = model.reference_state(th)
        ev = model.evaluate(th, q, v * 0.0, damping=False)
        # contact must be off at the reference (gaps >> 4 sigma)
        for pc in ev["pieces"]:
            assert pc.curved.load_n == 0.0 and pc.flat.load_n == 0.0
            worst["piece_F"] = max(worst["piece_F"], hypot(*pc.gas_force))
            worst["piece_M"] = max(worst["piece_M"], abs(pc.gas_moment))
        # rotor gas straight from the integral at this angle (the grid interpolates it)
        fx, fy, m = ch._wetted_rotor_force(GEOM, th, P0, P0, None, BUSH, P0, "linear")
        worst["rotor_F"] = max(worst["rotor_F"], hypot(fx, fy))
        worst["rotor_M"] = max(worst["rotor_M"], abs(m))
    ok = worst["rotor_F"] < 1e-3 and worst["piece_F"] < 1e-3 and worst["rotor_M"] < 1e-6 and worst["piece_M"] < 1e-6
    return {**worst, "pass": bool(ok)}


def _nine_dof_rest_eval(n_beta: int, theta_deg: float) -> dict:
    """One evaluation of the 9-DOF right-hand side at rest under one uniform pressure.

    At rest means a vanishing crank speed (no viscous or inertial load), so the accelerations
    times the masses are the net loads. The RHS closure is captured from the integrator call.
    """

    geom = replace(GEOM, frequency_hz=1.0e-6)
    captured = {}

    class _Stop(Exception):
        pass

    def fake_ivp(fun, t_span, y0, **kw):
        captured["fun"] = fun
        captured["y0"] = np.array(y0, dtype=float)
        raise _Stop

    saved_ivp, saved_ports = dyn.solve_ivp, _uniform_ports(P0)
    dyn.solve_ivp = fake_ivp
    try:
        try:
            dyn.integrate_rotor_bush_orbit(
                geom,
                bush=BUSH,
                revolutions=1,
                samples=8,
                grid_samples=24,
                n_beta=n_beta,
                n_s=162,
                recess_pressure_pa=P0,
                cavitation_pressure_pa=0.0,
                seal_contact=False,
                flat_mixed_lubrication=True,
                curved_shear_moment=True,
            )
        except _Stop:
            pass
    finally:
        dyn.solve_ivp, ch.port_timed_pressures = saved_ivp, saved_ports
    fun, y0 = captured["fun"], captured["y0"].copy()
    omega = geom.angular_speed_rad_s
    th = radians(theta_deg)
    # reference state at theta: pieces at the reference, zero velocities
    ref = prescribed_state(geom, th)
    y0[:] = 0.0
    y0[3], y0[4] = BUSH.piece_shift_m + ref.cutout_center_m[0], ref.cutout_center_m[1]
    y0[6], y0[7] = -BUSH.piece_shift_m + ref.cutout_center_m[0], ref.cutout_center_m[1]
    d = np.asarray(fun(th / omega, y0), dtype=float)[9:]
    m_r, i_r, m_p = dyn.ROTOR_MASS_KG, dyn.ROTOR_POLAR_INERTIA_KG_M2, dyn.BUSH_PIECE_MASS_KG
    i_p = dyn._piece_inertia_about_centre(geom, BUSH, m_p)
    return {
        "rotor_F": hypot(m_r * d[0], m_r * d[1]),
        "rotor_M": abs(i_r * d[2]),
        "piece_F": max(hypot(m_p * d[3], m_p * d[4]), hypot(m_p * d[6], m_p * d[7])),
        "piece_M": max(abs(i_p * d[5]), abs(i_p * d[8])),
    }


def g2() -> dict:
    # Evaluate ON a gas-grid node (24 samples here): between nodes the prescribed rotor gas is
    # interpolated while the film reaction is exact, which alone leaves ~8 mN at 200 deg.
    half = ch.seal_over_half_angle_rad(GEOM)
    inner = np.linspace(half, 2.0 * pi - half, 24)
    node_deg = degrees(float(inner[int(np.argmin(np.abs(inner - radians(200.0))))]))
    rows = {}
    for n_beta in (242, 484, 968):
        rows[n_beta] = _nine_dof_rest_eval(n_beta, node_deg)
    # what the old double count would leave: the land at P0 on the rotor, counted twice
    regions = ch.groove_arc_regions(GEOM, radians(node_deg), BUSH)
    span = [regions.wet_in, regions.wet_out]
    fx = fy = 0.0
    for a, b in span:
        ic, is_ = ch.arc_pressure_integral(P0, P0, a, b)
        fx += GEOM.cutout_radius_m * GEOM.cylinder_height_m * ic
        fy += GEOM.cutout_radius_m * GEOM.cylinder_height_m * is_
    double_count_n = hypot(fx, fy)
    base = rows[242]
    quad = rows[484]["rotor_F"] / max(rows[242]["rotor_F"], 1e-30)
    ok_strict = base["rotor_F"] < 1e-3 and base["piece_F"] < 1e-3
    return {
        "theta_deg": node_deg,
        "by_n_beta": {str(k): v for k, v in rows.items()},
        "halving_ratio_rotor_F": quad,
        "old_double_count_n": double_count_n,
        "pass_strict_1e-3N": bool(ok_strict),
        "pass_no_double_count": bool(base["rotor_F"] < 1e-3 * double_count_n),
        "pass_rotor_F": bool(base["rotor_F"] < 1e-3),
        "note": "piece residual = trapezoid quadrature of the curved film on the land (falls with "
        "n_beta); old double count = the wetted lands at the uniform pressure counted twice",
    }


def g3() -> dict:
    worst = 0.0
    wet = []
    arc = []
    for deg in np.arange(10.0, 351.0, 5.0):
        r = ch.groove_arc_regions(GEOM, radians(float(deg)), BUSH)
        parts = [r.mouth_out, r.wet_out, r.channel, r.wet_in, r.mouth_in]
        ends_ok = all(abs(parts[i][1] - parts[i + 1][0]) < 1e-12 for i in range(4))
        total = sum(b - a for a, b in parts)
        worst = max(worst, abs(degrees(total - (r.arc[1] - r.arc[0]))), 0.0 if ends_ok else 1.0)
        wet.append(degrees((r.wet_in[1] - r.wet_in[0]) + (r.wet_out[1] - r.wet_out[0])))
        arc.append(degrees(r.arc[1] - r.arc[0]))
    return {
        "max_sum_error_deg": worst,
        "arc_deg": [min(arc), max(arc)],
        "wet_sum_deg": [min(wet), max(wet)],
        "pass": bool(worst < 0.1 and 170.0 <= min(wet) and max(wet) <= 173.0 + 1e-9),
    }


def g4() -> dict:
    cond = rcs.CONDITIONS["pc2"]
    trace = ch.build_cycle_trace(GEOM, bush=BUSH)
    hgt = GEOM.cylinder_height_m
    hf = hgt - 2.0 * AXIAL_CLEARANCE_M
    moments, off_f, off_m = [], [], []
    for deg in np.arange(220.0, 340.01, 2.0):
        th = radians(float(deg))
        pr = ch.port_timed_pressures(
            GEOM, th, trace=trace, suction_port_pressure_pa=cond.suction_pa,
            discharge_port_pressure_pa=cond.discharge_pa, polytropic_exponent=cond.polytropic_exponent,
        )
        r = ch.groove_arc_regions(GEOM, th, BUSH)
        st = prescribed_state(GEOM, th)
        args = (st.cutout_center_m, st.rotor_center_m, GEOM.cutout_radius_m, hgt,
                pr.suction_pressure_pa, pr.compression_pressure_pa, cond.recess_pa)
        _, _, m = ch.groove_arc_gas_load(r, *args, "linear", BUSH.piece_outer_radius_m, hf)
        off = replace(r, wet_in=(r.wet_in[0], r.wet_in[0]), wet_out=(r.wet_out[0], r.wet_out[0]))
        fx, fy, mo = ch.groove_arc_gas_load(off, *args, "linear", BUSH.piece_outer_radius_m, hf)
        moments.append(m)
        off_f.append(hypot(fx, fy))
        off_m.append(mo)
    moments, off_f, off_m = map(np.asarray, (moments, off_f, off_m))
    mmax = float(np.max(np.abs(moments)))
    fmax = float(np.max(off_f))
    return {
        "groove_moment_max_abs_nm": mmax,
        "groove_moment_mean_nm": float(np.mean(moments)),
        "offland_force_max_n": fmax,
        "offland_force_mean_n": float(np.mean(off_f)),
        "offland_moment_max_abs_nm": float(np.max(np.abs(off_m))),
        "target": {"moment_nm": 4.9, "force_n": 960.0, "offland_moment_le_nm": 0.2},
        "pass": bool(abs(mmax / 4.9 - 1) <= 0.10 and abs(fmax / 960.0 - 1) <= 0.10 and np.max(np.abs(off_m)) <= 0.2),
    }


def _mirror(r: ch.GrooveArcRegions) -> ch.GrooveArcRegions:
    m = lambda t: (pi - t[1], pi - t[0])  # noqa: E731 -- x -> -x maps beta -> pi - beta
    return ch.GrooveArcRegions(
        arc=m(r.arc), mouth_out=m(r.mouth_in), wet_out=m(r.wet_in), channel=m(r.channel),
        wet_in=m(r.wet_out), mouth_in=m(r.mouth_out),
    )


def g5() -> dict:
    worst = 0.0
    hgt = GEOM.cylinder_height_m
    hf = hgt - 2.0 * AXIAL_CLEARANCE_M
    for deg in (60.0, 150.0, 250.0, 320.0):
        th = radians(deg)
        r = ch.groove_arc_regions(GEOM, th, BUSH)
        st = prescribed_state(GEOM, th)
        (gx, gy), (bx, by) = st.cutout_center_m, st.rotor_center_m
        for mode in ("linear", "film"):
            a = ch.groove_arc_gas_load(r, (gx, gy), (bx, by), GEOM.cutout_radius_m, hgt,
                                       0.8e6, 2.1e6, 4.0e6, mode, BUSH.piece_outer_radius_m, hf)
            b = ch.groove_arc_gas_load(_mirror(r), (-gx, gy), (-bx, by), GEOM.cutout_radius_m, hgt,
                                       2.1e6, 0.8e6, 4.0e6, mode, BUSH.piece_outer_radius_m, hf)
            scale = max(abs(a[0]), abs(a[1]), 1.0)
            worst = max(worst, abs(a[0] + b[0]) / scale, abs(a[1] - b[1]) / scale,
                        abs(a[2] + b[2]) / max(abs(a[2]), 1e-3))
    return {"max_relative_error": worst, "pass": bool(worst < 1e-6)}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"G1": g1(), "G2": g2(), "G3": g3(), "G4": g4(), "G5": g5()}
    (OUT / "validation.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
