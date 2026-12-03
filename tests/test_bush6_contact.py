"""Film-less 6-DOF bush contact model (docs/BUSH_6DOF_CONTACT_MODEL_SPEC.md 5)."""

from __future__ import annotations

from dataclasses import replace
from math import pi, radians

import numpy as np
import pytest

from mochi.common.contact import BUSH_CURVED_ASPERITY, BUSH_FLAT_ASPERITY
from mochi.common.geometry import RotaryGeometry, prescribed_state
from mochi.film9.dynamics import _curved_asperity_contact, _flat_asperity_contact
from mochi.gt7.bush_contact6 import (
    Bush6Config,
    Bush6Model,
    RollerReplay,
    fourier_rate,
    linear_flat_gas,
    linear_land_gas,
    solve_static_frame,
)


@pytest.fixture(scope="module")
def model() -> Bush6Model:
    geo = replace(RotaryGeometry.default(), frequency_hz=60.0)
    cfg = Bush6Config(
        recess_pressure_pa=4.0e6,
        suction_port_pressure_pa=0.663e6,
        discharge_port_pressure_pa=2.349e6,
        polytropic_exponent=1.09,
        grid_samples=24,  # coarse gas grid: these tests do not depend on its resolution
    )
    return Bush6Model(geo, cfg)


def test_rotor_cm_offset_is_the_cad_constant(model):
    """The contact model's rotor CM is the CAD constant, not the section integral."""

    from mochi.common.rigid_body import ROTOR_CM_OFFSET_N_M, ROTOR_CM_OFFSET_TAU_M

    assert (model.rotor_cm_n, model.rotor_cm_tau) == (ROTOR_CM_OFFSET_N_M, ROTOR_CM_OFFSET_TAU_M)


def test_linear_land_gas_matches_quadrature():
    a, b = 0.2, 1.6
    ref = np.linspace(a, b, 200001)
    p = 1e6 + (3e6 - 1e6) * (ref - a) / (b - a)
    fx = -2e-3 * np.trapezoid(p * np.cos(ref), ref)
    fy = -2e-3 * np.trapezoid(p * np.sin(ref), ref)
    got = linear_land_gas(1e6, 3e6, a, b, 1e-3, 2.0)
    assert got[0] == pytest.approx(fx, rel=1e-9)
    assert got[1] == pytest.approx(fy, rel=1e-9)


def test_linear_flat_gas_matches_quadrature():
    length, w, h = 11.5e-3, 0.2e-3, 21e-3
    s = np.linspace(-length / 2, length / 2, 400001)
    p = 4e6 + (0.6e6 - 4e6) * (s + length / 2) / length
    for side, centre in ((1.0, 0.01), (-1.0, pi - 0.01)):
        fx, fy, m = linear_flat_gas(4e6, 0.6e6, length, w, side, centre, h)
        force = h * np.trapezoid(p, s)
        assert fx == pytest.approx(force * np.cos(centre), rel=1e-9)
        assert fy == pytest.approx(force * np.sin(centre), rel=1e-6, abs=1e-6)
        assert m == pytest.approx(-side * h * np.trapezoid(p * (s + w), s), rel=1e-8)


@pytest.mark.parametrize("deg", [0.0, 45.0, 200.0, 300.0])
def test_v1_closed_contour_has_zero_resultant(model, deg):
    th = radians(deg)
    q, v = model.reference_state(th)
    pose = model.roller_pose(th)
    uniform = Bush6Model(
        model.geometry, replace(model.config, recess_pressure_pa=4.0e6), gas_grid=model.gas_grid
    )
    for k, side in enumerate((1.0, -1.0)):
        pl = uniform.piece_loads(
            th, side, tuple(q[3 * k : 3 * k + 3]), tuple(v[3 * k : 3 * k + 3]), pose,
            damping=False, chamber=(4.0e6, 4.0e6),
        )
        assert abs(pl.gas_force[0]) < 1e-6 and abs(pl.gas_force[1]) < 1e-6
        assert abs(pl.gas_moment) < 1e-9


def test_v7_datum_matches_9dof_initial_state(model):
    for deg in (0.0, 90.0, 233.0):
        th = radians(deg)
        q, _ = model.reference_state(th)
        ref = prescribed_state(model.geometry, th)
        assert q[0] == pytest.approx(model.shift, abs=1e-12)
        assert q[3] == pytest.approx(-model.shift, abs=1e-12)
        assert q[1] == pytest.approx(ref.cutout_center_m[1], abs=1e-9)
        pose = model.roller_pose(th)
        assert pose.groove[0] == pytest.approx(ref.cutout_center_m[0], abs=1e-9)
        pl = model.piece_loads(th, 1.0, tuple(q[:3]), (0.0, 0.0, 0.0), pose, damping=False)
        assert pl.flat.h.min() == pytest.approx(model.flat_gap, abs=1e-12)
        assert pl.curved.h.min() == pytest.approx(model.curved_gap - model.shift, abs=1e-9)


def test_v3_contact_sums_match_9dof_helpers(model):
    th = radians(30.0)
    m0 = Bush6Model(
        model.geometry, replace(model.config, mu_b=0.0, roller="M0"), gas_grid=model.gas_grid
    )
    _, v = m0.reference_state(th)
    fr = solve_static_frame(m0, th, v)
    assert fr.status == "ok"
    pose = m0.roller_pose(th)
    for k, side in enumerate((1.0, -1.0)):
        q = fr.q[3 * k : 3 * k + 3]
        pl = m0.piece_loads(th, side, tuple(q), tuple(v[3 * k : 3 * k + 3]), pose, damping=False)
        fx, fy, load = _curved_asperity_contact(
            q[0] - pose.groove[0], q[1] - pose.groove[1], pl.land[0], pl.land[1],
            m0.radius, m0.height, m0.curved_gap, BUSH_CURVED_ASPERITY, m0.config.n_beta,
        )
        assert pl.curved.load_n == pytest.approx(load, rel=1e-9, abs=1e-9)
        assert float(np.sum(-pl.curved.normal_n * np.cos(pl.curved.coord))) == pytest.approx(fx, rel=1e-9, abs=1e-9)
        assert float(np.sum(-pl.curved.normal_n * np.sin(pl.curved.coord))) == pytest.approx(fy, rel=1e-9, abs=1e-9)
        tilt = -side * q[2]
        f_n, _ = _flat_asperity_contact(
            m0.shift - side * q[0] - pl.wet_offset * tilt, tilt, m0.flat_gap, BUSH_FLAT_ASPERITY,
            pl.flat_length, m0.height, m0.config.n_s,
        )
        assert pl.flat.load_n == pytest.approx(f_n, rel=1e-9, abs=1e-9)


def test_static_frame_balances(model):
    th = radians(45.0)
    _, v = model.reference_state(th)
    fr = solve_static_frame(model, th, v)
    assert fr.status == "ok"
    res = model.static_residual(th, fr.q, v)
    assert np.max(np.abs(res[[0, 1, 3, 4]])) < 1e-5  # N
    assert np.max(np.abs(res[[2, 5]])) < 1e-8  # N m
    assert abs(res[6]) < 1e-6  # V6: rotor moment balance, N m


def test_roller_replay_reproduces_samples_and_rates():
    n = 180
    th = 0.1 + np.arange(n) * 2 * pi / n
    ex = 3e-6 * np.sin(th) + 1e-6 * np.cos(3 * th)
    rep = RollerReplay(th, ex, 0 * ex, 0 * ex, omega_rad_s=10.0)
    val, rate, acc = rep(th[7])
    assert val[0] == pytest.approx(ex[7], abs=1e-15)
    assert rate[0] == pytest.approx(10.0 * (3e-6 * np.cos(th[7]) - 3e-6 * np.sin(3 * th[7])), rel=1e-9)
    assert acc[0] == pytest.approx(100.0 * (-3e-6 * np.sin(th[7]) - 9e-6 * np.cos(3 * th[7])), rel=1e-9)


def test_fourier_rate():
    th = np.arange(720) * 2 * pi / 720
    vals = np.c_[np.sin(2 * th), np.cos(th)]
    rate = fourier_rate(vals, 5.0)
    assert np.allclose(rate[:, 0], 10.0 * np.cos(2 * th), atol=1e-9)
    assert np.allclose(rate[:, 1], -5.0 * np.sin(th), atol=1e-9)
