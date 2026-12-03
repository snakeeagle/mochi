"""Load ledger (docs/DIRECTION_AUDIT_SPEC.md §4): per body it sums to what the model applies.

The ledger records each load where the model adds it to an equation of motion, split by source
(film pressure, Couette, Poiseuille, asperity, damping, friction, seal, journal, gas). Its sum
per body must equal the force and moment the equations got, to rounding (relative 1e-12 of the
sum of the magnitudes of that body's terms). Fixed bodies (vane, cylinder, pin) carry the
reactions and have no equation to compare with.
"""

from __future__ import annotations

import numpy as np
import pytest

from mochi.common import frames
from mochi.common.geometry import RotaryGeometry

RTOL = 1e-12


def _check(terms, totals) -> dict[str, float]:
    sums = frames.body_totals(terms)
    worst = {}
    for body, applied in totals.items():
        mine = [t for t in terms if t.on == body]
        f_scale = sum(abs(t.force[0]) + abs(t.force[1]) for t in mine) or 1.0
        m_scale = sum(abs(t.moment) for t in mine) or 1.0
        df = max(abs(sums[body][0] - applied[0]), abs(sums[body][1] - applied[1])) / f_scale
        dm = abs(sums[body][2] - applied[2]) / m_scale
        worst[body] = max(df, dm)
        assert df <= RTOL and dm <= RTOL, (body, df, dm)
    return worst


def _check_terms(terms) -> None:
    for t in terms:
        assert t.source in frames.LOAD_SOURCES, t
        assert t.on in {"rotor", "piece+1", "piece-1", "vane", "cylinder", "pin"}, t
        assert t.partner is None or t.partner != t.on, t
        assert np.isfinite(t.force).all() and np.isfinite(t.moment), t


@pytest.fixture(scope="module")
def film9_model():
    from mochi.film9.dynamics import film9_load_model

    return film9_load_model(
        RotaryGeometry.default(),
        grid_samples=60,
        n_beta=41,
        n_s=31,
        curved_shear_moment=True,
        flat_mixed_lubrication=True,
    )


def _film9_state(theta: float) -> np.ndarray:
    """Pieces near their datum, moving with the groove, plus small random deviations."""

    from mochi.common.geometry import SwingBush
    from mochi.common.rigid_body import _reference_attitude

    g, bush = RotaryGeometry.default(), SwingBush()
    rng = np.random.default_rng(int(theta * 10))
    state = np.zeros(18)
    att = _reference_attitude(g, theta)
    for k, side in enumerate((1.0, -1.0)):
        pos, vel, _ = frames.piece_reference(
            g.eccentricity_m, g.cutout_offset_m, bush.piece_shift_m, theta,
            g.angular_speed_rad_s, side, att,
        )  # fmt: skip
        state[3 + 3 * k : 5 + 3 * k] = pos
        state[12 + 3 * k : 14 + 3 * k] = vel
        state[3 + 3 * k : 6 + 3 * k] += rng.normal(0.0, [0.2e-6, 0.2e-6, 2e-5])
        state[12 + 3 * k : 15 + 3 * k] += rng.normal(0.0, [0.02, 0.02, 2.0])
    state[0:3] = rng.normal(0.0, [0.3e-6, 0.3e-6, 2e-5])
    state[9:12] = rng.normal(0.0, [0.02, 0.02, 2.0])
    return state


@pytest.mark.parametrize("theta", [0.4, 1.7, 3.1, 4.6, 5.9])
def test_film9_ledger_sums_to_the_equations_of_motion(film9_model, theta: float) -> None:
    state = _film9_state(theta)
    terms: list = []
    totals: dict = {}
    film9_model.evaluate(theta, state, ledger=terms, totals=totals)
    _check_terms(terms)
    _check(terms, totals)
    names = {t.name for t in terms}
    for expected in (
        "curved_film_pressure", "curved_couette", "curved_poiseuille", "curved_asperity",
        "curved_boundary_friction", "flat_film_pressure", "flat_couette", "flat_poiseuille",
        "flat_asperity", "flat_boundary_friction", "rotor_gas", "journal_film_pressure",
        "journal_friction", "seal_normal", "seal_friction",
    ):  # fmt: skip
        assert expected in names, expected
    # the fixed bodies get the reactions
    assert {t.on for t in terms} >= {"vane", "pin", "cylinder"}


def test_film9_ledger_does_not_change_the_result(film9_model) -> None:
    theta = 2.2
    state = _film9_state(theta)
    plain = film9_model.evaluate(theta, state)
    recorded = film9_model.evaluate(theta, state, ledger=[], totals={})
    assert plain == recorded


@pytest.fixture(scope="module")
def gt7_model():
    from mochi.gt7.bush_contact6 import Bush6Config, Bush6Model

    return Bush6Model(
        RotaryGeometry.default(), Bush6Config(roller="M1", n_beta=41, n_s=31, grid_samples=60)
    )


@pytest.mark.parametrize("theta", [0.3, 1.5, 2.6, 3.8, 5.0, 6.0])
def test_gt7_ledger_sums_to_the_equations_of_motion(gt7_model, theta: float) -> None:
    rng = np.random.default_rng(int(theta * 10) + 1)
    q, v = gt7_model.reference_state(theta)
    # push both pieces into contact on both faces so every term is loaded
    for k, side in enumerate((1.0, -1.0)):
        q[3 * k] -= side * (gt7_model.flat_gap - 0.3e-6)  # flat within ~0.3 um of the vane
        q[3 * k + 1] += rng.normal(0.0, 1e-6)
        q[3 * k + 2] = rng.normal(0.0, 2e-5)
        v[3 * k : 3 * k + 3] += rng.normal(0.0, [0.02, 0.02, 2.0])
    q[6], v[6] = rng.normal(0.0, 2e-4), rng.normal(0.0, 2.0)
    terms, totals = gt7_model.ledger(theta, q, v, damping=True)
    _check_terms(terms)
    _check(terms, totals)
    ev = gt7_model.evaluate(theta, q, v, damping=True)
    assert any(p.flat.load_n > 0.0 or p.curved.load_n > 0.0 for p in ev["pieces"])


def test_gt7_state_path_matches_the_production_path(gt7_model) -> None:
    theta = 1.1
    q, v = gt7_model.reference_state(theta)
    q[0] -= 3e-6
    v[2] = 0.5
    a = gt7_model.evaluate(theta, q, v, damping=True)
    b = gt7_model.loads(
        gt7_model.kinematic_state(theta, q, v), gt7_model.environment(theta), damping=True
    )
    for pa, pb in zip(a["pieces"], b["pieces"], strict=True):
        assert pa.force == pb.force and pa.moment == pb.moment
    assert a["rotor"]["moment_sum"] == b["rotor"]["moment_sum"]
    assert a["rotor"]["journal"] == b["rotor"]["journal"]
