"""The pressure-driven half of the wall shear, on both bush films.

The wall shear stress in a lubricating film has two parts::

    tau(y=0) = mu U/h - (h/2) dp/dx      (the stationary wall)
    tau(y=h) = mu U/h + (h/2) dp/dx      (the wall moving at U)

Only ``mu U/h`` was modelled. That is harmless where entrainment dominates and wrong where
pressure does, and the two bush films sit on opposite sides of that line: the flat pad slides
along the vane at ~0.54 m/s, while the curved piece nearly co-rotates with the rotor groove
(relative slide ~0.17 m/s) on a squeeze-driven film.

Two things are pinned here, and the second is the one that bites:

* **Energy.** The work the moving wall does on the film must equal the dissipation. A term
  present in the force and missing from the power (or the reverse) breaks this identity, and
  that exact failure has shipped twice -- the tangential terms that were computed as power but
  never returned to the EOM, and the OUT piece's flat friction sign, which ``u^2`` hid.
* **Which wall.** The piece is the *stationary* wall on the curved film and the *moving* wall
  on the flat one, so the same physics enters with opposite signs. The Couette term could not
  tell those cases apart, so nothing in the suite exercised this convention before.
"""

from __future__ import annotations

import numpy as np
import pytest

from mochi.common.films import arc_film_force, flat_slider_film, poiseuille_shear_and_dissipation

MU = 0.010
NO_CLAMP = -1.0e12  # full Sommerfeld: the identities below need the solved field, unclipped

ARC = dict(radius_m=7.97e-3, length_m=21.0e-3, clearance_m=30.0e-6, viscosity_pa_s=MU)
PAD = dict(length_m=11.0e-3, height_m=21.0e-3, clearance_m=10.0e-6, viscosity_pa_s=MU)


@pytest.fixture(scope="module")
def orbit_small():
    """A deliberately tiny mixed-lubrication orbit.

    This test checks that the reported channels *add up*, which is arithmetic over whatever
    the run produced -- it needs no convergence, so it buys none. The physics is pinned by
    the analytic identities above and by tests/test_rotor_bush_dynamics.py.
    """

    from mochi.common.chamber import build_cycle_trace
    from mochi.common.geometry import RotaryGeometry
    from mochi.film9.dynamics import integrate_rotor_bush_orbit

    geometry = RotaryGeometry.default()
    return integrate_rotor_bush_orbit(
        geometry,
        revolutions=1,
        samples=8,
        grid_samples=60,
        n_beta=41,
        n_s=31,
        trace=build_cycle_trace(geometry, samples=240),
        curved_shear_moment=True,
        flat_mixed_lubrication=True,
    )


def _arc(omega: float, eps: float, n: int = 6001):
    """Piece held still, groove turning at ``omega``: entrainment is the mean, so half."""

    return arc_film_force(
        -eps * ARC["clearance_m"], 0.0, 0.0, 0.0, 0.5 * omega,
        beta_start_rad=0.0, beta_end_rad=np.pi, n_beta=n,
        cavitation_pressure_pa=NO_CLAMP, shear_speed_rad_s=omega, return_field=True, **ARC,
    )


@pytest.mark.parametrize("slide", [0.30, 0.86])
@pytest.mark.parametrize("tilt", [2.0e-4, 6.0e-4])
def test_flat_pad_energy_balance(slide: float, tilt: float) -> None:
    """Work by the sliding pad == Couette + Poiseuille dissipation.

    Pure entrainment with ``p = 0`` at both ends: the vane does no work and no flow work
    crosses the ends, so the pad's work is the whole energy budget.
    """

    pad = flat_slider_film(
        0.0, -tilt, 0.0, 0.0, slide, n_s=4001, cavitation_pressure_pa=NO_CLAMP, **PAD
    )
    work = -pad.shear_force_n * slide
    dissipation = pad.couette_dissipation_w + pad.poiseuille_dissipation_w

    assert dissipation > 0.0
    assert work == pytest.approx(dissipation, rel=1e-6)
    # And the new half is a real share of it, not a rounding crumb.
    assert pad.poiseuille_dissipation_w / dissipation > 0.01


@pytest.mark.parametrize("omega", [10.0, 34.0])
@pytest.mark.parametrize("eps", [0.3, 0.7])
def test_curved_arc_energy_balance(omega: float, eps: float) -> None:
    """Work by the sweeping groove == Couette + Poiseuille dissipation."""

    arc = _arc(omega, eps)
    beta = arc.beta_rad
    d_beta = float(beta[1] - beta[0])
    slide = omega * ARC["radius_m"]
    gradient = np.gradient(arc.pressure_pa, d_beta) / ARC["radius_m"]
    # The groove is the moving wall, so it feels mu U/h + (h/2) dp/dx.
    traction = MU * slide / arc.film_m + 0.5 * arc.film_m * gradient
    work = (
        slide
        * ARC["length_m"]
        * ARC["radius_m"]
        * float(np.trapezoid(traction, dx=d_beta))
    )
    dissipation = arc.couette_dissipation_w + arc.poiseuille_dissipation_w

    assert dissipation > 0.0
    assert work == pytest.approx(dissipation, rel=1e-6)
    assert arc.poiseuille_dissipation_w / dissipation > 0.05


def test_the_piece_is_the_stationary_wall_on_the_curved_film() -> None:
    """Curved: ``tau = mu U/h - (h/2) dp/dx``. The MINUS is the whole point of this test."""

    omega = 20.0
    arc = _arc(omega, 0.7, n=2001)
    d_beta = float(arc.beta_rad[1] - arc.beta_rad[0])
    gradient = np.gradient(arc.pressure_pa, d_beta) / ARC["radius_m"]
    traction = MU * omega * ARC["radius_m"] / arc.film_m - 0.5 * arc.film_m * gradient
    moment = ARC["radius_m"] ** 2 * ARC["length_m"] * float(np.trapezoid(traction, dx=d_beta))

    assert arc.shear_moment_nm == pytest.approx(moment, rel=1e-12)
    # The opposite convention is a different number, so this test can actually fail.
    wrong = MU * omega * ARC["radius_m"] / arc.film_m + 0.5 * arc.film_m * gradient
    wrong_moment = (
        ARC["radius_m"] ** 2 * ARC["length_m"] * float(np.trapezoid(wrong, dx=d_beta))
    )
    assert not np.isclose(moment, wrong_moment, rtol=1e-3)


def test_the_piece_is_the_moving_wall_on_the_flat_film() -> None:
    """Flat: ``F = -H integral[mu U/h + (h/2) dp/ds] ds``. Opposite sign to the arc."""

    pad = flat_slider_film(
        0.0, -4.0e-4, 0.0, 0.0, 0.6, n_s=2001, cavitation_pressure_pa=NO_CLAMP,
        return_field=True, **PAD,
    )
    d_s = float(pad.position_m[1] - pad.position_m[0])
    gradient = np.gradient(pad.pressure_pa, d_s)
    traction = MU * 0.6 / pad.film_m + 0.5 * pad.film_m * gradient
    expected = -PAD["height_m"] * float(np.trapezoid(traction, dx=d_s))

    assert pad.shear_force_n == pytest.approx(expected, rel=1e-12)


def test_a_flat_pressure_field_contributes_nothing() -> None:
    """No pressure gradient, no new term -- the regression guard for the whole change."""

    film = np.full(64, 3.0e-6)
    traction, dissipation = poiseuille_shear_and_dissipation(
        film, np.full(64, 4.0e6), 1.0e-4, MU
    )
    assert np.allclose(traction, 0.0)
    assert dissipation == pytest.approx(0.0)


def test_the_friction_loop_derives_nothing_of_its_own() -> None:
    """Nothing in the dynamics module may compute a film loss or a contact load twice.

    This is the structural half of the energy tests above. The loop used to re-derive the
    viscous loss (``mu u^2 / h_min``, against the solvers' ``integral dx/h``), the flat
    asperity load (from an approach missing the wetted-pad shift), and the curved asperity
    load (a second integration). Each looked right beside its neighbour and disagreed with
    the EOM, which is how a term ends up in the power and not in the forces.

    So: one call site each, and no viscosity in this module at all -- the film solvers own it.
    """

    import ast
    import pathlib

    source = (
        pathlib.Path(__file__).resolve().parents[1]
        / "src"
        / "mochi"
        / "film9"
        / "dynamics.py"
    ).read_text(encoding="utf-8")
    tree = ast.parse(source)
    calls = [
        node.func.id
        for node in ast.walk(tree)
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
    ]

    for name in ("_flat_asperity_contact", "_curved_asperity_contact"):
        assert calls.count(name) == 1, (
            f"{name} is called {calls.count(name)} times. The friction loop must read the "
            "load the EOM used, not integrate the contact again."
        )
    assert "viscosity" not in source.lower(), (
        "rotor_bush_dynamics names a viscosity again, which means it is deriving a film "
        "shear itself. Read couette_dissipation_w / poiseuille_dissipation_w instead."
    )


def test_the_reported_channels_account_for_every_term(orbit_small) -> None:
    """The flat channel is exactly its three parts -- no term counted twice or dropped."""

    assert orbit_small.flat_friction_power_w == pytest.approx(
        orbit_small.flat_boundary_friction_power_w
        + orbit_small.flat_viscous_friction_power_w
        + orbit_small.flat_poiseuille_friction_power_w,
        rel=1e-12,
    )
    assert orbit_small.curved_friction_power_w >= orbit_small.curved_poiseuille_friction_power_w
    assert orbit_small.bush_friction_power_w == pytest.approx(
        orbit_small.curved_friction_power_w + orbit_small.flat_friction_power_w, rel=1e-12
    )


def test_a_parallel_pad_keeps_its_pure_couette_drag() -> None:
    """A parallel, non-approaching pad generates no pressure, so the drag is unchanged."""

    pad = flat_slider_film(0.0, 0.0, 0.0, 0.0, 0.5, n_s=257, **PAD)
    couette = -MU * 0.5 * PAD["height_m"] * PAD["length_m"] / PAD["clearance_m"]

    assert pad.shear_force_n == pytest.approx(couette, rel=1e-9)
    assert pad.poiseuille_dissipation_w == pytest.approx(0.0, abs=1e-15)


def test_the_curved_channel_is_its_three_mechanisms(orbit_small) -> None:
    """Curved loss splits the same three ways the flat one does, and adds back up.

    A curved total on its own reads as viscous loss. It is not: the arc runs in contact while
    barely sliding, so most of it is boundary friction, and the three mechanisms answer very
    different questions -- Couette scales with sliding speed, Poiseuille with the pressure
    gradient, boundary with the asperity load and linearly with mu_b.
    """

    assert orbit_small.curved_friction_power_w == pytest.approx(
        orbit_small.curved_couette_friction_power_w
        + orbit_small.curved_poiseuille_friction_power_w
        + orbit_small.curved_boundary_friction_power_w,
        rel=1e-12,
    )


def test_every_component_is_its_two_pieces_summed(orbit_small) -> None:
    """IN + OUT == the total, for all six components and for the asperity load.

    The per-piece table is what the totals are summed FROM, so this is checking that nothing
    is accumulated beside it -- the failure mode this module exists for, one level up.
    """

    from mochi.film9.dynamics import FRICTION_COMPONENTS, PIECE_NAMES

    per_piece = orbit_small.piece_friction_power_w
    assert set(per_piece) == {
        f"{piece}_{name}" for name in FRICTION_COMPONENTS for piece in PIECE_NAMES
    }

    totals = {
        "curved_couette": orbit_small.curved_couette_friction_power_w,
        "curved_poiseuille": orbit_small.curved_poiseuille_friction_power_w,
        "curved_boundary": orbit_small.curved_boundary_friction_power_w,
        "flat_couette": orbit_small.flat_viscous_friction_power_w,
        "flat_poiseuille": orbit_small.flat_poiseuille_friction_power_w,
        "flat_boundary": orbit_small.flat_boundary_friction_power_w,
    }
    for name, total in totals.items():
        halves = sum(per_piece[f"{piece}_{name}"] for piece in PIECE_NAMES)
        assert halves == pytest.approx(total, rel=1e-12), f"{name} does not split into its pieces"

    assert sum(orbit_small.piece_asperity_load_n.values()) == pytest.approx(
        orbit_small.mean_flat_asperity_load_n, rel=1e-12
    )
    # And the two pieces are genuinely different runs of the same geometry -- if this ever
    # holds exactly, the mirror has collapsed and both pieces are being solved as one.
    assert per_piece["in_flat_couette"] != per_piece["out_flat_couette"]


def test_poiseuille_part_of_the_arc_shear_and_the_end_gas_push() -> None:
    """A still, concentric land with a 3 MPa end-pressure drop carries pure Poiseuille shear.

    Its reported Poiseuille force is then the whole shear force, and is ``-(h/2) dp/dx`` per
    wall. Both walls take that same traction (2026-11-26 rotor-reaction fix), so the two walls
    together carry ``h (p_start - p_end) H`` along the arc -- the end gas pushing on the film.
    """

    half = 0.2
    h = ARC["clearance_m"]
    p0, p1 = 4.0e6, 1.0e6
    arc = arc_film_force(
        0.0, 0.0, 0.0, 0.0, 0.0,
        beta_start_rad=-half, beta_end_rad=half, n_beta=401,
        pressure_start_pa=p0, pressure_end_pa=p1, cavitation_pressure_pa=NO_CLAMP,
        shear_speed_rad_s=0.0, **ARC,
    )
    assert arc.poiseuille_force_x_n == pytest.approx(arc.shear_force_x_n, rel=1e-12, abs=1e-15)
    assert arc.poiseuille_force_y_n == pytest.approx(arc.shear_force_y_n, rel=1e-12)
    assert arc.poiseuille_moment_nm == pytest.approx(arc.shear_moment_nm, rel=1e-12)
    # dp/dx = (p1 - p0) / (R * 2 half); traction on the piece -(h/2) dp/dx along +beta.
    traction = -0.5 * h * (p1 - p0) / (ARC["radius_m"] * 2.0 * half)
    fy = traction * ARC["radius_m"] * ARC["length_m"] * 2.0 * np.sin(half)
    assert arc.poiseuille_force_y_n == pytest.approx(fy, rel=1e-4)
    # Both walls: twice that, i.e. the end push h (p0 - p1) H projected on the arc chord.
    assert 2.0 * fy == pytest.approx(h * (p0 - p1) * ARC["length_m"] * np.sin(half) / half, rel=1e-4)
