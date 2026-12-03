"""Smoke tests for the bush clearance / rotor chamber-side opening animation module.

These exercise the drawing/GIF path on a tiny *synthetic* orbit so the expensive coupled
9-DOF integration is never run in the test suite. Skipped when matplotlib is absent.
"""

import inspect

import numpy as np
import pytest

pytest.importorskip("matplotlib")
import matplotlib

matplotlib.use("Agg")

import mochi.film9.animation as bg
from mochi.common.geometry import RotaryGeometry


def _synthetic(n: int = 3) -> bg.BushOrbitData:
    """A finite, physically plausible few-frame orbit (positions in metres, films in metres)."""

    z = np.zeros(n)
    return bg.BushOrbitData(
        crank=np.linspace(0.5, 2.5, n),
        ejx=z + 1e-6,
        ejy=z + 1e-6,
        rdev=z + 1e-4,
        inx=z + 1e-4,
        iny=z + 0.028,
        inphi=z,
        outx=z - 1e-4,
        outy=z + 0.028,
        outphi=z,
        inc=z + 0.5e-6,
        inf=z + 2e-6,
        outc=z + 20e-6,
        outf=z + 8e-6,
        cj=15e-6,
    )


def test_orbit_data_reports_frame_count() -> None:
    assert _synthetic(4).frames == 4


def test_frame_state_is_finite_and_wrapped() -> None:
    state = bg._frame_state(RotaryGeometry.default(), _synthetic(), 0)
    assert np.isfinite(state["groove"]).all()
    assert 0.0 <= state["theta_deg"] < 360.0
    assert np.isfinite([state["in_c"], state["out_c"], state["in_f"], state["out_f"]]).all()


def test_figure_builds_and_updates() -> None:
    import matplotlib.pyplot as plt

    data = _synthetic()
    fig, update = bg._build_figure(RotaryGeometry.default(), data)
    for j in range(data.frames):
        update(j)  # must not raise for any frame
    plt.close(fig)


def test_gif_renders_to_file(tmp_path) -> None:
    out = bg.render_bush_cycle_gif(
        tmp_path / "cycle.gif", geometry=RotaryGeometry.default(), data=_synthetic(), fps=5
    )
    assert out.exists() and out.stat().st_size > 0


def test_flat_face_is_drawn_as_a_wedge_not_a_parallel_gap() -> None:
    """The piece attitude must reach the drawing: a tilted pad opens along the vane.

    The inset used to place the whole flat face at one x, so the attitude was invisible no
    matter how large it got. ``h(s) = h_c + s*tilt`` is the convention
    :func:`mochi.common.films.flat_slider_film` solves, with ``s`` running along the vane
    (world +y = outward, toward the chamber).
    """

    kw = dict(side=1.0, vane_half=4.0, gap_center_um=6.0)
    flat = [bg._wedge_face_x(y, tilt=0.0, **kw) for y in (-6.0, 0.0, 6.0)]
    assert flat[0] == pytest.approx(flat[1]) == pytest.approx(flat[2])

    tilted = [bg._wedge_face_x(y, tilt=1.0e-3, **kw) for y in (-6.0, 0.0, 6.0)]
    assert tilted[0] < tilted[1] < tilted[2]  # opens toward +y (outer / chamber end)
    assert tilted[1] == pytest.approx(flat[1])  # the centre gap is unchanged by tilt
    # A 1e-3 rad tilt over +/-6 mm is +/-6 um of film, exaggerated onto the page.
    assert tilted[2] - tilted[1] == pytest.approx(bg.EXAGGERATION * 6.0 * 1e-3)

    mirrored = [bg._wedge_face_x(y, tilt=1.0e-3, **{**kw, "side": -1.0}) for y in (-6.0, 6.0)]
    assert mirrored[0] > mirrored[1]  # the OUT piece opens the same way, drawn mirrored


def test_the_pure_hydrodynamic_preset_is_gone() -> None:
    """Production is the only preset, and the GUI defaults to it.

    'hydro' used to sit beside it, naming every flag it switched off. It cannot be integrated
    any more: the gas boundary is unconditional, so switching the contact off leaves the gas
    load with nothing to carry it and the arc closes over its whole land. Keeping a preset the
    solver refuses would make the default GUI invocation crash, which is how it was found.
    """

    assert set(bg.FILM_MODELS) == {"mixed"}
    assert inspect.signature(bg.compute_orbit_data).parameters["film_model"].default == "mixed"


def test_unknown_film_model_is_rejected() -> None:
    with pytest.raises(ValueError, match="Unknown film_model"):
        bg.compute_orbit_data(RotaryGeometry.default(), film_model="ehl")


def test_comparison_gif_renders_both_models(tmp_path) -> None:
    out = bg.render_model_comparison_gif(
        tmp_path / "compare.gif",
        geometry=RotaryGeometry.default(),
        left=_synthetic(),
        right=_synthetic(),
        fps=5,
    )
    assert out.exists() and out.stat().st_size > 0


def test_comparison_gif_requires_matching_frame_counts(tmp_path) -> None:
    with pytest.raises(ValueError, match="same crank angles"):
        bg.render_model_comparison_gif(
            tmp_path / "compare.gif",
            geometry=RotaryGeometry.default(),
            left=_synthetic(3),
            right=_synthetic(4),
        )


def test_the_mixed_preset_is_the_production_configuration() -> None:
    """The GUI must not carry its own copy of the shipped flags.

    It did, and they drifted: the banner beside them claimed 6.15 W against a measured 55.2.
    A preset is now the DIFFERENCE from `mochi.film9.io.PRODUCTION`, so "mixed" is empty
    and cannot say something other than what the measurements run.
    """

    from mochi.film9.animation import FILM_MODELS
    from mochi.film9.io import PRODUCTION

    assert FILM_MODELS["mixed"] == {}
    assert {**PRODUCTION, **FILM_MODELS["mixed"]} == PRODUCTION
    # "hydro" used to sit beside it and was checked here too, for only ever switching things
    # off; it is gone (see test_the_pure_hydrodynamic_preset_is_gone).


def test_an_unstamped_cache_counts_as_stale(tmp_path) -> None:
    """An orbit with no fingerprint predates the stamp, so it cannot be called current.

    Treating "unverifiable" as "fine" is the exact failure the stamp exists to stop -- and it
    is the one that bites, because a stale number looks like any other number.
    """

    import numpy as np

    from mochi.film9.animation import load_orbit_cache
    from mochi.film9.io import physics_fingerprint

    arrays = {
        name: np.zeros(4)
        for name in (
            "crank", "ejx", "ejy", "rdev", "inx", "iny", "inphi",
            "outx", "outy", "outphi", "inc", "inf", "outc", "outf",
        )
    }
    unstamped = tmp_path / "old.npz"
    np.savez(unstamped, **arrays, cj=15.0e-6)
    assert load_orbit_cache(unstamped).stale

    stamped = tmp_path / "new.npz"
    np.savez(
        stamped, **arrays, cj=15.0e-6, bush_w=55.193, total_w=72.128,
        fingerprint=physics_fingerprint(), label="mixed",
    )
    fresh = load_orbit_cache(stamped)
    assert not fresh.stale
    assert fresh.bush_w == pytest.approx(55.193)
    assert fresh.label == "mixed"


def test_a_panel_names_the_physics_that_produced_it(tmp_path) -> None:
    """Each panel is titled from its own orbit, so a stored one cannot borrow today's caption.

    Without that, comparing across revisions would label the old side with the new model's
    description -- and the friction figure, which used to be hardcoded here, would be wrong
    for whichever side it did not come from.
    """

    import numpy as np

    from mochi.film9.animation import _panel_title, load_orbit_cache

    arrays = {
        name: np.zeros(4)
        for name in (
            "crank", "ejx", "ejy", "rdev", "inx", "iny", "inphi",
            "outx", "outy", "outphi", "inc", "inf", "outc", "outf",
        )
    }
    old = tmp_path / "old.npz"
    np.savez(old, **arrays, cj=15.0e-6, bush_w=6.15, fingerprint="deadbeefcafe", label="mixed")
    title = _panel_title(load_orbit_cache(old))

    assert "6.15 W" in title  # its own measured loss, not the current one
    assert "deadbeefcafe" in title  # and it says whose physics that was


def _groove_arc_angles(ax, geometry, data, j: int = 0) -> "np.ndarray":
    """Azimuths, about O_h, of every point the inset drew as groove wall.

    O_h moves with the crank, so the frame index matters: the radius check below is what
    separates the wall arcs from every other red line in the drawing.
    """

    import numpy as np

    from mochi.film9.animation import _COLORS, EXAGGERATION, MM, _frame_state

    ogx = EXAGGERATION * _frame_state(geometry, data, j)["groove"][0]
    rcut = geometry.cutout_radius_m / MM
    angles = []
    for line in ax.get_lines():
        if line.get_color() != _COLORS["groove"] or line.get_linewidth() < 1.5:
            continue  # the end ticks are thinner, and are not wall
        x, y = line.get_xdata(), line.get_ydata()
        if len(x) < 10:
            continue
        if abs(float(np.hypot(x[0] - ogx, y[0])) - rcut) > 1e-6:
            continue
        angles.append(np.unwrap(np.arctan2(y, x - ogx)))
    return np.concatenate(angles) if angles else np.array([])


def test_the_inset_draws_wall_only_where_the_groove_has_one(tmp_path) -> None:
    """The groove is open at the chamber-side opening and the crank-side channel.

    A circle draws a wall there.

    The curved film and the asperity contact are both restricted to the sealing lands, so a
    full circle drew a surface the model does not have -- and, worse, hid the one motion this
    view exists to show: the lands ride the ROTOR and sweep past the stationary pieces.
    """

    import matplotlib

    matplotlib.use("Agg")
    import numpy as np
    from matplotlib import pyplot as plt

    from mochi.film9.animation import draw_inset

    geometry = RotaryGeometry.default()
    _fig, ax = plt.subplots()
    data = _synthetic(4)
    draw_inset(ax, geometry, data, 0)
    angles = _groove_arc_angles(ax, geometry, data)
    plt.close(_fig)

    assert angles.size, "no groove wall was drawn at all"
    # Two lands of 86.5 deg each, and the two openings between them: the chamber-side opening (2 x
    # 48.5) and the crank-side channel (2 x 45). They must add to the full turn.
    covered = np.sort(np.degrees(angles) % 360.0)
    gaps = np.diff(np.concatenate([covered, [covered[0] + 360.0]]))
    big = np.sort(gaps[gaps > 1.0])
    assert len(big) == 2, f"expected two openings, found gaps {big}"
    assert sorted(round(float(g)) for g in big) == [90, 97]


def test_the_drawn_land_follows_the_rotor(tmp_path) -> None:
    """Between crank angles the wall must MOVE -- that is the whole point of drawing it."""

    import matplotlib

    matplotlib.use("Agg")
    import dataclasses

    import numpy as np
    from matplotlib import pyplot as plt

    from mochi.film9.animation import draw_inset

    geometry = RotaryGeometry.default()
    # Pin the crank angles: the shared fixture samples an arbitrary arc, and this test needs
    # the two ends of the rotor swing rather than two points somewhere along it.
    data = dataclasses.replace(
        _synthetic(4), crank=np.array([0.0, 0.5 * np.pi, np.pi, 1.5 * np.pi])
    )
    starts = []
    for j in (1, 3):  # a quarter turn apart, where the swing reaches its two extremes
        _fig, ax = plt.subplots()
        draw_inset(ax, geometry, data, j)
        drawn = np.degrees(_groove_arc_angles(ax, geometry, data, j))
        # The IN land only: the two lands sit near 0 and 180 deg, and averaging across both
        # would cancel exactly the motion being measured.
        starts.append(float(drawn[np.abs(drawn) < 90.0].min()))
        plt.close(_fig)

    # The rotor swings +-10.37 deg, so its two extremes are ~20.7 deg apart.
    assert abs(starts[0] - starts[1]) == pytest.approx(20.7, abs=1.0), (
        f"the land start moved {starts[0] - starts[1]:.2f} deg between the swing extremes; "
        "hung off the piece rather than the rotor it would barely move at all"
    )


def test_a_closed_film_is_drawn_as_zero_not_as_the_threshold() -> None:
    """Where the surfaces have touched there is no film, so the label must say 0.

    The solved film cannot say this on its own. Its domain ends where the gap falls to
    `_MIN_FILM_M` (docs 6.10), so on the OUT arc it reads exactly 0.05 um for 83 of 180 crank
    angles -- which looks like a thin oil film and is really metal contact. The true
    separation is what distinguishes them, and it is what a wear margin is measured on.
    """

    from mochi.film9.animation import _film_label

    # Open: the film value, as before.
    assert _film_label("곡면", 1.23, 1.23) == "곡면 1.23 µm"

    # Closed: zero, with the interference beside it -- NOT the 0.05 threshold.
    closed = _film_label("곡면", 0.05, -0.19)
    assert closed.startswith("곡면 0.00 µm")
    assert "0.05" not in closed
    assert "-0.19" in closed

    # Exactly touching still counts as closed.
    assert _film_label("평면", 0.05, 0.0).startswith("평면 0.00 µm")

    # A cache written before the true gap was carried cannot tell, and must not pretend to.
    assert _film_label("곡면", 0.05, None) == "곡면 0.05 µm"


def test_the_orbit_carries_the_true_separation_per_angle() -> None:
    """The gap the contact model reads has to reach the drawing, not just a cycle minimum."""

    from mochi.film9.dynamics import RotorBushOrbit

    fields = RotorBushOrbit.__dataclass_fields__
    for name in (
        "in_curved_separation_m", "out_curved_separation_m",
        "in_flat_separation_m", "out_flat_separation_m",
    ):
        assert name in fields, f"{name} is needed to tell contact from a 0.05 um film"
