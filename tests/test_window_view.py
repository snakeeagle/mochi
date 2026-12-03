"""Smoke tests for the vane-fixed observation-window viewer on a tiny synthetic orbit."""

import numpy as np
import pytest

pytest.importorskip("matplotlib")
import matplotlib

matplotlib.use("Agg")

import mochi.film9.animation as wv
from mochi.common.geometry import MM, RotaryGeometry
from mochi.film9.animation import BushOrbitData


def _synthetic(n: int = 4) -> BushOrbitData:
    z = np.zeros(n)
    return BushOrbitData(
        crank=np.linspace(0.5, 6.0, n),
        ejx=z + 1e-6,
        ejy=z + 1e-6,
        rdev=z + 1e-4,
        inx=z + 1e-5,
        iny=z + 0.028,
        inphi=z + 5e-4,
        outx=z - 1e-5,
        outy=z + 0.028,
        outphi=z - 5e-4,
        inc=z + 0.5e-6,
        inf=z + 2e-6,
        outc=z + 20e-6,
        outf=z + 8e-6,
        cj=15e-6,
    )


def test_frame_order_sorts_by_wrapped_angle() -> None:
    data = _synthetic()
    order = wv.frame_order(data)
    deg = np.degrees(data.crank[order]) % 360.0
    assert np.all(np.diff(deg) > 0.0)


def test_frame_at_angle_wraps_around_zero() -> None:
    data = _synthetic()
    assert wv.frame_at_angle(data, 359.0) == wv.frame_at_angle(data, -1.0)
    assert wv.frame_at_angle(data, np.degrees(data.crank[2])) == 2


def test_bush_pieces_sit_at_their_orbit_centres() -> None:
    data = _synthetic()
    parts = wv.frame_parts(RotaryGeometry.default(), data, 0)
    for name, x, y in (("in", data.inx[0], data.iny[0]), ("out", data.outx[0], data.outy[0])):
        poly = parts[name]
        assert abs(poly[:, 1].mean() - y / MM) < 0.5
        assert (poly[:, 0].mean() - x / MM) * (1.0 if name == "in" else -1.0) > 0.0


def test_figure_updates_and_window_can_move() -> None:
    import matplotlib.pyplot as plt

    data = _synthetic()
    fig, (update, state) = wv.build_figure(
        RotaryGeometry.default(), data, wv.ObservationWindow(0.0, 25.0, 6.0)
    )
    for j in range(data.frames):
        update(j)
    state.window = wv.ObservationWindow(5.0, 22.0, 3.0)
    state.marks = True
    update(0)
    plt.close(fig)


def test_png_and_gif_render(tmp_path) -> None:
    geometry = RotaryGeometry.default()
    data = _synthetic()
    window = wv.ObservationWindow(0.0, 25.0, 6.0)
    png = wv.render_png(
        tmp_path / "w.png", geometry=geometry, data=data, window=window, angle_deg=200.0
    )
    gif = wv.render_gif(tmp_path / "w.gif", geometry=geometry, data=data, window=window, fps=5)
    assert png.stat().st_size > 0 and gif.stat().st_size > 0
