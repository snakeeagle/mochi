"""Measured part shapes (bench/pipeline/shapes.py): with the CAD dimensions they give the code's
own clearances (bench/pipeline/gap.py), so the measured-shape clearances share its definitions."""

from __future__ import annotations

import numpy as np

from bench import truth as T
from bench.pipeline import gap as G
from bench.pipeline import shapes as SH


def _cad_shapes() -> SH.Shapes:
    fx = G.FLAT_C - G.SHIFT + SH.VANE_HALF_MM  # centre -> flat (3.992 mm)
    y = np.linspace(-6.0, 6.0, 61)
    rg = T.GEOMETRY.cutout_radius_m * T.MM
    rp = T.PIECE.piece_outer_radius_m * T.MM
    return SH.Shapes(
        "cad",
        {k: {"R": rg, "dx": 0.0, "dy": 0.0} for k in SH.SIDE},
        {
            k: {"R": rp, "flat_y": y, "flat_x": np.full_like(y, fx), "phi": (-0.8, 0.8)}
            for k in SH.SIDE
        },
    )


def test_cad_shapes_give_the_code_gaps():
    sh = _cad_shapes()
    T.select_orbit(T.DEFAULT_RPM)
    for th in (0.3, 2.0, 4.5):
        d = T.model_dof(th)
        a, b = G.gaps(th, d), SH.gaps(th, d, sh)
        for k in ("in_curved_um", "in_flat_um", "out_curved_um", "out_flat_um"):
            assert abs(a[k] - b[k]) < 0.05, (th, k, a[k], b[k])


def test_bush_outline_closed_and_mirrored():
    sh = _cad_shapes()
    ps, pd = SH.bush_outline(sh, "BS"), SH.bush_outline(sh, "BD")
    assert ps[:, 0].min() > 3.9 and pd[:, 0].max() < -3.9
    np.testing.assert_allclose(np.sort(ps[:, 0]), np.sort(-pd[:, 0]))
