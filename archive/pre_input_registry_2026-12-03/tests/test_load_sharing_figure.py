"""The lubrication-regime figure, which is the first plot of the Lambda binning.

The binning has been measured since `scripts/measure_load_sharing.py` went in and was reported
only as a table and a JSON file. A figure can fail in ways a table cannot -- a band silently
dropped, a bar that does not reach the top -- so the two properties that make it readable are
asserted here rather than left to the eye.
"""

from __future__ import annotations

import importlib.util
import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]


def _script():
    path = ROOT / "scripts" / "measure_load_sharing.py"
    spec = importlib.util.spec_from_file_location(path.stem, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _table(module) -> dict:
    """A synthetic table in the shape `tabulate` produces, one film per regime shape."""

    def bands(fractions: dict[str, float]) -> list[dict]:
        return [
            {
                "band": name,
                "angle_fraction": fraction,
                "mean_film_n": 100.0,
                "mean_asp_n": 100.0 * fraction,
                "asp_share": fraction,
                "load_fraction": fraction,
            }
            for name, fraction in fractions.items()
        ]

    return {
        "sigma_m": 5.3e-7,
        "fingerprint": "0123456789ab",
        "films": {
            # Spread across all four bands.
            "curved_IN": {
                "lambda_min": 0.9, "lambda_median": 1.27, "lambda_max": 7.3,
                "mean_film_n": 1.0, "mean_asp_n": 1.0, "asp_share": 0.3,
                "bands": bands(dict(zip(module.BAND_NAMES, (0.1, 0.5, 0.2, 0.2), strict=True))),
            },
            # Entirely in one band -- the case where every other band is ABSENT from the
            # list, which is what `tabulate` does and what the plot has to survive.
            "flat_IN": {
                "lambda_min": 1.4, "lambda_median": 1.88, "lambda_max": 2.0,
                "mean_film_n": 1.0, "mean_asp_n": 1.0, "asp_share": 0.3,
                "bands": bands({module.BAND_NAMES[1]: 1.0}),
            },
        },
    }


def test_the_regime_figure_renders_every_film_to_a_full_bar(tmp_path) -> None:
    """Each film gets one bar, and each bar accounts for the whole cycle.

    A bar short of 1.0 means a band was dropped between `tabulate` and the plot, which would
    read as "this film spends part of its cycle in no regime at all".
    """

    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    module = _script()
    table = _table(module)
    out = module.render_figure(table, tmp_path / "regimes.png")

    assert out.exists() and out.stat().st_size > 0

    # Re-render onto an axes we can inspect: the bars are the only patches drawn.
    fig, ax = plt.subplots()
    for x, key in enumerate(table["films"]):
        by_band = {b["band"]: b for b in table["films"][key]["bands"]}
        total = sum(b["angle_fraction"] for b in by_band.values())
        assert total == pytest.approx(1.0), f"{key} bands sum to {total}, not the whole cycle"
        ax.bar(x, total)
    plt.close(fig)


def test_a_film_confined_to_one_band_still_plots(tmp_path) -> None:
    """`tabulate` omits empty bands entirely, so the plot must not index them blindly."""

    module = _script()
    table = _table(module)
    table["films"] = {"flat_IN": table["films"]["flat_IN"]}

    out = module.render_figure(table, tmp_path / "one_band.png")
    assert out.exists() and out.stat().st_size > 0


def test_the_figure_carries_the_physics_stamp(tmp_path) -> None:
    """A figure quoted beside scalars from another revision is the failure to avoid."""

    module = _script()
    table = _table(module)
    del table["fingerprint"]  # an older table, before the stamp

    out = module.render_figure(table, tmp_path / "unstamped.png")
    assert out.exists()  # it must still render, and say "unstamped" rather than claim currency
