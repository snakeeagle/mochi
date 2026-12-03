"""Figures and raw data for the reference-machine (J08/T02) rig.

Producer for ``results/validation/``. Kept apart from ``generate_results.py`` because that
script's manifests describe **this project's** machine; the reference rig is the mirror
machine the bush-film module is validated against (``docs/reference_bush_validation.md``).

Usage::

    python scripts/export_reference_validation.py
"""

from __future__ import annotations

import pathlib
import sys

sys.path.insert(0, "src")

import numpy as np  # noqa: E402

from mochi.film9.io import point_zone, write_dat  # noqa: E402
from mochi.film9.reference import SwingReference  # noqa: E402

FIGURE_DIR = pathlib.Path("results/validation")
DATA_DIR = pathlib.Path("results/data/validation")

#: The gallery's established pair (``generate_results.py``), kept so the reference-rig
#: figures read alongside this machine's. Checked for colour-vision separation rather than
#: assumed: normal dE 29.9 (floor 15), deuteranopia 42.6, protanopia 22.1 (target 8).
SUCTION_COLOUR = "#3d7fc1"
COMPRESSION_COLOUR = "#e8752a"
GUIDE_COLOUR = "#5c6068"


def _style(plt) -> None:
    """Times New Roman with a Hangul fallback, per docs/plotting_conventions.md section 5."""

    # The repository's own choice (generate_results.py::_use_korean_font). Times New Roman
    # cannot carry the Korean labels and Batang loses the Latin glyphs in this matplotlib,
    # so the figure uses the accepted sans alternative of plotting_conventions section 5.
    plt.rcParams["font.family"] = "Malgun Gothic"
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False

    # A string containing ``$...$`` goes to the mathtext parser WHOLE, and no mathtext font
    # set carries Hangul -- the Korean turns into dummy boxes. So every label here is either
    # pure Korean or pure Latin-and-math, never both. Setting ``mathtext.rm`` to Batang does
    # not rescue it; mathtext does not resolve CJK families.


def rig_pressure_trace(reference: SwingReference, samples: int = 721):
    """``(angle_deg, suction, compression)`` in MPa over one revolution.

    The suction chamber sits at the suction pressure the whole revolution -- it is open to
    the port -- while the chamber behind the blade compresses polytropically from suction
    until it reaches the discharge pressure and the valve opens.
    """

    angle = np.linspace(0.0, 360.0, samples)
    suction = np.full_like(angle, reference.suction_pressure_pa)
    compression = np.array(
        [reference.compression_pressure_pa(float(np.radians(a))) for a in angle]
    )
    return angle, suction * 1e-6, compression * 1e-6


def main() -> int:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    _style(plt)
    reference = SwingReference()
    angle, suction, compression = rig_pressure_trace(reference)
    back = reference.discharge_pressure_pa * 1e-6

    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    ax.plot(angle, compression, color=COMPRESSION_COLOUR, linewidth=2.0, label="압축실")
    ax.plot(angle, suction, color=SUCTION_COLOUR, linewidth=2.0, label="흡입실")

    # The bush is immersed in the back pressure, which J08 states equals the discharge
    # pressure; every film pressure in the model is referenced to this line.
    ax.axhline(back, color=GUIDE_COLOUR, linestyle=":", linewidth=1.0)
    # Clear of both the legend (upper left) and the curves: at 150 deg the
    # compression chamber is still far below the back-pressure line.
    ax.text(150, back + 0.05, "배압 = 토출압 (부시 침지압)",
            fontsize=9, color=GUIDE_COLOUR, va="bottom", ha="left")
    ax.text(356, back + 0.05, r"$p_\mathrm{back}$",
            fontsize=9, color=GUIDE_COLOUR, va="bottom", ha="right")

    # Direct labels, placed in the empty band rather than over either curve.
    ax.text(300, 1.50, "압축실", color=COMPRESSION_COLOUR, fontsize=10, ha="center", va="bottom")
    ax.text(300, 0.30, "흡입실", color=SUCTION_COLOUR, fontsize=10, ha="center", va="top")

    ax.set_xlabel(r"crank angle $\theta$ (deg)")
    ax.set_ylabel(r"chamber pressure $p$ (MPa, absolute)")
    ax.set_title("시험기 챔버 압력 — J08 표준 운전점 (1680 rpm)")
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 90))
    ax.set_ylim(0.0, 1.85)
    ax.grid(True, color="#dddddd", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.legend(loc="upper left", frameon=False, fontsize=9)

    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    figure_path = FIGURE_DIR / "rig_chamber_pressure.png"
    fig.tight_layout()
    fig.savefig(figure_path, dpi=160)
    plt.close(fig)
    print(f"wrote {figure_path}")

    # The numbers behind the picture. The two gauge columns are what the film solvers
    # actually receive: every pressure is referenced to the bush's immersion (back)
    # pressure, so the suction pad's boundary is a CONSTANT -1.2 MPa while the discharge
    # pad's relaxes toward zero as its chamber comes up to discharge.
    suction_gauge = suction - back
    compression_gauge = compression - back
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    data_path = write_dat(
        DATA_DIR / "rig_chamber_pressure.dat",
        [
            "theta_deg",
            "p_suction_MPa_abs",
            "p_compression_MPa_abs",
            "p_back_MPa_abs",
            "gauge_suction_pad_MPa",
            "gauge_discharge_pad_MPa",
        ],
        [
            point_zone(
                "rig_chamber_pressure_1680rpm",
                [
                    angle,
                    suction,
                    compression,
                    np.full_like(angle, back),
                    suction_gauge,
                    compression_gauge,
                ],
            )
        ],
        title="Reference rig chamber pressures (J08 standard point)",
    )
    print(f"wrote {data_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
