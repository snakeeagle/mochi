"""Planning figures for the R22 bush-clearance case study (2026-11-03).

Two schematic figures that state how the cases will be built, before any case is run:

1. ``docs/figures/r22_bush_offset_geometry.{svg,png}`` -- (a) a bush piece pair in the roller
   hole with the drawing contour and the contour offset inward by the dig depth
   :math:`\\Delta_p` (gaps and offset drawn 10x); (b) the nominal gaps as functions of
   :math:`\\Delta_p` = 0, 10, ..., 100 um.
2. ``docs/figures/r22_case_matrix.{svg,png}`` -- which pressure condition x speed cases exist
   on the rig, which pressures are known, and where the clearance sweep sits.

Numbers come from ``mochi.common.geometry`` (drawing dimensions); nothing here runs the model.
Run: ``PYTHONPATH=src python scripts/make_clearance_plan_figures.py``.
"""

from __future__ import annotations

from math import atan2, pi, sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Circle, FancyBboxPatch, Polygon, Rectangle  # noqa: E402

from mochi.common.geometry import RotaryGeometry, SwingBush  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "docs" / "figures"
KR = "Malgun Gothic"  # labels that mix Hangul and $...$ (Batang drops syllables)
UM = 1.0e6
MM = 1.0e3

GEOM = RotaryGeometry.default()
BUSH = SwingBush()
R_G = GEOM.cutout_radius_m * MM  # roller-hole radius (mm)
HALF_VANE = 0.5 * GEOM.vane_width_m * MM
R_P = BUSH.piece_outer_radius_m * MM
D_F = BUSH.flat_offset_m * MM
SHIFT = BUSH.piece_shift_m * MM
C_C = (R_G - R_P) * 1e3  # um, concentric curved gap
C_F = (D_F + SHIFT - HALF_VANE) * 1e3  # um, flat gap at the reference position
H_C = C_C - SHIFT * 1e3  # um, curved gap at the pole, reference position
PLAY = C_F + H_C  # um, lateral play of one piece between vane and hole wall
DIGS_UM = np.arange(0, 101, 10)


def _style() -> None:
    plt.rcParams["font.family"] = ["Times New Roman", KR]
    plt.rcParams["mathtext.fontset"] = "custom"
    plt.rcParams["mathtext.rm"] = "Times New Roman"
    plt.rcParams["mathtext.it"] = "Times New Roman:italic"
    plt.rcParams["mathtext.bf"] = "Times New Roman:bold:italic"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 12
    plt.rcParams["svg.fonttype"] = "none"


def piece_outline(radius: float, flat: float, fillet: float, centre_x: float, side: float):
    """Closed outline of one piece: circle of ``radius`` cut by a chord ``flat`` from its
    centre, corners rounded by ``fillet``; ``side`` +1 = piece on +x, -1 mirrored."""

    yc = sqrt((radius - fillet) ** 2 - (flat + fillet) ** 2)
    phi_t = atan2(yc, flat + fillet)
    pts = []
    for a in np.linspace(pi, 2 * pi - phi_t, 20):  # lower fillet, flat -> circle
        pts.append((flat + fillet + fillet * np.cos(a), -yc + fillet * np.sin(a)))
    for a in np.linspace(-phi_t, phi_t, 120):  # main arc
        pts.append((radius * np.cos(a), radius * np.sin(a)))
    for a in np.linspace(phi_t, pi, 20):  # upper fillet, circle -> flat
        pts.append((flat + fillet + fillet * np.cos(a), yc + fillet * np.sin(a)))
    xy = np.array(pts)
    xy[:, 0] = side * (xy[:, 0] + centre_x)
    return xy


def drawn_piece(dig_um: float, mag: float, side: float):
    """Piece outline with the gaps and the dig drawn ``mag`` times larger than true."""

    radius = R_G - mag * (C_C + dig_um) * 1e-3
    centre = mag * SHIFT
    flat_x = HALF_VANE + mag * (C_F + dig_um) * 1e-3
    fillet = max(BUSH.fillet_radius_m * MM - mag * dig_um * 1e-3 * 0.2, 0.25)
    return piece_outline(radius, flat_x - centre, fillet, centre, side)


def piece_area_mm2(dig_um: float) -> float:
    """True piece area (mm^2) after the inward offset, fillets included."""

    xy = piece_outline(
        R_P - dig_um * 1e-3,
        D_F + dig_um * 1e-3,
        BUSH.fillet_radius_m * MM - dig_um * 1e-3,
        0.0,
        1.0,
    )
    x, y = xy[:, 0], xy[:, 1]
    return 0.5 * abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1)))


def figure_geometry() -> None:
    mag = 10.0
    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(13.0, 6.2), gridspec_kw={"width_ratios": [1.0, 1.05]}
    )

    # (a) schematic -------------------------------------------------------------------
    ax.add_patch(Circle((0, 0), R_G, fill=False, lw=1.6, color="black"))
    ax.add_patch(Rectangle((-HALF_VANE, -9.6), 2 * HALF_VANE, 19.2, color="0.80", lw=0))
    for side, name in ((1.0, "$B_S$"), (-1.0, "$B_D$")):
        nom = drawn_piece(0.0, mag, side)
        dug = drawn_piece(100.0, mag, side)
        ax.add_patch(Polygon(nom, closed=True, fc="none", ec="black", lw=1.6))
        ax.add_patch(Polygon(dug, closed=True, fc="0.93", ec="black", lw=1.3, ls=(0, (4, 2.5))))
        ax.text(side * 6.0, 0.0, name, ha="center", va="center", fontsize=15)
    ax.plot([0], [0], "k+", ms=10, mew=1.4)
    ax.text(-0.15, -0.55, "$O_h$", ha="right", va="top", fontsize=13)
    ax.text(0.0, 9.9, "베인 (고정)", ha="center", va="bottom", fontsize=12, fontfamily=KR)
    ax.text(5.9, 6.9, "롤러 홀 $R_g$", ha="left", va="bottom", fontsize=12, fontfamily=KR)

    # dig arrows on B_S: curved face moves in by Delta_p, flat face moves out by Delta_p
    y_arrow = -3.2
    x_arc_nom = np.sqrt((R_G - mag * C_C * 1e-3) ** 2 - y_arrow**2) + mag * SHIFT
    x_arc_dug = np.sqrt((R_G - mag * (C_C + 100) * 1e-3) ** 2 - y_arrow**2) + mag * SHIFT
    ax.annotate(
        "",
        xy=(x_arc_dug, y_arrow),
        xytext=(x_arc_nom, y_arrow),
        arrowprops=dict(arrowstyle="->", lw=1.2),
    )
    x_flat_nom = HALF_VANE + mag * C_F * 1e-3
    x_flat_dug = HALF_VANE + mag * (C_F + 100) * 1e-3
    ax.annotate(
        "",
        xy=(x_flat_dug, y_arrow),
        xytext=(x_flat_nom, y_arrow),
        arrowprops=dict(arrowstyle="->", lw=1.2),
    )
    ax.annotate(
        "곡면·평면 모두\n법선 방향 $\\Delta_p$ 안쪽으로",
        xy=(x_arc_dug - 0.1, y_arrow - 0.1),
        xytext=(9.0, -9.3),
        ha="center",
        va="top",
        fontsize=11.5,
        fontfamily=KR,
        arrowprops=dict(arrowstyle="-", lw=0.8, color="0.3"),
    )

    ax.set_xlim(-11.5, 13.5)
    ax.set_ylim(-12.4, 11.6)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.text(
        0.03,
        0.965,
        "(a) 부시 조각의 안쪽 오프셋 (간극·오프셋 10배 과장)",
        fontsize=13,
        fontfamily=KR,
        va="top",
    )
    ax.text(
        -11.3,
        -11.3,
        "실선: 도면 형상 $\\Delta_p = 0$\n점선: $\\Delta_p = 100$ µm",
        ha="left",
        va="top",
        fontsize=11.5,
        fontfamily=KR,
    )

    # (b) nominal gaps vs dig depth ---------------------------------------------------
    d = DIGS_UM.astype(float)
    bx.plot(
        d,
        PLAY + 2 * d,
        "k-",
        marker="o",
        ms=5,
        lw=1.8,
        label=r"옆 방향 유격 $c_f + h_c = R_g - w_v/2 - t_p$",
    )
    bx.plot(
        d,
        C_C + d,
        "k--",
        marker="s",
        ms=5,
        lw=1.4,
        mfc="white",
        label=r"곡면 공칭 간극 $c_c = R_g - R_p$",
    )
    bx.plot(
        d,
        C_F + d,
        "k:",
        marker="^",
        ms=5,
        lw=1.6,
        mfc="white",
        label=r"평면 간극 $c_f$ (기준 위치 shift 20 µm)",
    )
    bx.plot(
        d, PLAY + d, color="0.55", ls="-.", lw=1.4, label=r"참고: 곡면만 또는 평면만 팔 때 유격"
    )
    bx.set_xlabel(r"안쪽으로 판 깊이 $\Delta_p$ (µm)", fontfamily=KR)
    bx.set_ylabel(r"간극 (µm)", fontfamily=KR)
    bx.set_xticks(DIGS_UM)
    bx.set_xlim(-3, 103)
    bx.set_ylim(0, 240)
    bx.grid(True, color="0.88", lw=0.7)
    bx.legend(
        loc="lower left",
        bbox_to_anchor=(0.0, 1.02),
        ncol=1,
        frameon=False,
        fontsize=11,
        prop={"family": KR, "size": 11},
    )
    fig.text(0.52, 0.965, "(b) 판 깊이에 따른 공칭 간극", fontsize=13, fontfamily=KR, va="top")

    fig.tight_layout(rect=(0, 0, 1, 0.93))
    for ext in ("svg", "png"):
        fig.savefig(OUT / f"r22_bush_offset_geometry.{ext}", dpi=200)
    plt.close(fig)


def figure_case_matrix() -> None:
    rpms = [1800, 2700, 3000, 3600, 4800]
    rows = [
        (
            "SEER A",
            {1800, 3000, 3600, 4800},
            "확보",
            "측정 5.73 / 16.06 kgf/cm²G\n= 6.763 / 17.093 kgf/cm²A\n크랭크 쪽 압력 16 G = 17.033 A",
        ),
        (
            "제품압력\n(Pressure condition 2)",
            {2700, 3000, 3600},
            "미확정",
            "후보 (시트 10/23, G):\n6.43 / 28.01 또는 5.73 / 22.92\n크랭크 쪽 값 없음",
        ),
    ]
    sweep_rpm = 3600
    fig, ax = plt.subplots(figsize=(13.0, 5.0))
    ax.set_xlim(0, 13)
    ax.set_ylim(0, 5)
    ax.axis("off")

    x0, w_name, w_cell, w_p = 0.1, 2.3, 1.25, 4.4
    xs = [x0 + w_name + i * w_cell for i in range(len(rpms))]
    xp = xs[-1] + w_cell + 0.1
    y_head = 4.35
    ax.text(
        x0 + 0.05,
        y_head,
        "압력 조건",
        ha="left",
        va="center",
        fontsize=12.5,
        fontfamily=KR,
        weight="bold",
    )
    for x, r in zip(xs, rpms, strict=True):
        ax.text(
            x + w_cell / 2,
            y_head,
            f"{r} rpm",
            ha="center",
            va="center",
            fontsize=12.5,
            weight="bold",
        )
    ax.text(
        xp + 0.05,
        y_head,
        r"$p_\mathrm{suc}$ / $p_\mathrm{dis}$, 크랭크 쪽 $p_\mathrm{rec}$",
        ha="left",
        va="center",
        fontsize=12.5,
        fontfamily=KR,
        weight="bold",
    )
    ax.plot([x0, xp + w_p], [y_head - 0.3, y_head - 0.3], color="black", lw=1.0)

    for i, (name, have, status, ptxt) in enumerate(rows):
        yc = 3.25 - i * 1.75
        ax.text(x0 + 0.05, yc, name, ha="left", va="center", fontsize=12.5, fontfamily=KR)
        for x, r in zip(xs, rpms, strict=True):
            if r not in have:
                ax.text(x + w_cell / 2, yc, "—", ha="center", va="center", color="0.6")
                continue
            ax.add_patch(
                FancyBboxPatch(
                    (x + 0.12, yc - 0.55),
                    w_cell - 0.24,
                    1.1,
                    boxstyle="round,pad=0.02",
                    fc="white",
                    ec="black",
                    lw=1.0,
                )
            )
            ax.text(
                x + w_cell / 2,
                yc + 0.22,
                "영상 있음",
                ha="center",
                va="center",
                fontsize=10.5,
                fontfamily=KR,
            )
            ax.text(
                x + w_cell / 2,
                yc - 0.18,
                "기본 형상\n1 케이스",
                ha="center",
                va="center",
                fontsize=9.5,
                fontfamily=KR,
                linespacing=1.0,
            )
            if r == sweep_rpm:
                ax.add_patch(
                    FancyBboxPatch(
                        (x + 0.06, yc - 0.61),
                        w_cell - 0.12,
                        1.22,
                        boxstyle="round,pad=0.02",
                        fc="none",
                        ec="black",
                        lw=2.4,
                        ls=(0, (3, 2)),
                    )
                )
        ax.text(
            xp + 0.05,
            yc,
            ptxt,
            ha="left",
            va="center",
            fontsize=11,
            fontfamily=KR,
            linespacing=1.25,
        )
        ax.text(
            xp + w_p - 0.05,
            yc + 0.45,
            status,
            ha="right",
            va="center",
            fontsize=11,
            fontfamily=KR,
            weight="bold",
        )
        ax.plot([x0, xp + w_p], [yc - 0.85, yc - 0.85], color="0.75", lw=0.7)

    ax.text(
        x0 + 0.05,
        0.35,
        "굵은 점선 칸 = 간극 스윕: $\\Delta_p$ = 0, 10, …, 100 µm (11 단계) × 2 압력 조건 "
        "(회전수 3600 rpm 은 두 조건 공통이라 제안한 값, 확정 필요)",
        ha="left",
        va="center",
        fontsize=11.5,
        fontfamily=KR,
    )
    fig.tight_layout()
    for ext in ("svg", "png"):
        fig.savefig(OUT / f"r22_case_matrix.{ext}", dpi=200)
    plt.close(fig)


def main() -> None:
    _style()
    OUT.mkdir(parents=True, exist_ok=True)
    figure_geometry()
    figure_case_matrix()
    a0 = piece_area_mm2(0.0)
    print(f"c_c {C_C:.1f} um, c_f(ref) {C_F:.1f} um, h_c(ref) {H_C:.1f} um, play {PLAY:.1f} um")
    for dig in DIGS_UM:
        print(
            f"dig {dig:3d} um: R_p {R_P - dig * 1e-3:.3f} mm, "
            f"t_p {R_P - D_F - 2 * dig * 1e-3:.3f} mm, "
            f"c_c {C_C + dig:.1f}, c_f {C_F + dig:.1f}, play {PLAY + 2 * dig:.1f} um, "
            f"area ratio {piece_area_mm2(float(dig)) / a0:.3f}"
        )


if __name__ == "__main__":
    main()
