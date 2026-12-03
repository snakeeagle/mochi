"""Animated figures for the swing-bush deck (DRAFT_REVIEW_v2 p.7, p.10, p.18).

Three GIFs, each saved with its frame PNGs next to it so a frame can be edited or re-timed
by hand, plus one static plot:

``kinematics/``      one revolution of the prescribed mechanism (slide 7)
``film_domain/``     the two film solution domains per crank angle (slide 10)
``clearance_1800/``  the four bush clearances at 1800 rpm (slide 18)
``results/stage5/clearance_vs_theta_1800rpm.png``  the same four curves, static

Rules (DRAFT_REVIEW_v2 공통): nothing is written inside a frame except the coordinate axes.
Point names, colours and units are given in the slide body. Frame count, step, loop and size
are recorded in ``README.md`` in this folder.

Numbers:

* kinematics -- ``mochi.geometry.prescribed_state`` (O_g on the vane axis, rotor attitude
  from the constraint) and the measured dimensions of slide 6; O_s, O_d at the reference
  shift (O_g +- 20 um).
* film domain -- ``rotor_land_interval`` (land turns with the rotor) intersected with the
  piece face (+-53.05 deg), and ``flat_contact_length_m`` (flat shortened by the vane tip
  round near BDC). Exported to ``results/data/stage5/film_domain.dat``.
* clearances -- read from ``results/data/speed_sweep/prediction_1800rpm.dat`` (written by
  ``scripts/predict_speed_sweep.py 1800``); nothing is recomputed here.

Usage::

    python docs/decks/swing_bush_work/figs/make_deck_gifs.py            # all three
    python docs/decks/swing_bush_work/figs/make_deck_gifs.py kinematics # one of them
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Circle, Polygon  # noqa: E402
from PIL import Image  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "src"))

from mochi.dynamics import rotor_land_interval  # noqa: E402
from mochi.films import flat_contact_length_m, full_flat_contact_length_m  # noqa: E402
from mochi.geometry import (  # noqa: E402
    RotaryGeometry,
    SwingBush,
    bush_piece_outline_mm,
    prescribed_state,
    rotor_contour,
    vane_outline_mm,
)
from mochi.io import physics_fingerprint, point_zone, write_dat  # noqa: E402
from mochi.journal import JOURNAL_RADIUS_M  # noqa: E402

MM = 1e3  # m -> mm
STEP_DEG = 5  # one frame per 5 deg of crank angle
FRAMES = 360 // STEP_DEG  # 72 frames = one revolution
FRAME_MS = 100  # 7.2 s per revolution on screen
DPI = 100

# Colours as on every slide (scripts/make_geometry_deck.py, make_swing_bush_deck.py)
C_O, C_OJ, C_OG, C_OS, C_OD = "#000000", "#2e7d4f", "#c98a1c", "#2b6cb0", "#c05a1a"
TRACK = {"Oj": "#0b2e59", "Og": "#1f5f9f", "Os": "#5b9bd5", "Od": "#9cc3e8"}  # blue family
ROTOR, BUSH, BUSH_EDGE, VANE = "#d9d9d9", "#9db4cc", "#2f4f6f", "#7030a0"
FILM, EOM, GAS_GREY = "#2b6cb0", "#2e7d4f", "#8a9099"

GEOMETRY = RotaryGeometry.default()
PIECE = SwingBush()
SHIFT_MM = PIECE.piece_shift_m * MM
R_P = PIECE.piece_outer_radius_m * MM
D_F = PIECE.flat_offset_m * MM
HALF_ARC = PIECE.half_arc_rad()
FULL_FLAT = full_flat_contact_length_m(PIECE) * MM
N_BETA, N_S = 121, 81


def _style() -> None:
    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "custom"
    plt.rcParams["mathtext.rm"] = "Times New Roman"
    plt.rcParams["mathtext.it"] = "Times New Roman:italic"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 13


def _angles() -> np.ndarray:
    return np.radians(np.arange(FRAMES) * STEP_DEG)


def _save_gif(frames: list[Path], out: Path) -> Path:
    images = [Image.open(p).convert("RGB") for p in frames]
    palette = images[0].quantize(colors=128, method=Image.Quantize.MEDIANCUT)
    images = [im.quantize(palette=palette, dither=Image.Dither.NONE) for im in images]
    images[0].save(out, save_all=True, append_images=images[1:], duration=FRAME_MS, loop=0)
    return out


def _frame_path(folder: Path, k: int) -> Path:
    (folder / "frames").mkdir(parents=True, exist_ok=True)
    return folder / "frames" / f"frame_{k:03d}_theta{k * STEP_DEG:03d}.png"


# ---- 1. kinematics (slide 7) ------------------------------------------------------------------


def _points(theta: float) -> dict[str, np.ndarray]:
    st = prescribed_state(GEOMETRY, theta)
    og = np.array(st.cutout_center_m) * MM
    return {
        "O": np.zeros(2),
        "Oj": np.array(st.rotor_center_m) * MM,
        "Og": og,
        "Os": og + [SHIFT_MM, 0.0],
        "Od": og - [SHIFT_MM, 0.0],
    }


def kinematics() -> Path:
    folder = HERE / "kinematics"
    full = np.radians(np.arange(0.0, 360.5, 1.0))
    tracks = {key: np.array([_points(t)[key] for t in full]) for key in ("Oj", "Og", "Os", "Od")}
    r_cyl = GEOMETRY.cylinder_radius_m * MM
    frames = []
    for k, theta in enumerate(_angles()):
        st = prescribed_state(GEOMETRY, theta)
        pts = _points(theta)
        fig, ax = plt.subplots(figsize=(5.4, 5.4))
        ax.add_patch(Circle((0, 0), r_cyl, fill=False, lw=1.6, ec="#333333"))
        vx, vy = vane_outline_mm(GEOMETRY, st.vane_tip_m[1])
        ax.add_patch(Polygon(np.c_[vx, vy], closed=True, fc=VANE, ec=VANE, alpha=0.85, lw=1.0))
        rotor = np.array(rotor_contour(GEOMETRY, theta).material) * MM
        ax.add_patch(Polygon(rotor, closed=True, fc=ROTOR, ec="#555555", lw=1.0))
        ax.add_patch(Circle(pts["Oj"], JOURNAL_RADIUS_M * MM, fc="#b9c2cc", ec="#555555", lw=1.0))
        for side in (1.0, -1.0):
            bx, by = bush_piece_outline_mm(side * PIECE.piece_shift_m, st.cutout_center_m[1], side)
            ax.add_patch(Polygon(np.c_[bx, by], closed=True, fc=BUSH, ec=BUSH_EDGE, lw=1.0))
        # arm O_j -> O_g (the rotor's attitude), then the trajectories over the whole turn
        ax.plot(*np.c_[pts["Oj"], pts["Og"]], color="#555555", lw=0.8, ls="--")
        ax.plot(*tracks["Oj"].T, color=TRACK["Oj"], lw=1.4)
        ax.plot(*tracks["Og"].T, color=TRACK["Og"], lw=4.0, solid_capstyle="round", alpha=0.6)
        ax.plot(*tracks["Os"].T, color=TRACK["Os"], lw=1.6, ls=(0, (4, 2)))
        ax.plot(*tracks["Od"].T, color=TRACK["Od"], lw=1.6, ls=(0, (1, 2)))
        for key, colour, size in (
            ("O", C_O, 4),
            ("Oj", C_OJ, 6),
            ("Og", C_OG, 6),
            ("Os", C_OS, 4),
            ("Od", C_OD, 4),
        ):
            ax.plot(*pts[key], "o", color=colour, ms=size, zorder=5)
        ax.set_xlim(-42, 42)
        ax.set_ylim(-42, 42)
        ax.set_aspect("equal")
        ax.set_xlabel("$x$ (mm)")
        ax.set_ylabel("$y$ (mm)")
        fig.tight_layout()
        path = _frame_path(folder, k)
        fig.savefig(path, dpi=DPI)
        plt.close(fig)
        frames.append(path)
    rows = np.array(
        [
            [np.degrees(t), *np.concatenate([_points(t)[key] for key in ("Oj", "Og", "Os", "Od")])]
            for t in _angles()
        ]
    )
    write_dat(
        ROOT / "results" / "data" / "stage5" / "kinematics_points.dat",
        [
            "theta_deg",
            "Oj_x_mm",
            "Oj_y_mm",
            "Og_x_mm",
            "Og_y_mm",
            "Os_x_mm",
            "Os_y_mm",
            "Od_x_mm",
            "Od_y_mm",
        ],
        [point_zone("prescribed, 5 deg", list(rows.T))],
        title="Reference points over one revolution (prescribed kinematics, shift 20 um)",
    )
    return _save_gif(frames, folder / "kinematics.gif")


# ---- 2. film solution domains (slide 10) ------------------------------------------------------


def _domain(theta: float) -> dict:
    """Wetted curved arc (world angles, both pieces) and wetted flat stretch, kinematic."""

    st = prescribed_state(GEOMETRY, theta)
    out = {
        "groove_y": st.cutout_center_m[1] * MM,
        "L_f": flat_contact_length_m(GEOMETRY, theta, PIECE) * MM,
    }
    for side, name, centre in ((1.0, "in", 0.0), (-1.0, "out", np.pi)):
        land = rotor_land_interval(st.rotor_orientation_rad, side)
        lo = max(land[0], centre - HALF_ARC)
        hi = min(land[1], centre + HALF_ARC)
        out[name] = (lo, hi)
        # piece-local, mouth-positive (as in results/data/cavitation/*.dat)
        a, b = side * np.degrees(lo - centre), side * np.degrees(hi - centre)
        out[name + "_mouthpos"] = (min(a, b), max(a, b))
    return out


def film_domain() -> Path:
    folder = HERE / "film_domain"
    thetas = _angles()
    doms = [_domain(t) for t in thetas]
    deg = np.degrees(thetas)
    flat_len = np.array([d["L_f"] for d in doms])
    width = {n: np.array([np.degrees(d[n][1] - d[n][0]) for d in doms]) for n in ("in", "out")}
    frames = []
    for k, (theta, dom) in enumerate(zip(thetas, doms, strict=True)):
        st = prescribed_state(GEOMETRY, theta)
        og = np.array(st.cutout_center_m) * MM
        fig = plt.figure(figsize=(5.4, 6.6))
        ax = fig.add_axes([0.15, 0.42, 0.80, 0.55])
        rotor = np.array(rotor_contour(GEOMETRY, theta).material) * MM - og
        ax.add_patch(Polygon(rotor, closed=True, fc=ROTOR, ec="#555555", lw=1.0))
        vx, vy = vane_outline_mm(GEOMETRY, st.vane_tip_m[1])
        ax.add_patch(
            Polygon(
                np.c_[vx, np.asarray(vy) - og[1]], closed=True, fc=VANE, ec=VANE, alpha=0.35, lw=1.0
            )
        )
        for side, name in ((1.0, "in"), (-1.0, "out")):
            bx, by = bush_piece_outline_mm(side * PIECE.piece_shift_m, 0.0, side)
            ax.add_patch(
                Polygon(np.c_[bx, by], closed=True, fc=BUSH, ec=BUSH_EDGE, lw=0.8, alpha=0.8)
            )
            cx = side * SHIFT_MM
            centre = 0.0 if side > 0 else np.pi
            # curved face: grey where it meets gas, blue + nodes over the wetted land
            face = np.linspace(centre - HALF_ARC, centre + HALF_ARC, 200)
            ax.plot(
                cx + R_P * np.cos(face), R_P * np.sin(face), color=GAS_GREY, lw=1.2, ls=(0, (3, 2))
            )
            lo, hi = dom[name]
            arc = np.linspace(lo, hi, N_BETA)
            ax.plot(cx + R_P * np.cos(arc), R_P * np.sin(arc), color=FILM, lw=3.2)
            ax.plot(cx + R_P * np.cos(arc[::6]), R_P * np.sin(arc[::6]), "o", color=FILM, ms=2.6)
            # flat: dry overhang at the low (recess) end, wetted stretch above it
            fx = cx + side * D_F
            bottom = -0.5 * FULL_FLAT
            dry_top = bottom + (FULL_FLAT - dom["L_f"])
            ax.plot([fx, fx], [bottom, dry_top], color=GAS_GREY, lw=1.2, ls=(0, (3, 2)))
            s = np.linspace(dry_top, 0.5 * FULL_FLAT, N_S)
            ax.plot([fx, fx], [dry_top, 0.5 * FULL_FLAT], color=EOM, lw=3.2)
            ax.plot(np.full(s[::4].size, fx), s[::4], "o", color=EOM, ms=2.6)
        ax.plot(0, 0, "o", color=C_OG, ms=5, zorder=5)
        ax.set_xlim(-10.5, 10.5)
        ax.set_ylim(-10.5, 10.5)
        ax.set_aspect("equal")
        ax.set_xlabel("$x - x_{O_g}$ (mm)")
        ax.set_ylabel("$y - y_{O_g}$ (mm)")
        # two crank-angle strips: the domain sizes over the revolution, a marker at this frame
        a1 = fig.add_axes([0.15, 0.225, 0.80, 0.10])
        a1.plot(deg, flat_len, color=EOM, lw=1.6)
        a1.plot(deg[k], flat_len[k], "o", color=EOM, ms=6)
        a1.set_xlim(0, 360)
        a1.set_xticks(range(0, 361, 90))
        a1.set_xticklabels([])
        a1.set_ylabel("$L_f$ (mm)")
        a2 = fig.add_axes([0.15, 0.08, 0.80, 0.10])
        a2.plot(deg, width["in"], color=FILM, lw=1.6)
        a2.plot(deg, width["out"], color=FILM, lw=1.2, ls="--")
        a2.plot(deg[k], width["in"][k], "o", color=FILM, ms=6)
        a2.plot(deg[k], width["out"][k], "s", color=FILM, ms=5, mfc="white")
        a2.set_xlim(0, 360)
        a2.set_xticks(range(0, 361, 90))
        a2.set_xlabel(r"$\theta$ (deg)")
        a2.set_ylabel(r"$\Delta\beta_w$ (deg)")
        path = _frame_path(folder, k)
        fig.savefig(path, dpi=DPI)
        plt.close(fig)
        frames.append(path)
    write_dat(
        ROOT / "results" / "data" / "stage5" / "film_domain.dat",
        [
            "theta_deg",
            "flat_wetted_length_mm",
            "in_curved_start_mouthpos_deg",
            "in_curved_end_mouthpos_deg",
            "out_curved_start_mouthpos_deg",
            "out_curved_end_mouthpos_deg",
            "in_curved_width_deg",
            "out_curved_width_deg",
            "groove_y_mm",
        ],
        [
            point_zone(
                "kinematic domain, 5 deg",
                [
                    deg,
                    flat_len,
                    [d["in_mouthpos"][0] for d in doms],
                    [d["in_mouthpos"][1] for d in doms],
                    [d["out_mouthpos"][0] for d in doms],
                    [d["out_mouthpos"][1] for d in doms],
                    width["in"],
                    width["out"],
                    [d["groove_y"] for d in doms],
                ],
            )
        ],
        title="Bush film solution domains: land x piece face (curved), vane flank overlap (flat)",
    )
    return _save_gif(frames, folder / "film_domain.gif")


# ---- 3. clearances at 1800 rpm (slide 18) -----------------------------------------------------


def _read_dat(path: Path) -> tuple[dict[str, np.ndarray], dict[str, str]]:
    names: list[str] = []
    aux: dict[str, str] = {}
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        head = line.strip()
        if head.startswith("VARIABLES"):
            names = [n.strip('"') for n in head.split("=", 1)[1].split()]
        elif head.startswith("DATASETAUXDATA"):
            key, value = head.split(None, 1)[1].split("=", 1)
            aux[key] = value.strip('"')
        elif head and (head[0].isdigit() or head[0] in "-."):
            rows.append([float(x) for x in head.split()])
    data = np.array(rows)
    return {n: data[:, i] for i, n in enumerate(names)}, aux


CLEARANCES = (
    ("out_curved_sep_um", "#c05a1a", "-"),
    ("out_flat_sep_um", "#c05a1a", "--"),
    ("in_curved_sep_um", "#2b6cb0", "-"),
    ("in_flat_sep_um", "#2b6cb0", "--"),
)
SIGMA_UM = 0.53
C_C_UM = 28.5  # curved nominal clearance R_g - R_p


def _clearance_axes(ax, d) -> None:
    for key, colour, ls in CLEARANCES:
        ax.plot(d["theta_deg"], d[key], color=colour, ls=ls, lw=1.6)
    ax.axhline(4 * SIGMA_UM, color="#8a9099", lw=0.8, ls=":")
    ax.axhline(0.0, color="#333333", lw=0.6)
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    # symlog: linear through contact (h <= 0) and the 0-2 um band, logarithmic above, so the
    # TDC spikes (~16 um) stay on the axis without flattening the rest of the cycle
    ax.set_yscale("symlog", linthresh=1.0, linscale=1.5)
    ax.set_ylim(-0.5, 20)
    ax.set_yticks([-0.5, 0, 0.5, 1, 2, 5, 10, 20])
    ax.set_yticklabels(["−0.5", "0", "0.5", "1", "2", "5", "10", "20"])
    ax.set_xlabel(r"$\theta$ (deg)")
    ax.set_ylabel(r"$h_{min}$ ($\mu$m)")


#: deviations from O_g (eccentricity, clearances) drawn this many times larger in the
#: position GIF -- the true values (8-60 um) are invisible against the 16 mm groove
MAGNIFY = 40.0


def _position_axes(ax, d, i, theta_rad) -> None:
    """Groove region at true scale for O_g, deviations of O_s / O_d and the gaps x MAGNIFY."""

    from matplotlib.patches import Wedge

    st = prescribed_state(GEOMETRY, theta_rad)
    og = np.array(st.cutout_center_m) * MM
    k = MAGNIFY
    c_c = C_C_UM * 1e-3
    groove_r = R_P + k * c_c
    # rotor material round the groove (an annulus clipped to the view), turning with the rotor
    phi = np.degrees(st.rotor_orientation_rad)
    ax.add_patch(Wedge(og, groove_r + 6.0, 0, 360, width=6.0, fc=ROTOR, ec="#555555", lw=0.8))
    # vane: real flank at w_v / 2, flat gap shown x k (the piece flat sits at d_f from O_p)
    half = D_F + k * (0.5 * GEOMETRY.vane_width_m * MM - D_F)
    tip = st.vane_tip_m[1] * MM
    ax.add_patch(Polygon([[-half, tip], [half, tip], [half, 60], [-half, 60]], fc=VANE, ec=VANE, alpha=0.55))
    ax.plot(*og, "o", color=C_OG, ms=7, zorder=6)
    for side, name, colour in ((1.0, "in", C_OS), (-1.0, "out", C_OD)):
        ex, ey = d[f"{name}_ecx_um"][i] * 1e-3, d[f"{name}_ecy_um"][i] * 1e-3
        centre = og + k * np.array([ex, ey])
        bx, by = bush_piece_outline_mm(0.0, 0.0, side)
        ax.add_patch(Polygon(np.c_[np.asarray(bx) + centre[0], np.asarray(by) + centre[1]], fc=BUSH, ec=BUSH_EDGE, lw=1.0, zorder=4))
        trail = og + k * np.c_[d[f"{name}_ecx_um"], d[f"{name}_ecy_um"]] * 1e-3
        ax.plot(*trail.T, color=colour, lw=0.8, alpha=0.45, zorder=5)
        ax.plot(*centre, "o", color=colour, ms=6, zorder=7)
    # O_g travels the vane axis (true scale)
    ys = [prescribed_state(GEOMETRY, t).cutout_center_m[1] * MM for t in np.radians(np.arange(0, 361, 5))]
    ax.plot([0, 0], [min(ys), max(ys)], color=C_OG, lw=3, alpha=0.3, zorder=1)
    ax.set_xlim(-14, 14)
    ax.set_ylim(10, 40)
    ax.set_aspect("equal")
    ax.set_xlabel("$x$ (mm)")
    ax.set_ylabel("$y$ (mm)")
    del phi


def clearance_1800() -> Path:
    """Two synchronised GIFs: bush position (O_g with O_s, O_d) and h - theta with a marker."""

    folder = HERE / "clearance_1800"
    d, aux = _read_dat(ROOT / "results" / "data" / "speed_sweep" / "prediction_1800rpm.dat")
    theta_all = d["theta_deg"]
    pos_frames, h_frames = [], []
    for k, theta in enumerate(_angles()):
        i = int(np.argmin(np.abs((theta_all - np.degrees(theta) + 180.0) % 360.0 - 180.0)))
        fig, ax = plt.subplots(figsize=(4.6, 4.9))
        _position_axes(ax, d, i, np.radians(theta_all[i]))
        fig.tight_layout()
        path = _frame_path(folder / "position", k)
        fig.savefig(path, dpi=DPI)
        plt.close(fig)
        pos_frames.append(path)
        fig, a2 = plt.subplots(figsize=(7.9, 3.6))
        _clearance_axes(a2, d)
        a2.axvline(theta_all[i], color="#333333", lw=1.2)
        for key, colour, _ls in CLEARANCES:
            a2.plot(theta_all[i], d[key][i], "o", color=colour, ms=6, mfc="white" if "flat" in key else colour)
        fig.tight_layout()
        path = _frame_path(folder / "h_theta", k)
        fig.savefig(path, dpi=DPI)
        plt.close(fig)
        h_frames.append(path)
    print(f"clearance_1800: source physics {aux.get('physics')}, current {physics_fingerprint()}")
    _save_gif(pos_frames, folder / "position" / "position.gif")
    return _save_gif(h_frames, folder / "h_theta" / "h_theta.gif")


# ---- 4. body symbols, static (slide 7) ---------------------------------------------------------


def bodies() -> Path:
    """Mechanism at theta = 45 deg with every body and point named by a leader from the margin."""

    folder = HERE / "bodies"
    folder.mkdir(parents=True, exist_ok=True)
    theta = np.radians(45.0)
    st = prescribed_state(GEOMETRY, theta)
    pts = _points(theta)
    fig = plt.figure(figsize=(6.2, 5.0))
    ax = fig.add_axes([0.03, 0.05, 0.56, 0.90])
    r_cyl = GEOMETRY.cylinder_radius_m * MM
    ax.add_patch(Circle((0, 0), r_cyl + 4.0, fc="#b8b8b8", ec="#333333", lw=1.0))
    ax.add_patch(Circle((0, 0), r_cyl, fc="white", ec="#333333", lw=1.2))
    vx, vy = vane_outline_mm(GEOMETRY, st.vane_tip_m[1])
    ax.add_patch(Polygon(np.c_[vx, vy], closed=True, fc=VANE, ec=VANE, alpha=0.85))
    rotor = np.array(rotor_contour(GEOMETRY, theta).material) * MM
    ax.add_patch(Polygon(rotor, closed=True, fc=ROTOR, ec="#555555", lw=1.0))
    ax.add_patch(Circle(pts["Oj"], JOURNAL_RADIUS_M * MM, fc="#b9c2cc", ec="#555555", lw=1.0))
    for side in (1.0, -1.0):
        bx, by = bush_piece_outline_mm(side * PIECE.piece_shift_m, st.cutout_center_m[1], side)
        ax.add_patch(Polygon(np.c_[bx, by], closed=True, fc=BUSH, ec=BUSH_EDGE, lw=1.0))
    ax.plot(0, 0, "o", color=C_O, ms=5, zorder=6)
    ax.plot(*pts["Oj"], "o", color=C_OJ, ms=6, zorder=6)
    ax.set_xlim(-43, 43)
    ax.set_ylim(-43, 43)
    ax.set_aspect("equal")
    ax.axis("off")
    # zoom of the groove: O_g, O_s, O_d (offsets x MAGNIFY so the three centres separate)
    az = fig.add_axes([0.62, 0.40, 0.36, 0.45])
    og = pts["Og"]
    az.add_patch(Circle(og, R_P + MAGNIFY * C_C_UM * 1e-3, fc="white", ec="#555555", lw=1.0))
    az.add_patch(Polygon(np.c_[vx, vy], closed=True, fc=VANE, ec=VANE, alpha=0.85))
    for side, colour in ((1.0, C_OS), (-1.0, C_OD)):
        c = og + np.array([side * MAGNIFY * PIECE.piece_shift_m * MM, 0.0])
        bx, by = bush_piece_outline_mm(0.0, 0.0, side)
        az.add_patch(Polygon(np.c_[np.asarray(bx) + c[0], np.asarray(by) + c[1]], fc=BUSH, ec=BUSH_EDGE, lw=1.0))
        az.plot(*c, "o", color=colour, ms=6, zorder=5)
    az.plot(*og, "o", color=C_OG, ms=6, zorder=6)
    az.set_xlim(og[0] - 10, og[0] + 10)
    az.set_ylim(og[1] - 10, og[1] + 10)
    az.set_aspect("equal")
    az.set_xticks([])
    az.set_yticks([])
    for sp in az.spines.values():
        sp.set_edgecolor("#888888")

    def lead(axis, xy, text, xytext, colour="#222222"):
        axis.annotate(
            text,
            xy=xy,
            xycoords="data",
            xytext=xytext,
            textcoords="figure fraction",
            fontsize=12,
            fontfamily="Malgun Gothic",
            color=colour,
            ha="center",
            va="center",
            annotation_clip=False,
            arrowprops={"arrowstyle": "-", "color": "#666666", "lw": 0.8, "shrinkA": 2, "shrinkB": 2},
        )

    lead(ax, (r_cyl * np.cos(np.radians(215)), r_cyl * np.sin(np.radians(215))), "$H$ 하우징", (0.06, 0.08))
    lead(ax, (-20.0, -12.0), "$C$ 로터", (0.10, 0.50))
    lead(ax, (0.0, 34.0), "$F$ 베인", (0.31, 0.97))
    lead(ax, tuple(pts["Oj"] + [6.0, -9.0]), "크랭크핀", (0.40, 0.03))
    lead(ax, (0.0, 0.0), "$O$", (0.20, 0.12), C_O)
    lead(ax, tuple(pts["Oj"]), "$O_j$, $O_b$", (0.60, 0.20), C_OJ)
    lead(az, tuple(og), "$O_g$", (0.80, 0.93), C_OG)
    lead(az, (og[0] + 5.5, og[1] - 4.0), "$B_S$ 흡입측 피스", (0.87, 0.32))
    lead(az, (og[0] - 5.5, og[1] - 4.0), "$B_D$ 토출측 피스", (0.72, 0.26))
    lead(az, (og[0] + MAGNIFY * PIECE.piece_shift_m * MM, og[1]), "$O_s$", (0.955, 0.79), C_OS)
    lead(az, (og[0] - MAGNIFY * PIECE.piece_shift_m * MM, og[1]), "$O_d$", (0.64, 0.79), C_OD)
    out = folder / "bodies_theta045.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


JOBS = {"kinematics": kinematics, "film_domain": film_domain, "clearance_1800": clearance_1800, "bodies": bodies}


def main(argv: list[str]) -> int:
    _style()
    for name in argv or list(JOBS):
        print(f"wrote {JOBS[name]()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
