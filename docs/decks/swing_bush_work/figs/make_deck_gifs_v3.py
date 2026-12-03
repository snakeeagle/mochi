"""Deck figures for DRAFT_REVIEW_v3 (2026-10-06): slides 7, 9 and 22.

Same rules as make_deck_gifs.py (axes only inside frames, legends in the slide body, GIF +
frame PNGs + this script). New in v3:

* every point has its own colour -- O black, O_j green, O_b pink, O_g gold, O_s blue, O_d orange
  (O_j and O_b were both green before);
* the cylinder is drawn as a wall ring with its suction and discharge ports (old PPT p.2), not a
  single circle, and the vane is drawn **over** the roller and the crank pin;
* micrometre offsets are drawn magnified about their reference point and the magnification is
  stated in the slide: journal e_j x K_J about O_j, bush offsets and gaps x K_B about O_g.

Jobs::

    kin_overall   slide 7, GIF 1: whole mechanism, one revolution
    kin_roller    slide 7, GIF 2: crank pin and roller bore -- O_j vs O_b (e_j x K_J)
    kin_bush      slide 7, GIF 3: groove, bushes, vane -- O_g vs O_s, O_d (x K_B)
    bodies        slide 7, static body-symbol figure (cylinder ring, z-order)
    chambers      slide 9: suction / compression chamber and the recess behind the bushes
    film22        slide 22: bush position (x K_B, no vane overlap, land lines, true vane shape)
                  + h(beta) / h(s) of the four films, read from results/data/cavitation/*.dat

Usage: ``python docs/decks/swing_bush_work/figs/make_deck_gifs_v3.py [job ...]``
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import make_deck_gifs as base  # noqa: E402

ROOT = base.ROOT
sys.path.insert(0, str(ROOT))

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, Polygon, Wedge  # noqa: E402
from matplotlib.path import Path as MplPath  # noqa: E402

from mochi.dynamics import rotor_land_interval  # noqa: E402
from mochi.geometry import (  # noqa: E402
    bush_piece_outline_mm,
    discharge_window,
    prescribed_state,
    rotor_contour,
    suction_window,
    vane_outline_mm,
)
from mochi.io import point_zone, write_dat  # noqa: E402
from mochi.journal import JOURNAL_RADIUS_M  # noqa: E402

GEOMETRY, PIECE, MM = base.GEOMETRY, base.PIECE, base.MM
COL = {"O": "#000000", "Oj": "#2e7d4f", "Ob": "#d81b60", "Og": "#c98a1c", "Os": "#2b6cb0", "Od": "#c05a1a"}
TRACK = {"Oj": "#0b2e59", "Ob": "#3f7fbf", "Og": "#1f5f9f", "Os": "#5b9bd5", "Od": "#9cc3e8"}
CYL, PORT = "#2f6db5", "#c8b98c"  # cylinder wall (old PPT p.2 blue), port openings
ROTOR, BUSH, BUSH_EDGE, VANE, PIN = "#d9d9d9", "#9db4cc", "#2f4f6f", "#7030a0", "#b9c2cc"
R_CYL = GEOMETRY.cylinder_radius_m * MM
WALL = 6.0  # mm of cylinder wall drawn
R_P, D_F, C_C = base.R_P, base.D_F, (GEOMETRY.cutout_radius_m - PIECE.piece_outer_radius_m) * MM
HALF_W = 0.5 * GEOMETRY.vane_width_m * MM
K_B = 40.0  # bush offsets and gaps
K_J = 150.0  # journal eccentricity and clearance
C_J = 0.011  # mm, pin-roller radial clearance (measured, slide 6)


def orbit():
    """Production orbit DOF (mm, rad) at 5 deg: e_jx, e_jy, dphi_r, x_s, y_s, phi_s, x_d, y_d, phi_d."""

    from bench.truth import orbit_frames

    return orbit_frames(5.0)


def draw_cylinder(ax, theta: float) -> None:
    """Wall ring with the two port openings, and the bore."""

    ax.add_patch(Wedge((0, 0), R_CYL + WALL, 0, 360, width=WALL, fc=CYL, ec="#1b3f6e", lw=1.0, zorder=1))
    for win in (suction_window(GEOMETRY), discharge_window(GEOMETRY)):
        # crank-angle sense (clockwise from +y) -> matplotlib degrees (counter-clockwise from +x)
        a0, a1 = 90.0 - np.degrees(win.end_rad), 90.0 - np.degrees(win.start_rad)
        ax.add_patch(Wedge((0, 0), R_CYL + WALL + 0.5, a0, a1, width=WALL + 0.6, fc=PORT, ec="#7a6a3c", lw=0.8, zorder=1.5))
    ax.add_patch(Circle((0, 0), R_CYL, fc="white", ec="#1b3f6e", lw=1.0, zorder=1.6))


def draw_vane(ax, tip_y: float, widen: float = 0.0, dy: float = 0.0, z: float = 6) -> None:
    vx, vy = vane_outline_mm(GEOMETRY, tip_y)
    vx = np.asarray(vx)
    vx = vx + np.sign(vx) * widen * (np.abs(vx) >= HALF_W - 1.6)  # flanks out, root fillets with them
    ax.add_patch(Polygon(np.c_[vx, np.asarray(vy) - dy], closed=True, fc=VANE, ec="#4b1f6e", lw=1.0, zorder=z))


def points_mark(ax, pts: dict, keys, size=6, z=9) -> None:
    # O_j under O_b (they are micrometres apart): O_j a larger disc so its colour stays visible
    for k in keys:
        big = k == "Oj" and "Ob" in keys
        ax.plot(*pts[k], "o", color=COL[k], ms=size * (1.9 if big else 1.0), mec="white", mew=0.6, zorder=z - (0.5 if big else 0))


# ---- slide 7 GIF 1: whole mechanism ---------------------------------------------------------


def kin_overall() -> Path:
    folder = HERE / "v3_kin_overall"
    frames, dof = [], orbit()
    tr = {k: [] for k in ("Oj", "Og")}
    for f in dof:
        st = prescribed_state(GEOMETRY, f.theta)
        tr["Oj"].append(np.array(st.rotor_center_m) * MM)
        tr["Og"].append(np.array(st.cutout_center_m) * MM)
    for k, f in enumerate(dof):
        st = prescribed_state(GEOMETRY, f.theta)
        pin = np.array(st.rotor_center_m) * MM
        fig, ax = plt.subplots(figsize=(4.6, 4.6))
        draw_cylinder(ax, f.theta)
        rotor = np.array(rotor_contour(GEOMETRY, f.theta).material) * MM
        ax.add_patch(Polygon(rotor, closed=True, fc=ROTOR, ec="#555555", lw=0.9, zorder=3))
        ax.add_patch(Circle(pin, JOURNAL_RADIUS_M * MM, fc=PIN, ec="#555555", lw=0.9, zorder=4))
        for side in (1.0, -1.0):
            bx, by = bush_piece_outline_mm(side * PIECE.piece_shift_m, st.cutout_center_m[1], side)
            ax.add_patch(Polygon(np.c_[bx, by], closed=True, fc=BUSH, ec=BUSH_EDGE, lw=0.9, zorder=5))
        draw_vane(ax, st.vane_tip_m[1])  # over the roller and the pin
        ax.plot(*np.array(tr["Oj"]).T, color=TRACK["Oj"], lw=1.3, zorder=7)
        ax.plot(*np.array(tr["Og"]).T, color=TRACK["Og"], lw=3.0, alpha=0.7, zorder=7)
        og = np.array(st.cutout_center_m) * MM
        pts = {"O": np.zeros(2), "Oj": pin, "Ob": pin + f.dof[:2], "Og": og, "Os": og + [0.02, 0], "Od": og - [0.02, 0]}
        points_mark(ax, pts, ("O", "Oj", "Ob", "Og", "Os", "Od"), size=5)
        ax.set_xlim(-46, 46)
        ax.set_ylim(-46, 46)
        ax.set_aspect("equal")
        ax.set_xlabel("$x$ (mm)")
        ax.set_ylabel("$y$ (mm)")
        fig.tight_layout()
        p = base._frame_path(folder, k)
        fig.savefig(p, dpi=base.DPI)
        plt.close(fig)
        frames.append(p)
    return base._save_gif(frames, folder / "kin_overall.gif")


# ---- slide 7 GIF 2: crank pin and roller bore ----------------------------------------------


def kin_roller() -> Path:
    """O_j circles O at e; the roller bore centre O_b sits e_j (um) off O_j -- drawn x K_J with
    the pin-bore clearance x K_J, so the journal gap and its eccentricity are visible."""

    folder = HERE / "v3_kin_roller"
    frames, dof = [], orbit()
    r_j = JOURNAL_RADIUS_M * MM
    ojs = np.array([np.array(prescribed_state(GEOMETRY, f.theta).rotor_center_m) * MM for f in dof])
    obs = ojs + K_J * np.array([f.dof[:2] for f in dof])
    for k, f in enumerate(dof):
        st = prescribed_state(GEOMETRY, f.theta)
        oj, ob = ojs[k], obs[k]
        phi = st.rotor_orientation_rad + f.dof[2]
        fig, ax = plt.subplots(figsize=(4.6, 4.6))
        # roller around the bore (only the near region is in view), bore = pin + clearance x K_J
        ax.add_patch(Circle(ob, r_j + K_J * C_J + 9.0, fc=ROTOR, ec="#555555", lw=0.9, zorder=2))
        ax.add_patch(Circle(ob, r_j + K_J * C_J, fc="white", ec="#555555", lw=0.9, zorder=3))
        ax.add_patch(Circle(oj, r_j, fc=PIN, ec="#555555", lw=0.9, zorder=4))
        # roller attitude: a line from O_b towards the groove
        ax.plot([ob[0], ob[0] + 22 * np.cos(phi)], [ob[1], ob[1] + 22 * np.sin(phi)], color="#555555", lw=1.0, ls="--", zorder=5)
        ax.plot(*ojs.T, color=TRACK["Oj"], lw=1.2, zorder=6)
        ax.plot(*obs.T, color=TRACK["Ob"], lw=1.2, ls=(0, (4, 2)), zorder=6)
        points_mark(ax, {"O": np.zeros(2), "Oj": oj, "Ob": ob}, ("O", "Oj", "Ob"), size=6)
        ax.set_xlim(-24, 24)
        ax.set_ylim(-24, 24)
        ax.set_aspect("equal")
        ax.set_xlabel("$x$ (mm)")
        ax.set_ylabel("$y$ (mm)")
        fig.tight_layout()
        p = base._frame_path(folder, k)
        fig.savefig(p, dpi=base.DPI)
        plt.close(fig)
        frames.append(p)
    write_dat(
        ROOT / "results" / "data" / "stage5" / "journal_eccentricity_1800rpm.dat",
        ["theta_deg", "Oj_x_mm", "Oj_y_mm", "ejx_um", "ejy_um"],
        [point_zone("production orbit 1800 rpm, 5 deg", [np.degrees([f.theta for f in dof]), ojs[:, 0], ojs[:, 1], [f.dof[0] * 1e3 for f in dof], [f.dof[1] * 1e3 for f in dof]])],
        title="Crank pin centre and journal eccentricity (O_b - O_j)",
    )
    return base._save_gif(frames, folder / "kin_roller.gif")


# ---- groove zoom (slide 7 GIF 3 and slide 22 left GIF) -------------------------------------


def groove_zoom(ax, f, *, tracks=None, land_lines=True, ylim=(10.0, 41.0)) -> dict:
    """Groove region: O_g at true scale; bush offsets and every gap x K_B, consistently --
    curved gap = K_B (c_c - e.n), flat gap = K_B (side x_k + d_f - w_v/2) -- so the bushes never
    cross the vane or the groove wall. Vane outline is the real one (tip rounds, root fillets)
    with its flanks moved out by the magnified flat gap; the bore and the wall ring show where
    the vane meets the cylinder. Red arcs: the sealing land, where the groove wall faces a bush."""

    st = prescribed_state(GEOMETRY, f.theta)
    pin = np.array(st.rotor_center_m) * MM
    phi = st.rotor_orientation_rad + f.dof[2]
    og_true = pin + f.dof[:2] + GEOMETRY.cutout_offset_m * MM * np.array([np.cos(phi), np.sin(phi)])
    og = np.array([K_B * og_true[0], og_true[1]])  # x deviation from the vane axis magnified too
    widen = K_B * (HALF_W - D_F) - (HALF_W - D_F)  # flank moves out with the magnified flat gap
    draw_cylinder(ax, f.theta)
    # roller material near the groove: annulus around the groove, opened by the mouth/channel
    # clipped by the real roller outline (moved onto the drawn O_g) so the mouth stays open
    rotor = np.array(rotor_contour(GEOMETRY, f.theta).material) * MM + (og - np.array(st.cutout_center_m) * MM)
    clip = Polygon(rotor, closed=True, transform=ax.transData)
    ring = Wedge(og, R_P + K_B * C_C + 7.0, 0, 360, width=7.0, fc=ROTOR, ec="#555555", lw=0.9, zorder=2)
    ax.add_patch(ring)
    ring.set_clip_path(clip)
    pts = {"Og": og}
    for side, name, xi in ((1.0, "Os", 3), (-1.0, "Od", 6)):
        xk, yk = f.dof[xi], f.dof[xi + 1]
        centre = np.array([K_B * xk, og_true[1] + K_B * (yk - og_true[1])])
        q = np.array(bush_piece_outline_mm(0.0, 0.0, side)).T
        c, s = np.cos(f.dof[xi + 2]), np.sin(f.dof[xi + 2])
        q = q @ np.array([[c, s], [-s, c]]) + centre
        ax.add_patch(Polygon(q, closed=True, fc=BUSH, ec=BUSH_EDGE, lw=1.0, zorder=4))
        pts[name] = centre
        if land_lines:
            lo, hi = rotor_land_interval(phi, side)
            ctr = 0.0 if side > 0 else np.pi
            b = np.linspace(max(lo, ctr - PIECE.half_arc_rad()), min(hi, ctr + PIECE.half_arc_rad()), 80)
            rr = R_P + K_B * C_C
            ax.plot(og[0] + rr * np.cos(b), og[1] + rr * np.sin(b), color="#c0392b", lw=2.2, zorder=4.5)
    draw_vane(ax, st.vane_tip_m[1], widen=widen, z=6)
    if tracks is not None:
        for name in ("Og", "Os", "Od"):
            ax.plot(*np.asarray(tracks[name]).T, color=TRACK[name], lw=1.0, alpha=0.8, zorder=7)
    points_mark(ax, pts, ("Og", "Os", "Od"), size=6)
    ax.set_xlim(-15, 15)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.set_xlabel("$x$ (mm)")
    ax.set_ylabel("$y$ (mm)")
    return pts


def _bush_tracks(dof) -> dict:
    tr = {"Og": [], "Os": [], "Od": []}
    for f in dof:
        fig, ax = plt.subplots()
        p = groove_zoom(ax, f, land_lines=False)
        plt.close(fig)
        for k in tr:
            tr[k].append(p[k])
    return tr


def kin_bush() -> Path:
    folder = HERE / "v3_kin_bush"
    dof = orbit()
    tracks = _bush_tracks(dof)
    frames = []
    for k, f in enumerate(dof):
        fig, ax = plt.subplots(figsize=(4.0, 4.6))
        groove_zoom(ax, f, tracks=tracks)
        fig.tight_layout()
        p = base._frame_path(folder, k)
        fig.savefig(p, dpi=base.DPI)
        plt.close(fig)
        frames.append(p)
    return base._save_gif(frames, folder / "kin_bush.gif")


# ---- slide 7 static body-symbol figure ------------------------------------------------------


def bodies() -> Path:
    from matplotlib import rcParams

    folder = HERE / "bodies"
    folder.mkdir(parents=True, exist_ok=True)
    f = orbit()[9]  # theta = 45 deg
    st = prescribed_state(GEOMETRY, f.theta)
    pin = np.array(st.rotor_center_m) * MM
    fig = plt.figure(figsize=(6.4, 5.0))
    ax = fig.add_axes([0.02, 0.04, 0.58, 0.92])
    draw_cylinder(ax, f.theta)
    rotor = np.array(rotor_contour(GEOMETRY, f.theta).material) * MM
    ax.add_patch(Polygon(rotor, closed=True, fc=ROTOR, ec="#555555", lw=0.9, zorder=3))
    ax.add_patch(Circle(pin, JOURNAL_RADIUS_M * MM, fc=PIN, ec="#555555", lw=0.9, zorder=4))
    for side in (1.0, -1.0):
        bx, by = bush_piece_outline_mm(side * PIECE.piece_shift_m, st.cutout_center_m[1], side)
        ax.add_patch(Polygon(np.c_[bx, by], closed=True, fc=BUSH, ec=BUSH_EDGE, lw=0.9, zorder=5))
    draw_vane(ax, st.vane_tip_m[1])
    points_mark(ax, {"O": np.zeros(2), "Oj": pin}, ("O", "Oj"), size=5)
    ax.set_xlim(-46, 46)
    ax.set_ylim(-46, 46)
    ax.set_aspect("equal")
    ax.axis("off")
    az = fig.add_axes([0.62, 0.38, 0.36, 0.47])
    groove_zoom(az, f, land_lines=False, ylim=(15.5, 35.5))
    az.set_xlim(-10, 10)
    az.set_xticks([])
    az.set_yticks([])
    az.set_xlabel("")
    az.set_ylabel("")
    kw = {"fontsize": 12, "fontfamily": "Malgun Gothic", "color": "#000000", "ha": "center", "va": "center", "annotation_clip": False, "arrowprops": {"arrowstyle": "-", "color": "#555555", "lw": 0.8, "clip_on": False, "zorder": 20}, "zorder": 20}
    th = np.radians(215)
    ax.annotate("$H$ 실린더(하우징)", xy=((R_CYL + 3) * np.cos(th), (R_CYL + 3) * np.sin(th)), xytext=(0.12, 0.05), textcoords="figure fraction", **kw)
    sw = suction_window(GEOMETRY)
    a = sw.centre_rad
    ax.annotate("흡입 포트", xy=((R_CYL + 3) * np.sin(a), (R_CYL + 3) * np.cos(a)), xytext=(0.50, 0.97), textcoords="figure fraction", **kw)
    dw = discharge_window(GEOMETRY)
    a = dw.centre_rad
    ax.annotate("토출 포트", xy=((R_CYL + 3) * np.sin(a), (R_CYL + 3) * np.cos(a)), xytext=(0.10, 0.97), textcoords="figure fraction", **kw)
    ax.annotate("$C$ 롤러", xy=(-20.0, -12.0), xytext=(0.06, 0.55), textcoords="figure fraction", **kw)
    ax.annotate("$F$ 베인", xy=(0.0, 31.0), xytext=(0.31, 0.97), textcoords="figure fraction", **kw)
    ax.annotate("크랭크 핀", xy=tuple(pin + [6.0, -9.0]), xytext=(0.42, 0.03), textcoords="figure fraction", **kw)
    og = np.array([0.0, st.cutout_center_m[1] * MM])
    zp = groove_zoom(plt.figure().add_subplot(), f, land_lines=False)
    plt.close()
    az.annotate("$O_g$", xy=tuple(zp["Og"]), xytext=(0.80, 0.93), textcoords="figure fraction", **kw)
    az.annotate("$O_s$", xy=tuple(zp["Os"]), xytext=(0.96, 0.80), textcoords="figure fraction", **kw)
    az.annotate("$O_d$", xy=tuple(zp["Od"]), xytext=(0.64, 0.88), textcoords="figure fraction", **kw)
    ax.annotate("$O$", xy=(0.0, 0.0), xytext=(0.20, 0.14), textcoords="figure fraction", **kw)
    ax.annotate("$O_j$, $O_b$ (µm 차이)", xy=tuple(pin), xytext=(0.62, 0.12), textcoords="figure fraction", **kw)
    az.annotate("$B_S$ 흡입측 부시", xy=(5.5, og[1] - 4.0), xytext=(0.88, 0.30), textcoords="figure fraction", **kw)
    az.annotate("$B_D$ 토출측 부시", xy=(-5.5, og[1] - 4.0), xytext=(0.70, 0.22), textcoords="figure fraction", **kw)
    del rcParams
    out = folder / "bodies_theta045_v3.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


# ---- slide 9: chambers ------------------------------------------------------------------------

C_SUC, C_COMP, C_REC = "#9cc3e8", "#e8a39c", "#a5d6a7"  # suction / compression / recess fills


def chambers() -> Path:
    """Where the suction and compression chambers and the recess are at each crank angle.

    Suction chamber: gas space from the vane (suction side, +x) clockwise to the roller-cylinder
    contact at the crank angle; compression chamber: from the contact on round to the vane's other
    side. Recess: the groove space behind the bushes below O_g (bush back, 4.0 MPa crank space)."""

    folder = HERE / "v3_chambers"
    frames = []
    n = 360
    xs = np.linspace(-41, 41, n)
    gx, gy = np.meshgrid(xs, xs)
    xy = np.c_[gx.ravel(), gy.ravel()]
    for k, theta in enumerate(base._angles()):
        st = prescribed_state(GEOMETRY, theta)
        rotor = np.array(rotor_contour(GEOMETRY, theta).material) * MM
        vx, vy = vane_outline_mm(GEOMETRY, st.vane_tip_m[1])
        og = np.array(st.cutout_center_m) * MM
        in_bore = np.hypot(xy[:, 0], xy[:, 1]) < R_CYL
        solid = MplPath(rotor).contains_points(xy) | MplPath(np.c_[vx, vy]).contains_points(xy)
        pieces = np.zeros(len(xy), bool)
        for side in (1.0, -1.0):
            bx, by = bush_piece_outline_mm(side * PIECE.piece_shift_m, st.cutout_center_m[1], side)
            pieces |= MplPath(np.c_[bx, by]).contains_points(xy)
        in_groove = np.hypot(xy[:, 0] - og[0], xy[:, 1] - og[1]) < GEOMETRY.cutout_radius_m * MM + 0.3
        gas = in_bore & ~solid & ~pieces
        ang = np.mod(np.arctan2(xy[:, 0], xy[:, 1]), 2 * np.pi)  # clockwise from +y, as theta
        recess = gas & in_groove & (xy[:, 1] < og[1])
        suction = gas & ~recess & (ang > 0) & (ang < theta % (2 * np.pi)) & ~(in_groove & (xy[:, 0] < 0))
        compression = gas & ~recess & ~suction
        img = np.ones((len(xy), 3))
        for mask, c in ((suction, C_SUC), (compression, C_COMP), (recess, C_REC)):
            img[mask] = np.array([int(c[i : i + 2], 16) / 255 for i in (1, 3, 5)])
        fig, (ax, az) = plt.subplots(1, 2, figsize=(8.0, 4.2), gridspec_kw={"width_ratios": [1.0, 0.85]})
        for axis, zoom in ((ax, False), (az, True)):
            axis.imshow(img.reshape(n, n, 3), extent=(-41, 41, -41, 41), origin="lower", zorder=0)
            draw_cylinder(axis, theta)
            axis.patches[-1].set_facecolor("none")  # keep the chamber colours inside the bore
            axis.add_patch(Polygon(rotor, closed=True, fc=ROTOR, ec="#555555", lw=0.9, zorder=3))
            axis.add_patch(Circle(np.array(st.rotor_center_m) * MM, JOURNAL_RADIUS_M * MM, fc=PIN, ec="#555555", lw=0.9, zorder=4))
            for side in (1.0, -1.0):
                bx, by = bush_piece_outline_mm(side * PIECE.piece_shift_m, st.cutout_center_m[1], side)
                axis.add_patch(Polygon(np.c_[bx, by], closed=True, fc=BUSH, ec=BUSH_EDGE, lw=0.9, zorder=5))
            draw_vane(axis, st.vane_tip_m[1])
            if zoom:
                _face_pressures(axis, st, og)
                axis.set_xlim(og[0] - 11, og[0] + 11)
                axis.set_ylim(og[1] - 11, og[1] + 11)
            else:
                axis.add_patch(plt.Rectangle((og[0] - 11, og[1] - 11), 22, 22, fill=False, ec="#000000", lw=1.0, ls="--", zorder=8))
                axis.set_xlim(-46, 46)
                axis.set_ylim(-46, 46)
            axis.set_aspect("equal")
            axis.set_xlabel("$x$ (mm)")
            axis.set_ylabel("$y$ (mm)")
        fig.tight_layout()
        p = base._frame_path(folder, k)
        fig.savefig(p, dpi=base.DPI)
        plt.close(fig)
        frames.append(p)
    return base._save_gif(frames, folder / "chambers.gif")


def _face_pressures(ax, st, og) -> None:
    """Which pressure each bush face sees: the curved face below the sealing land (channel side)
    and the lower end of the flat -> recess (green); the curved face above the land (mouth side)
    -> that bush's own chamber (suction for B_S, compression for B_D)."""

    phi = st.rotor_orientation_rad
    half = PIECE.half_arc_rad()
    for side, chamber in ((1.0, "#3f7fbf"), (-1.0, "#c0392b")):
        ctr = 0.0 if side > 0 else np.pi
        lo, hi = rotor_land_interval(phi, side)
        face = (ctr - half, ctr + half)
        # IN: the low-angle end of the land is the recess channel; OUT is the mirror
        chan = (face[0], max(lo, face[0])) if side > 0 else (min(hi, face[1]), face[1])
        mouth = (min(hi, face[1]), face[1]) if side > 0 else (face[0], max(lo, face[0]))
        cx = side * PIECE.piece_shift_m * MM
        for (a0, a1), colour in ((chan, "#2e7d32"), (mouth, chamber)):
            if a1 - a0 > 1e-3:
                b = np.linspace(a0, a1, 30)
                ax.plot(cx + R_P * np.cos(b), og[1] + R_P * np.sin(b), color=colour, lw=4.0, zorder=6.5, solid_capstyle="butt")
        fx = cx + side * D_F
        ax.plot([fx, fx], [og[1] - 5.97, og[1] - 5.2], color="#2e7d32", lw=4.0, zorder=6.5)  # flat's recess end
        ax.plot([fx, fx], [og[1] + 5.2, og[1] + 5.97], color=chamber, lw=4.0, zorder=6.5)  # flat's chamber end


# ---- slide 22: position + four film profiles ----------------------------------------------


def _read_strand(path: Path, strand: int = 3) -> list[tuple[float, dict]]:
    names, zones, cur = [], [], None
    for line in path.read_text(encoding="utf-8").splitlines():
        h = line.strip()
        if h.startswith("VARIABLES"):
            names = [x.strip('"') for x in h.split("=", 1)[1].split()]
        elif h.startswith("ZONE"):
            sid = int(h.split("STRANDID=")[1].split(",")[0])
            t = float(h.split("SOLUTIONTIME=")[1].split(",")[0])
            cur = [] if sid == strand else None
            if cur is not None:
                zones.append((t, cur))
        elif cur is not None and h and (h[0].isdigit() or h[0] in "-."):
            cur.append([float(v) for v in h.split()])
    return [(t, {n: np.array(rows)[:, i] for i, n in enumerate(names)}) for t, rows in zones]


PROFILES = (
    ("curved_in", "beta_mouthpos_deg", r"$\beta$ (deg, 마우스 쪽 +)", COL["Os"]),
    ("flat_in", "s_mm", r"$s$ (mm, 마우스 쪽 +)", COL["Os"]),
    ("curved_out", "beta_mouthpos_deg", r"$\beta$ (deg, 마우스 쪽 +)", COL["Od"]),
    ("flat_out", "s_mm", r"$s$ (mm, 마우스 쪽 +)", COL["Od"]),
)


def film22() -> list[Path]:
    dof = orbit()
    tracks = _bush_tracks(dof)
    data = {name: _read_strand(ROOT / "results" / "data" / "cavitation" / f"cavitation_{name}.dat") for name, *_ in PROFILES}
    out = []
    folder = HERE / "v3_film22"
    frames = []
    for k, f in enumerate(dof):
        fig, ax = plt.subplots(figsize=(4.2, 4.6))
        groove_zoom(ax, f, tracks=tracks)
        fig.tight_layout()
        p = base._frame_path(folder / "position", k)
        fig.savefig(p, dpi=base.DPI)
        plt.close(fig)
        frames.append(p)
    out.append(base._save_gif(frames, folder / "position" / "position.gif"))
    for name, xcol, xlabel, colour in PROFILES:
        zones = data[name]
        times = np.array([t for t, _ in zones])
        allh = np.concatenate([z["h_gap_um"][z["wetted"] > 0.5] for _, z in zones])
        ylo, yhi = min(-1.0, float(np.percentile(allh, 0.5))), float(np.percentile(allh, 99.5)) * 1.05
        xmin = min(float(z[xcol].min()) for _, z in zones)
        xmax = max(float(z[xcol].max()) for _, z in zones)
        frames = []
        for k, f in enumerate(dof):
            j = int(np.argmin(np.abs((times - np.degrees(f.theta) + 180) % 360 - 180)))
            z = zones[j][1]
            wet = z["wetted"] > 0.5
            fig, ax = plt.subplots(figsize=(4.1, 2.35))
            ax.axhline(0.0, color="#000000", lw=0.6)
            ax.plot(z[xcol][wet], z["h_gap_um"][wet], color=colour, lw=1.6)
            ax.set_xlim(xmin, xmax)
            ax.set_ylim(ylo, yhi)
            ax.set_xlabel(xlabel, fontfamily="Malgun Gothic", fontsize=10)
            ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=10)
            ax.tick_params(labelsize=9)
            fig.tight_layout()
            p = base._frame_path(folder / name, k)
            fig.savefig(p, dpi=base.DPI)
            plt.close(fig)
            frames.append(p)
        out.append(base._save_gif(frames, folder / name / f"{name}.gif"))
    return out


JOBS = {"kin_overall": kin_overall, "kin_roller": kin_roller, "kin_bush": kin_bush, "bodies": bodies, "chambers": chambers, "film22": film22}


def main(argv: list[str]) -> int:
    base._style()
    for name in argv or list(JOBS):
        print(name, JOBS[name]())
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
