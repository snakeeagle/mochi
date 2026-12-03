"""Which pressure each region and each bush face sees, over one revolution (GIF).

Redraw of the slide-9 chamber figure (docs/decks/swing_bush_work/figs/make_deck_gifs_v3.py,
job ``chambers``), on the split src (mochi.common), with the user's 2026-11-30 conventions:

* part colours as in the roller free-body diagram: cylinder ring grey, ports dark grey,
  vane olive green, roller light blue, crank pin blue-grey, bushes white;
* one colour per pressure, used both for the gas region and for the bush-face line:
  suction side (흡입부) blue, discharge side (토출부, the compression chamber) red,
  crank side (bush back) = crank-pin colour, because the crank side holds the crank-space pressure;
* legend under the axes, outside the plot.

Suction region: gas from the vane's suction side (+x) clockwise to the roller-cylinder contact at
the crank angle theta; discharge region: from the contact on round to the vane's other side;
crank side: groove space behind the bushes below O_h.

Run:  PYTHONPATH=src python -X utf8 scripts/chamber_pressure_gif.py
Out:  results/chamber_pressure_gif/  (chamber_pressure.gif, frames/, chamber_faces.dat)
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Circle, Patch, Polygon, Wedge  # noqa: E402
from matplotlib.path import Path as MplPath  # noqa: E402
from PIL import Image  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common import frames  # noqa: E402
from mochi.common.geometry import (  # noqa: E402
    RotaryGeometry,
    SwingBush,
    bush_piece_outline_mm,
    discharge_window,
    prescribed_state,
    rotor_contour,
    suction_window,
    vane_outline_mm,
)
from mochi.common.journal import JOURNAL_RADIUS_M  # noqa: E402
from mochi.common.rigid_body import rotor_land_interval  # noqa: E402

OUT = ROOT / "results" / "chamber_pressure_gif"
MM = 1e3
STEP_DEG, FRAME_MS, DPI = 5, 100, 100

GEOMETRY = RotaryGeometry.default()
PIECE = SwingBush()
R_CYL = GEOMETRY.cylinder_radius_m * MM
R_P = PIECE.piece_outer_radius_m * MM
D_F = PIECE.flat_offset_m * MM
WALL = 6.0  # mm of cylinder wall drawn

# parts: sampled from the roller free-body diagram (user's slide)
RING, PORT, VANE, ROLLER, PIN, BUSH, EDGE = "#7f7f7f", "#404040", "#9bbb59", "#c6d9f1", "#b4bbc4", "#ffffff", "#000000"
# pressures: one colour each, region and face line alike
P_SUC, P_DIS, P_REC = "#2f6fd0", "#d9352b", PIN
FACE_LW = 4.0
FACE_FX = [pe.Stroke(linewidth=FACE_LW + 1.6, foreground=EDGE), pe.Normal()]


def _style() -> None:
    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "custom"
    plt.rcParams["mathtext.rm"] = "Times New Roman"
    plt.rcParams["mathtext.it"] = "Times New Roman:italic"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 13


def _rgb(c: str) -> np.ndarray:
    return np.array([int(c[i : i + 2], 16) / 255 for i in (1, 3, 5)])


def draw_cylinder(ax) -> None:
    ax.add_patch(Wedge((0, 0), R_CYL + WALL, 0, 360, width=WALL, fc=RING, ec=EDGE, lw=1.0, zorder=1))
    for win in (suction_window(GEOMETRY), discharge_window(GEOMETRY)):
        # crank-angle sense (clockwise from +y) -> matplotlib degrees (counter-clockwise from +x)
        a0, a1 = 90.0 - np.degrees(win.end_rad), 90.0 - np.degrees(win.start_rad)
        ax.add_patch(Wedge((0, 0), R_CYL + WALL + 0.5, a0, a1, width=WALL + 0.6, fc=PORT, ec=EDGE, lw=0.8, zorder=1.5))
    ax.add_patch(Circle((0, 0), R_CYL, fc="none", ec=EDGE, lw=1.0, zorder=1.6))


def face_segments(st) -> list[tuple[str, np.ndarray, np.ndarray]]:
    """Bush-face pieces and the pressure each sees: curved face below the sealing land (channel)
    and the flat's lower end -> crank side; curved face above the land (chamber-side opening) and
    the flat's upper
    end -> that bush's own side (suction for B_S, discharge for B_D)."""

    og_y = st.cutout_center_m[1] * MM
    half = PIECE.half_arc_rad()
    out = []
    for side, chamber in ((1.0, "suc"), (-1.0, "dis")):
        ctr = frames.face_centre_angle(side, 0.0)  # piece at its datum, phi_k = 0
        lo, hi = rotor_land_interval(st.rotor_orientation_rad, side)
        face = (ctr - half, ctr + half)
        chan = (face[0], max(lo, face[0])) if side > 0 else (min(hi, face[1]), face[1])
        mouth = (min(hi, face[1]), face[1]) if side > 0 else (face[0], max(lo, face[0]))
        cx = side * PIECE.piece_shift_m * MM
        for (a0, a1), who in ((chan, "rec"), (mouth, chamber)):
            if a1 - a0 > 1e-3:
                b = np.linspace(a0, a1, 30)
                out.append((who, cx + R_P * np.cos(b), og_y + R_P * np.sin(b)))
        fx = cx + side * D_F
        out.append(("rec", np.array([fx, fx]), np.array([og_y - 5.97, og_y - 5.2])))
        out.append((chamber, np.array([fx, fx]), np.array([og_y + 5.2, og_y + 5.97])))
    return out


def region_image(st, rotor, vane, outlines, og, theta, x0, x1, y0, y1, n) -> np.ndarray:
    """RGB image of the gas regions on an n x n grid over [x0, x1] x [y0, y1] (mm)."""

    gx, gy = np.meshgrid(np.linspace(x0, x1, n), np.linspace(y0, y1, n))
    xy = np.c_[gx.ravel(), gy.ravel()]
    in_bore = np.hypot(xy[:, 0], xy[:, 1]) < R_CYL
    solid = MplPath(rotor).contains_points(xy) | MplPath(vane).contains_points(xy)
    pieces = np.zeros(len(xy), bool)
    for o in outlines:
        pieces |= MplPath(o).contains_points(xy)
    in_groove = np.hypot(xy[:, 0] - og[0], xy[:, 1] - og[1]) < GEOMETRY.cutout_radius_m * MM + 0.3
    gas = in_bore & ~solid & ~pieces
    ang = np.mod(np.arctan2(xy[:, 0], xy[:, 1]), 2 * np.pi)  # clockwise from +y, as theta
    recess = gas & in_groove & (xy[:, 1] < og[1])
    suction = gas & ~recess & (ang > 0) & (ang < theta % (2 * np.pi)) & ~(in_groove & (xy[:, 0] < 0))
    discharge = gas & ~recess & ~suction
    img = np.ones((len(xy), 3))
    for mask, c in ((suction, P_SUC), (discharge, P_DIS), (recess, P_REC)):
        img[mask] = _rgb(c)
    return img.reshape(n, n, 3)


def frame(theta: float, path: Path) -> list[tuple]:
    st = prescribed_state(GEOMETRY, theta)
    rotor = np.array(rotor_contour(GEOMETRY, theta).material) * MM
    vx, vy = vane_outline_mm(GEOMETRY, st.vane_tip_m[1])
    og = np.array(st.cutout_center_m) * MM
    outlines = []
    for side in (1.0, -1.0):
        bx, by = bush_piece_outline_mm(side * PIECE.piece_shift_m, st.cutout_center_m[1], side)
        outlines.append(np.c_[bx, by])
    vane = np.c_[vx, vy]
    zx, zy = (og[0] - 11, og[0] + 11), (og[1] - 11, og[1] + 11)
    imgs = {
        False: (region_image(st, rotor, vane, outlines, og, theta, -41, 41, -41, 41, 600), (-41, 41, -41, 41)),
        True: (region_image(st, rotor, vane, outlines, og, theta, *zx, *zy, 600), (*zx, *zy)),
    }
    faces = face_segments(st)
    colour = {"suc": P_SUC, "dis": P_DIS, "rec": P_REC}

    fig = plt.figure(figsize=(8.0, 4.75))
    ax = fig.add_axes([0.08, 0.25, 0.50, 0.72])
    az = fig.add_axes([0.62, 0.25, 0.36, 0.72])
    for axis, zoom in ((ax, False), (az, True)):
        img, ext = imgs[zoom]
        axis.imshow(img, extent=ext, origin="lower", zorder=0, interpolation="nearest")
        draw_cylinder(axis)
        axis.add_patch(Polygon(rotor, closed=True, fc=ROLLER, ec=EDGE, lw=0.9, zorder=3))
        axis.add_patch(Circle(np.array(st.rotor_center_m) * MM, JOURNAL_RADIUS_M * MM, fc=PIN, ec=EDGE, lw=0.9, zorder=4))
        for o in outlines:
            axis.add_patch(Polygon(o, closed=True, fc=BUSH, ec=EDGE, lw=0.9, zorder=5))
        axis.add_patch(Polygon(vane, closed=True, fc=VANE, ec=EDGE, lw=1.0, zorder=6))
        if zoom:
            for who, x, y in faces:
                axis.plot(x, y, color=colour[who], lw=FACE_LW, solid_capstyle="butt", zorder=6.5, path_effects=FACE_FX)
            axis.set_xlim(og[0] - 11, og[0] + 11)
            axis.set_ylim(og[1] - 11, og[1] + 11)
        else:
            axis.add_patch(plt.Rectangle((og[0] - 11, og[1] - 11), 22, 22, fill=False, ec=EDGE, lw=1.0, ls="--", zorder=8))
            axis.set_xlim(-46, 46)
            axis.set_ylim(-46, 46)
        axis.set_aspect("equal")
        axis.set_xlabel("$x$ (mm)")
        axis.set_ylabel("$y$ (mm)")
    handles = [
        Patch(fc=P_SUC, ec=EDGE, lw=0.6, label="흡입부 압력"),
        Patch(fc=P_DIS, ec=EDGE, lw=0.6, label="토출부 압력"),
        Patch(fc=P_REC, ec=EDGE, lw=0.6, label="크랭크 쪽(배면) 압력 = 크랭크 공간"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=12, bbox_to_anchor=(0.5, 0.0))
    fig.text(0.985, 0.975, f"$\\theta$ = {np.degrees(theta):.0f}°", ha="right", va="top", fontsize=13)
    fig.savefig(path, dpi=DPI)
    plt.close(fig)
    return [(np.degrees(theta), who, float(np.degrees(np.arctan2(y[0] - og[1], x[0] - og[0]))), float(np.degrees(np.arctan2(y[-1] - og[1], x[-1] - og[0])))) for who, x, y in faces]


def main() -> int:
    _style()
    (OUT / "frames").mkdir(parents=True, exist_ok=True)
    paths, rows = [], []
    for k, deg in enumerate(range(0, 360, STEP_DEG)):
        p = OUT / "frames" / f"frame_{k:03d}_theta{deg:03d}.png"
        rows += frame(np.radians(deg), p)
        paths.append(p)
    images = [Image.open(p).convert("RGB") for p in paths]
    palette = images[0].quantize(colors=128, method=Image.Quantize.MEDIANCUT)
    images = [im.quantize(palette=palette, dither=Image.Dither.NONE) for im in images]
    images[0].save(OUT / "chamber_pressure.gif", save_all=True, append_images=images[1:], duration=FRAME_MS, loop=0)
    code = {"suc": 1, "dis": 2, "rec": 3}
    with open(OUT / "chamber_faces.dat", "w", encoding="utf-8") as fh:
        fh.write('TITLE = "bush-face pressure assignment per crank angle (1 suction, 2 discharge, 3 crank side)"\n')
        fh.write('VARIABLES = "theta_deg" "pressure_code" "start_angle_about_Oh_deg" "end_angle_about_Oh_deg"\n')
        fh.write(f'ZONE T="faces", I={len(rows)}, F=POINT\n')
        for t, who, a0, a1 in rows:
            fh.write(f"{t:8.2f} {code[who]:d} {a0:10.4f} {a1:10.4f}\n")
    print(OUT / "chamber_pressure.gif", len(paths), "frames")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
