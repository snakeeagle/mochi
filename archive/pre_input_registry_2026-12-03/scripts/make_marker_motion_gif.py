"""Where the marks of both methods sit in the camera view over one revolution, as a GIF.

Nominal motion only (``prescribed_state``): the groove centre reciprocates on the vane axis, the
roller centre coincides with the crank pin centre (uniform journal clearance), the bush pieces slide
on the vane without turning and the roller turns about the groove centre.

    PYTHONPATH=src python scripts/make_marker_motion_gif.py --lib <folder holding shapely>

Writes results/marker_layout_v2/<method>/:
  marker_motion.gif       illustration: parts outside the camera view are washed out
  marker_visibility.dat   marks in view per crank angle, per row (1 deg steps)

A mark counts as in view under the same rule as the layout check (``view_region``): the whole mark
inside the window and the image frame, with the margin of VIEW_MARGIN_MM. Position scatter is not
included here, unlike ``check``, which takes the worst position within the tolerance.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import make_marker_order as mo  # noqa: E402

FRAME_STEP_DEG = 4
FRAME_MS = 40
DPI = 120
X_LIMITS = (-14.0, 14.0)
Y_LIMITS = (13.5, 40.0)
GREEN, BLUE, RED, GREY = "#14733a", "#1f4e9c", "#c0261a", "#8c8c8c"
ROWS = (
    ("베인", GREEN, lambda mk: mk.body == "vane"),
    ("부시 평면 (오른쪽)", BLUE, lambda mk: mk.ident.startswith("BR") and mk.surface == "평면"),
    ("부시 평면 (왼쪽)", BLUE, lambda mk: mk.ident.startswith("BL") and mk.surface == "평면"),
    ("부시 곡면 (오른쪽)", BLUE, lambda mk: mk.ident.startswith("BR") and mk.surface == "곡면"),
    ("부시 곡면 (왼쪽)", BLUE, lambda mk: mk.ident.startswith("BL") and mk.surface == "곡면"),
    ("롤러 (오른쪽)", RED, lambda mk: mk.body == "roller" and mk.x_mm > 0),
    ("롤러 (왼쪽)", RED, lambda mk: mk.body == "roller" and mk.x_mm < 0),
)
DAT_COLUMNS = (
    "vane",
    "bush_flat_right",
    "bush_flat_left",
    "bush_arc_right",
    "bush_arc_left",
    "roller_right",
    "roller_left",
    "total",
)
METHOD_TITLE = {
    "method1_profile": ("방식 1", "실측 윤곽을 쓰는 방식"),
    "method2_allow3um": ("방식 2", "마주 보는 마커 쌍으로 재는 방식"),
}


def polygon_path(shape):
    """A filled shapely polygon as a Matplotlib path, holes included."""

    from matplotlib.path import Path as MplPath
    from shapely.geometry.polygon import orient

    shape = orient(shape)
    rings = [shape.exterior, *shape.interiors]
    return MplPath.make_compound_path(*[MplPath(np.array(r.coords), closed=True) for r in rings])


def rotate(points: np.ndarray, angle: float) -> np.ndarray:
    c, s = math.cos(angle), math.sin(angle)
    return np.column_stack(
        (c * points[:, 0] - s * points[:, 1], s * points[:, 0] + c * points[:, 1])
    )


def write_gif(markers, shapes, g, seen, rows_of_mark, title, path: Path) -> None:
    """Parts and marks at every FRAME_STEP_DEG; a text panel beside the plot holds the counts."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, PathPatch
    from matplotlib.patches import Polygon as MplPolygon
    from PIL import Image
    from shapely.geometry import Point, box

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"

    x0, y0, turn = mo.motion(g)
    width_mm, height_mm = X_LIMITS[1] - X_LIMITS[0], Y_LIMITS[1] - Y_LIMITS[0]
    plot_in = 7.6
    panel_in = 3.15
    fig_h = plot_in * height_mm / width_mm + 0.75
    fig = plt.figure(figsize=(plot_in + panel_in + 0.6, fig_h), dpi=DPI)
    total_w = plot_in + panel_in + 0.6
    ax = fig.add_axes(
        (0.6 / total_w, 0.6 / fig_h, plot_in / total_w, plot_in * height_mm / width_mm / fig_h)
    )
    ax.set_xlim(*X_LIMITS)
    ax.set_ylim(*Y_LIMITS)
    ax.set_aspect("equal")
    ax.set_xlabel("$x$ (mm)", fontsize=12)
    ax.set_ylabel("$y$ (mm)", fontsize=12)
    ax.tick_params(labelsize=11)

    # Rotor, then vane and cylinder (the ledge passes over the roller's low channel), then bush.
    rotor_xy = np.array(shapes["rotor"].exterior.coords)
    bore_xy = np.array(shapes["bore"].exterior.coords)
    rotor = MplPolygon(rotor_xy, closed=True, fc="#ece4d4", ec="black", lw=0.8, zorder=1)
    pin = MplPolygon(bore_xy, closed=True, fc="#c9c9c9", ec="black", lw=0.8, zorder=1.1)
    half = mo.RECESS_HALF_WIDTH_MM
    bore_top = bore_xy[:, 1].mean() + math.sqrt((mo.JOURNAL_RADIUS_M * 1e3) ** 2 - half**2)
    groove_y = -math.sqrt((g.cutout_radius_m * 1e3) ** 2 - half**2)
    recess = [np.array([[side * half, groove_y], [side * half, bore_top]]) for side in (1.0, -1.0)]
    recess_lines = [
        ax.plot(*line.T, color="#7a5c00", lw=0.8, ls="--", zorder=1.2)[0] for line in recess
    ]
    wall = box(-60.0, -60.0, 60.0, 60.0).difference(
        Point(0.0, 0.0).buffer(g.cylinder_radius_m * 1e3, quad_segs=256)
    )
    for part in (rotor, pin):
        ax.add_patch(part)
    ax.add_patch(PathPatch(polygon_path(wall), fc="#d8e0e8", ec="black", lw=0.8, zorder=2))
    ax.add_patch(
        PathPatch(polygon_path(shapes["vane"]), fc="#d8e0e8", ec="black", lw=0.8, zorder=2)
    )
    half_vane = 0.5 * g.vane_width_m * 1e3
    y_full = g.cylinder_radius_m * 1e3 - mo.FULL_THICKNESS_DEPTH_MM
    ax.plot([-half_vane, half_vane], [y_full, y_full], color="#37536b", lw=0.8, ls="--", zorder=2.1)
    right_xy = np.array(shapes["right"].exterior.coords)
    left_xy = np.array(shapes["left"].exterior.coords)
    bush_right = MplPolygon(right_xy, closed=True, fc="#f4d9a8", ec="black", lw=0.8, zorder=3)
    bush_left = MplPolygon(left_xy, closed=True, fc="#f4d9a8", ec="black", lw=0.8, zorder=3)
    ax.add_patch(bush_right)
    ax.add_patch(bush_left)

    # Everything outside what the camera sees is washed out; the marks stay on top of it.
    camera = mo.camera_view()
    outside = box(X_LIMITS[0] - 1, Y_LIMITS[0] - 1, X_LIMITS[1] + 1, Y_LIMITS[1] + 1).difference(
        camera
    )
    ax.add_patch(PathPatch(polygon_path(outside), fc="white", ec="none", alpha=0.72, zorder=4))
    ax.plot(*camera.exterior.xy, color="black", lw=1.4, zorder=5)

    circles = []
    colours = {}
    for _label, colour, test in ROWS:
        for mk in markers:
            if test(mk):
                colours[mk.ident] = colour
    for _mk in markers:
        c = Circle((0.0, 0.0), 0.5 * mo.MARK_DIA_MM, zorder=6, lw=0.5)
        ax.add_patch(c)
        circles.append(c)

    # Text panel: not a second plot, only what would otherwise sit on top of the drawing.
    panel_x = (0.6 + plot_in + 0.25) / total_w

    def text(y_in: float, s: str, **kw):
        return fig.text(panel_x, y_in / fig_h, s, va="top", **kw)

    top = fig_h - 0.75
    text(top + 0.45, title[0], fontsize=17, fontweight="bold")
    text(top + 0.12, title[1], fontsize=11)
    angle_text = text(top - 0.35, "", fontsize=19)
    text(top - 0.78, "상사점 0°, 하사점 180°, 시계방향 +", fontsize=10.5)
    text(top - 1.2, "창과 영상 안에 보이는 마커 수", fontsize=12, fontweight="bold")
    count_y = top - 1.55
    count_texts = []
    right_edge = (0.6 + plot_in + 0.25 + panel_in - 0.3) / total_w
    for i, (label, colour, _test) in enumerate(ROWS):
        y = count_y - 0.3 * i
        text(y, label, fontsize=12, color=colour)
        count_texts.append(
            fig.text(right_edge, y / fig_h, "", va="top", ha="right", fontsize=12, color=colour)
        )
    y_sum = count_y - 0.3 * len(ROWS) - 0.05
    text(y_sum, "합계", fontsize=13, fontweight="bold")
    sum_text = fig.text(
        right_edge, y_sum / fig_h, "", va="top", ha="right", fontsize=13, fontweight="bold"
    )
    note = (
        "검은 선 안: 카메라에 보이는 영역\n"
        "색칠한 원: 보이는 마커\n"
        "속이 빈 회색 원: 안 보이는 마커\n"
        "점선: 낮은 부분 경계 (롤러, 베인)\n"
        "\n"
        "기준 운동\n"
        "그루브 중심: 베인 축 위 왕복만\n"
        "크랭크 핀 베어링 간극: 균일\n"
        "부시: 회전 없이 베인을 따라 이동"
    )
    text(y_sum - 0.42, note, fontsize=10.5, linespacing=1.35)

    frames = []
    world_xy = np.stack([np.stack(mo.world(mk, 0.0, 0.0, g, (x0, y0, turn))) for mk in markers])
    row_totals = [np.array([rows_of_mark[i] == r for i in range(len(markers))]) for r in range(7)]
    for deg in range(0, 360, FRAME_STEP_DEG):
        centre = np.array([x0[deg], y0[deg]])
        rotor.set_xy(rotate(rotor_xy, turn[deg]) + centre)
        pin.set_xy(rotate(bore_xy, turn[deg]) + centre)
        for artist, line in zip(recess_lines, recess, strict=True):
            moved = rotate(line, turn[deg]) + centre
            artist.set_data(moved[:, 0], moved[:, 1])
        bush_right.set_xy(right_xy + centre)
        bush_left.set_xy(left_xy + centre)
        for i, (c, mk) in enumerate(zip(circles, markers, strict=True)):
            c.set_center((world_xy[i, 0, deg], world_xy[i, 1, deg]))
            if seen[i, deg]:
                c.set_facecolor(colours[mk.ident])
                c.set_edgecolor(colours[mk.ident])
            else:
                c.set_facecolor("none")
                c.set_edgecolor(GREY)
        angle_text.set_text(rf"$\theta = {deg}°$")
        for r, t in enumerate(count_texts):
            t.set_text(f"{int(seen[row_totals[r], deg].sum())} / {int(row_totals[r].sum())}")
        sum_text.set_text(f"{int(seen[:, deg].sum())} / {len(markers)}")
        fig.canvas.draw()
        rgb = np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
        frames.append(
            Image.fromarray(rgb).quantize(colors=224, method=Image.Quantize.MEDIANCUT, dither=0)
        )
    plt.close(fig)
    frames[0].save(
        path,
        save_all=True,
        append_images=frames[1:],
        duration=FRAME_MS,
        loop=0,
        optimize=True,
    )


def visibility(markers, g) -> np.ndarray:
    """Per mark, per crank angle (1 deg): is the whole mark in view at its nominal position?"""

    from shapely import contains_xy

    view = mo.view_region()
    m = mo.motion(g)
    return np.array([contains_xy(view, *mo.world(mk, 0.0, 0.0, g, m)) for mk in markers])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", help="extra folder holding shapely")
    args = parser.parse_args()
    if args.lib:
        sys.path.append(args.lib)

    g = mo.RotaryGeometry.default()
    b = mo.SwingBush()
    shapes = mo.outlines(g, b)
    for layout in mo.METHODS:
        mo.apply_layout(layout)
        bush, _top = mo.bush_markers(g, b)
        markers = [*bush, *mo.roller_markers(g), *mo.vane_markers(g)]
        seen = visibility(markers, g)
        rows_of_mark = [
            next(r for r, (_label, _colour, test) in enumerate(ROWS) if test(mk)) for mk in markers
        ]
        counts = np.array(
            [
                seen[[i for i, r in enumerate(rows_of_mark) if r == row]].sum(axis=0)
                for row in range(7)
            ]
        )
        columns = [np.arange(360.0), *counts, counts.sum(axis=0)]
        mo.write_dat(
            mo.OUT / "marker_visibility.dat",
            ["theta_deg", *DAT_COLUMNS],
            [mo.point_zone("marks in view, nominal motion", columns)],
            title="Marks in the camera view per crank angle (theta = 0 at top dead centre)",
        )
        write_gif(
            markers,
            shapes,
            g,
            seen,
            rows_of_mark,
            METHOD_TITLE[layout.folder],
            mo.OUT / "marker_motion.gif",
        )
        summary = ", ".join(
            f"{name} {int(c.min())}-{int(c.max())}"
            for name, c in zip(DAT_COLUMNS, [*counts, counts.sum(axis=0)], strict=True)
        )
        print(layout.folder, len(markers), "marks:", summary)


if __name__ == "__main__":
    main()
