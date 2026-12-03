"""Where V_o, A_o and L_o of the Helmholtz frequency sit in the compressor (2026-11-09).

    PYTHONPATH=src python scripts/plot_helmholtz_elements.py

Two pictures at the crank angle where f_H is lowest (V_o (L_o/A_o) largest, from
``results/oil_pocket/outlet_geometry.dat`` and ``pocket_volume_1um.dat``):

* ``helmholtz_plan.png``: the plan view of ``plot_oil_pocket_shape.py`` (same raster and colours),
  widened to the crank-pin bore, with the outlet channel on the roller faces (11.31 mm wide about
  the rotor-centre -> groove-centre axis, from the groove arc to the bore), the vane ledges inside
  it, the L_o arrow along the channel axis and the A-A section line. ``.dat``: the channel
  outline, the ledge part, the L_o arrow and the A-A line (x, y in mm).
* ``helmholtz_3d.png``: an illustration, not to exact scale: half model cut at the vane centre
  plane x = 0, channel axis drawn straight (the 10 deg roller tilt is left out), dimensions of the
  same crank angle. Shows V_o (cut face), the ledge-core gaps, the full-depth crank-side channel
  beside the ledges and the A-A section (A_o).
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import plot_oil_pocket_shape as shape  # noqa: E402
from oil_pocket_pumping import CHANNEL_W, OUT, RECESS_H, RPM  # noqa: E402
from oil_pocket_volume import FULL_VANE_DEPTH, Pocket  # noqa: E402

from mochi.common.geometry import AxialBands, RotaryGeometry, prescribed_state  # noqa: E402
from mochi.common.journal import JOURNAL_RADIUS_M  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402

COL = dict(shape.COLOURS, channel="#c0392b", gap="#1f4e9c", crank="#f2f2f2")
SECTION_AT = 0.65  # A-A line: fraction of the channel axis from the bore towards the groove arc


def read_dat(path: Path) -> np.ndarray:
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        try:
            rows.append([float(v) for v in line.split()])
        except ValueError:
            continue
    return np.array([r for r in rows if r])


def lowest_fh_state() -> dict:
    o = read_dat(OUT / "outlet_geometry.dat")  # theta, A_o mm2, L_o mm, L/A 1/mm, ...
    v = read_dat(OUT / "pocket_volume_1um.dat")  # theta, V_o cm3, ...
    vo = np.interp(o[:, 0], v[:, 0], v[:, 1], period=360.0)
    i = int(np.argmax(o[:, 3] * vo))
    return {
        "theta_deg": float(o[i, 0]),
        "A_o_mm2": float(o[i, 1]),
        "L_o_mm": float(o[i, 2]),
        "V_o_cm3": float(vo[i]),
    }


def channel(geometry: RotaryGeometry, theta_deg: float) -> dict:
    """Channel outline, axis, A-A line and the ledge part inside it (global frame, mm)."""

    st = prescribed_state(geometry, np.radians(theta_deg))
    rc, gc = np.array(st.rotor_center_m), np.array(st.cutout_center_m)
    lg = float(np.hypot(*(gc - rc)))
    e = (gc - rc) / lg
    n = np.array([e[1], -e[0]])
    r, rj = geometry.cutout_radius_m, JOURNAL_RADIUS_M
    s = np.linspace(-0.5 * CHANNEL_W, 0.5 * CHANNEL_W, 121)
    t_b, t_a = np.sqrt(rj * rj - s * s), lg - np.sqrt(r * r - s * s)

    def pt(t, s_):
        return (rc[:, None] + np.outer(e, t) + np.outer(n, s_)).T * 1e3

    bore, arc = pt(t_b, s), pt(t_a, s)
    outline = np.vstack([bore, arc[::-1], bore[:1]])
    t_mid = t_b[60] + SECTION_AT * (t_a[60] - t_b[60])
    # ledge footprint inside the channel: |x| <= b/2, above the tip, between bore and arc
    half, tip = 0.5 * geometry.vane_width_m, st.vane_tip_m[1]
    xs = np.linspace(-half, half, 81)
    lo = []
    hi = []
    for x in xs:
        # channel axis coordinate of a point (x, y): solve on a fine y grid
        y = np.linspace(tip, gc[1], 2000)
        p = np.stack([np.full_like(y, x), y], axis=1) - rc
        t, ss = p @ e, p @ n
        inside = (np.abs(ss) <= 0.5 * CHANNEL_W) & (
            t >= np.sqrt(np.maximum(rj * rj - ss * ss, 0.0))
        )
        inside &= t <= lg - np.sqrt(np.maximum(r * r - ss * ss, 0.0))
        lo.append(y[inside].min() if inside.any() else np.nan)
        hi.append(y[inside].max() if inside.any() else np.nan)
    ledge = np.vstack([np.c_[xs, lo], np.c_[xs, hi][::-1]]) * 1e3
    ledge = np.vstack([ledge, ledge[:1]])
    return {
        "outline": outline,
        "axis": np.vstack(
            [pt(np.array([t_a[60]]), np.array([0.0])), pt(np.array([t_b[60]]), np.array([0.0]))]
        ),
        "section": np.vstack([pt(np.array([t_mid, t_mid]), np.array([-0.5, 0.5]) * CHANNEL_W)]),
        "ledge": ledge,
        "rotor": rc * 1e3,
        "groove": gc * 1e3,
        "length_axis_mm": float(t_a[60] - t_b[60]) * 1e3,
        "tilt_deg": float(np.degrees(np.arctan2(e[0], e[1]))),
        "lg_mm": lg * 1e3,
        "tip_mm": tip * 1e3,
    }


def plan(plt, geometry, bands, state, ch) -> None:
    from matplotlib.colors import ListedColormap
    from matplotlib.lines import Line2D
    from matplotlib.patches import Circle, Patch, Polygon

    shape.X_LIM, shape.Y_LIM = (-10.0, 10.0), (8.5, 34.0)
    theta = state["theta_deg"]
    w = shape.window(geometry, bands, theta)
    cmap = ListedColormap([shape.COLOURS[k] for k in shape.COLOURS])
    fig, ax = plt.subplots(figsize=(4.6, 3.9), dpi=250)
    x_mm, y_mm = w["x"] * 1e3, w["y"] * 1e3
    ext = (x_mm[0, 0] - 12.5e-3, x_mm[0, -1] + 12.5e-3, y_mm[0, 0] - 12.5e-3, y_mm[-1, 0] + 12.5e-3)
    ax.imshow(
        w["cat"],
        origin="lower",
        extent=ext,
        cmap=cmap,
        vmin=-0.5,
        vmax=7.5,
        interpolation="nearest",
    )
    rc = ch["rotor"]
    ax.add_patch(Circle(rc, JOURNAL_RADIUS_M * 1e3, fc=COL["crank"], ec="k", lw=0.8, zorder=2))
    gx, gy = ch["groove"]
    ax.add_patch(Circle((gx, gy), geometry.cutout_radius_m * 1e3, fill=False, lw=0.8, ec="k"))
    ax.add_patch(
        Polygon(
            ch["outline"],
            closed=True,
            fill=False,
            ec=COL["channel"],
            lw=1.3,
            hatch="////",
            zorder=3,
        )
    )
    ax.add_patch(
        Polygon(
            ch["ledge"][np.all(np.isfinite(ch["ledge"]), axis=1)],
            closed=True,
            fc="#3a3a3a",
            alpha=0.55,
            ec="none",
            zorder=3,
        )
    )
    a = ch["axis"]
    ax.annotate(
        "",
        xy=a[1],
        xytext=a[0],
        zorder=5,
        arrowprops=dict(arrowstyle="<|-|>", color="k", lw=1.1, mutation_scale=8),
    )
    ax.text(a[1, 0] + 0.5, a[1, 1] + 0.55, r"$L_o$", fontsize=13, zorder=6, ha="left", va="center")
    sec = ch["section"]
    ax.plot(sec[:, 0], sec[:, 1], color="k", lw=1.0, ls="-.", zorder=5)
    ax.text(sec[0, 0] - 0.4, sec[0, 1], "A", fontsize=11, ha="right", va="center", zorder=6)
    ax.text(sec[1, 0] + 0.4, sec[1, 1], "A", fontsize=11, ha="left", va="center", zorder=6)
    ax.text(0.0, 20.5, r"$V_o$", fontsize=14, ha="center", va="center", zorder=6)
    ax.set_xlim(*shape.X_LIM)
    ax.set_ylim(*shape.Y_LIM)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$x$ (mm)")
    ax.set_ylabel(r"$y$ (mm)")
    ax.set_title(rf"$\theta$ = {theta:.1f}° ($f_H$ 최소)", fontfamily="Malgun Gothic", fontsize=11)
    kr = {"family": "Malgun Gothic", "size": 11}
    handles = [
        Patch(
            fc=shape.COLOURS["oil_ledge"], label=rf"$V_o$: 오일 공간 ({state['V_o_cm3']:.3f} cm³)"
        ),
        Patch(
            fc="white", ec=COL["channel"], hatch="////", label="출구 유로: 롤러 면 크랭크 쪽 채널"
        ),
        Patch(fc="#3a3a3a", alpha=0.55, label="유로 안 베인 레지 (밑은 틈)"),
        Line2D(
            [],
            [],
            color="k",
            lw=1.1,
            marker=r"$\leftrightarrow$",
            ms=0,
            label=rf"$L_o$: 유로 길이 (등가 {state['L_o_mm']:.1f} mm)",
        ),
        Line2D(
            [],
            [],
            color="k",
            lw=1.0,
            ls="-.",
            label=rf"A–A: 단면 $A_o$ ({state['A_o_mm2']:.1f} mm²)",
        ),
        Patch(fc=COL["crank"], ec="k", lw=0.6, label="크랭크핀 보어 (크랭크 공간)"),
    ]
    ax.legend(
        handles=handles,
        loc="center left",
        bbox_to_anchor=(1.03, 0.5),
        frameon=False,
        prop=kr,
        handlelength=1.6,
        borderaxespad=0.0,
    )
    fig.tight_layout()
    fig.savefig(OUT / "helmholtz_plan.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def illustration(plt, geometry, state, ch) -> None:
    """Upper half of the roller around the groove, seen from above and the bore side.

    The top crank-side channel is open; the oil pocket shows through the see-through vane ledge.
    Drawn back
    to front by hand (no automatic depth sort). The lower half (bottom crank-side channel) is the
    same.
    """

    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    H = geometry.cylinder_height_m * 1e3
    r = geometry.cutout_radius_m * 1e3
    rj = JOURNAL_RADIUS_M * 1e3
    half = 0.5 * geometry.vane_width_m * 1e3
    wc = 0.5 * CHANNEL_W * 1e3
    top = RECESS_H[0] * 1e3  # top crank-side channel depth
    ledge = 2.4
    tip = ch["tip_mm"]
    step = (geometry.cylinder_radius_m - FULL_VANE_DEPTH) * 1e3
    gy = ch["groove"][1]
    yc = gy - ch["lg_mm"]  # bore centre on the straightened channel axis
    yt, xo, zb = 29.0, 10.5, 0.5 * H

    def arc(x):
        return float(gy - np.sqrt(max(r * r - x * x, 0.0)))

    def bore(x):
        return float(yc + np.sqrt(rj * rj - x * x))

    b0, a0 = bore(0.0), arc(0.0)
    ys = b0 + SECTION_AT * (a0 - b0)

    fig = plt.figure(figsize=(5.2, 4.0), dpi=250)
    ax = fig.add_subplot(projection="3d", computed_zorder=False)

    def face(pts, fc, ec="0.35", lw=0.35, alpha=1.0):
        ax.add_collection3d(
            Poly3DCollection(
                [np.asarray(pts, dtype=float)],
                facecolors=fc,
                edgecolors=ec,
                linewidths=lw,
                alpha=alpha,
            )
        )

    def strip(xs, yfun, z0, z1, fc, **k):  # vertical face along a curve y(x)
        face([(x, yfun(x), z0) for x in xs] + [(x, yfun(x), z1) for x in xs[::-1]], fc, **k)

    beige, wall = COL["rotor"], "#d6c194"
    dark, grey = shape.COLOURS["full_vane"], shape.COLOURS["bush"]
    red, oil = COL["channel"], shape.COLOURS["oil_ledge"]
    up = np.linspace(yt, gy, 16)
    circ_r = [(float(np.sqrt(max(r * r - (y - gy) ** 2, 0.0))), y) for y in up]  # top cut -> x = r
    xs_c = np.linspace(-wc, wc, 40)
    xs_v = np.linspace(-half, half, 20)
    # 1. inside the top channel: floor (roller core) and side walls
    face([(x, bore(x), H - top) for x in xs_c] + [(x, arc(x), H - top) for x in xs_c[::-1]], wall)
    for x in (-wc, wc):
        face([(x, bore(x), H - top), (x, arc(x), H - top), (x, arc(x), H), (x, bore(x), H)], wall)
    # 2. oil pocket V_o: its face on the groove arc and its top (under the ledge)
    strip(xs_v, arc, H - top, H - ledge, oil)
    face(
        [(x, arc(x), H - ledge) for x in xs_v]
        + [(half, step, H - ledge), (-half, step, H - ledge)],
        oil,
    )
    # 3. A-A section in the top crank-side channel (A_o): full depth beside the ledge, the gap under
    # it
    for x0, x1 in ((-wc, -half), (half, wc)):
        face([(x0, ys, H - top), (x1, ys, H - top), (x1, ys, H), (x0, ys, H)], red, ec=red)
    face(
        [(-half, ys, H - top), (half, ys, H - top), (half, ys, H - ledge), (-half, ys, H - ledge)],
        red,
        ec=red,
    )
    # 4. ledge in the channel (see-through), its front end at the vane tip
    face(
        [(-half, tip, H - ledge), (half, tip, H - ledge), (half, tip, H), (-half, tip, H)],
        dark,
        alpha=0.55,
    )
    face([(-half, tip, H), (half, tip, H), (half, step, H), (-half, step, H)], dark, alpha=0.3)
    # 5. roller top face both sides, bush pieces, full-thickness vane
    for sgn in (-1.0, 1.0):
        pts = [(sgn * x, bore(x)) for x in np.linspace(wc, xo, 20)] + [(sgn * xo, yt)]
        pts += [(sgn * x, y) for x, y in circ_r]
        pts += [(sgn * x, arc(x)) for x in np.linspace(r - 1e-9, wc, 15)]
        face([(x, y, H) for x, y in pts], beige)
        pts = [(sgn * x, arc(x)) for x in np.linspace(half, r - 1e-9, 15)]
        pts += [(sgn * x, y) for x, y in circ_r[::-1]] + [(sgn * half, yt)]
        face([(x, y, H) for x, y in pts], grey)
    face([(-half, step, H), (half, step, H), (half, yt, H), (-half, yt, H)], dark)
    # 6. front: the crank-pin bore face with the channel exit, and the right end face
    face([(xo, bore(xo), zb), (xo, yt, zb), (xo, yt, H), (xo, bore(xo), H)], wall)
    strip(np.linspace(-xo, -wc, 20), bore, zb, H, wall)
    strip(np.linspace(wc, xo, 20), bore, zb, H, wall)
    strip(xs_c, bore, zb, H - top, wall)
    # 7. flow: pocket -> channel -> bore, and the L_o bar above the roller face
    for x in (-0.5 * (half + wc), 0.5 * (half + wc)):
        ax.quiver(
            x,
            arc(x) + 0.5,
            H - 0.5 * top,
            0,
            -(arc(x) - bore(x)) - 2.5,
            0,
            color=red,
            lw=1.2,
            arrow_length_ratio=0.22,
        )
    zl = H + 1.0
    ax.plot([0, 0], [a0, b0], [zl, zl], color="k", lw=1.1)
    for y in (a0, b0):
        ax.plot([-0.7, 0.7], [y, y], [zl, zl], color="k", lw=0.9)
    tx = dict(ha="center", va="center")
    ax.text(-1.8, 0.5 * (a0 + b0), zl + 0.6, r"$L_o$", fontsize=15, **tx)
    ax.text(0.0, step - 2.0, H - ledge + 0.2, r"$V_o$", fontsize=16, **tx)
    ax.text(wc + 5.5, ys - 1.0, H + 2.5, r"$A_o$ (A–A)", fontsize=14, color=red, **tx)
    ax.plot(
        [wc + 3.2, 0.5 * (half + wc)], [ys - 0.8, ys], [H + 2.0, H - 0.5 * top], color=red, lw=0.7
    )
    kr = dict(fontfamily="Malgun Gothic", fontsize=10.5)
    ax.text(-2.0, b0 - 5.5, zb, "크랭크핀 보어 (크랭크 공간)", ha="center", va="top", **kr)
    ax.text(0.0, yt, H + 1.2, "베인", ha="center", va="bottom", **kr)
    ax.text(7.2, yt, H + 1.2, "부시", ha="center", va="bottom", **kr)
    ax.text(-xo + 2.5, yt - 2.0, H + 1.0, "롤러", ha="center", va="bottom", **kr)
    ax.set_xlim(-xo, xo)
    ax.set_ylim(b0 - 6.0, yt)
    ax.set_zlim(zb, H + 3.0)
    ax.set_box_aspect((2 * xo, yt - b0 + 6.0, H + 3.0 - zb))
    ax.view_init(elev=38, azim=-62)
    ax.set_axis_off()
    fig.savefig(OUT / "helmholtz_3d.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> int:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 12
    geometry = replace(RotaryGeometry.default(), frequency_hz=RPM / 60.0)
    bands = AxialBands(full_vane_depth_m=FULL_VANE_DEPTH)
    state = lowest_fh_state()
    state["V_o_1um_cm3"] = Pocket(geometry).volume(state["theta_deg"])["total"] * 1e6
    ch = channel(geometry, state["theta_deg"])
    plan(plt, geometry, bands, state, ch)
    illustration(plt, geometry, state, ch)
    zones = [
        point_zone(name, [ch[k][:, 0], ch[k][:, 1]])
        for name, k in (
            ("channel_outline", "outline"),
            ("L_o_arrow_axis", "axis"),
            ("A_A_section", "section"),
        )
    ]
    led = ch["ledge"][np.all(np.isfinite(ch["ledge"]), axis=1)]
    zones.append(point_zone("ledge_in_channel", [led[:, 0], led[:, 1]]))
    write_dat(
        OUT / "helmholtz_plan.dat",
        ["x_mm", "y_mm"],
        zones,
        title=f"Helmholtz elements at theta = {state['theta_deg']:.2f} deg (lowest f_H): outlet "
        "channel on the roller faces, L_o arrow (channel axis), A-A section, ledges in the "
        "channel; global frame (cylinder centre origin, vane on +y)",
    )
    info = dict(state, channel_axis_length_mm=ch["length_axis_mm"], channel_tilt_deg=ch["tilt_deg"])
    (OUT / "helmholtz_elements.json").write_text(json.dumps(info, indent=1), encoding="utf-8")
    print(json.dumps(info, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
