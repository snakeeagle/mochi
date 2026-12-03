"""Deck figures for DRAFT_REVIEW_v4 (2026-10-06): slides 7, 10, 11-appendix, 22, 30.

Changes from make_deck_gifs_v3.py:

* point colours that cannot be confused -- O hollow (black ring), O_j green, O_b black, O_g yellow, O_s blue,
  O_d red-orange (O_g gold and O_d orange were too close); suction blue / discharge red as in
  the chamber figure;
* every point's own circle is drawn in the point's colour: O the cylinder bore, O_j the crank pin,
  O_b the roller outline, O_g the groove arc (sealing land), O_s / O_d the bush curved faces;
* the roller zoom (slide 7) and the bush position (slide 22) are drawn at true scale with every
  part -- crank pin, bore, roller, groove, bushes, vane -- instead of magnified rings.

Jobs::

    kin_overall   slide 7, GIF 1: whole mechanism, one revolution (true scale)
    kin_roller    slide 7, GIF 2: crank pin, roller bore and groove, true scale
    kin_bush      slide 7, GIF 3: groove zoom, bush offsets and gaps x K_B (unchanged rule)
    bodies        slide 7, static body-symbol figure
    position22    slide 22, left GIF: bush position on the vane, true scale, crank pin drawn
    hdef          slide 10: how h_c(beta) and h_f(s) are measured (one static figure)
    nodes         appendix: Reynolds grid -- solved span and uncavitated nodes vs crank angle
    orbit9        slide 30: 3 x 3 crank-angle error panels from results/bench/cache/orbit_accuracy.json

Usage: ``python docs/decks/swing_bush_work/figs/make_deck_gifs_v4.py [job ...]``
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import make_deck_gifs as base  # noqa: E402
import make_deck_gifs_v3 as v3  # noqa: E402

ROOT = base.ROOT

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Arc, Circle, FancyArrowPatch, Polygon  # noqa: E402

from mochi.dynamics import rotor_land_interval  # noqa: E402
from mochi.geometry import bush_piece_outline_mm, prescribed_state, rotor_contour  # noqa: E402
from mochi.io import point_zone, write_dat  # noqa: E402
from mochi.journal import JOURNAL_RADIUS_M  # noqa: E402

GEOMETRY, PIECE, MM = base.GEOMETRY, base.PIECE, base.MM
COL = {"O": "#000000", "Oj": "#2e9e44", "Ob": "#000000", "Og": "#f2c500", "Os": "#1f5bd8", "Od": "#e8400c"}
v3.COL.update(COL)  # the v3 helpers (groove zoom, point marks) pick the new palette up
TRACK = v3.TRACK
ROTOR, BUSH, BUSH_EDGE, PIN = v3.ROTOR, v3.BUSH, v3.BUSH_EDGE, v3.PIN
R_P, R_G = v3.R_P, GEOMETRY.cutout_radius_m * MM
R_J = JOURNAL_RADIUS_M * MM
LW_RING = 2.2  # the coloured circles


NEST = {"Oj": 1.9, "Ob": 1.0, "Og": 2.3, "Os": 1.6, "Od": 1.0}  # points micrometres apart: nested discs


def mark(ax, pts: dict, keys, size=6, z=12) -> None:
    for k in keys:
        f = NEST.get(k, 1.0) if (k in ("Oj", "Ob") and {"Oj", "Ob"} <= set(keys)) or (k in ("Og", "Os", "Od") and {"Og", "Os", "Od"} <= set(keys)) else 1.0
        face = "white" if k == "O" else COL[k]  # O hollow: O_b is the black disc (user, 2026-10-06)
        ax.plot(*pts[k], "o", mfc=face, ms=size * f, mec="#000000", mew=1.0 if k == "O" else 0.7, zorder=z - 0.1 * f)


def mechanism(ax, f, *, rings=True, land=True) -> dict:
    """Everything at true scale for one orbit frame; returns the point positions (mm)."""

    st = prescribed_state(GEOMETRY, f.theta)
    pin = np.array(st.rotor_center_m) * MM
    ob = pin + f.dof[:2]
    phi = st.rotor_orientation_rad + f.dof[2]
    og = ob + GEOMETRY.cutout_offset_m * MM * np.array([np.cos(phi), np.sin(phi)])
    v3.draw_cylinder(ax, f.theta)
    rotor = np.array(rotor_contour(GEOMETRY, f.theta).material) * MM + f.dof[:2]
    ax.add_patch(Polygon(rotor, closed=True, fc=ROTOR, ec=COL["Ob"] if rings else "#555555", lw=LW_RING if rings else 0.9, zorder=3))
    ax.add_patch(Circle(ob, R_J + v3.C_J, fc="white", ec="#555555", lw=0.6, zorder=3.2))  # bore
    ax.add_patch(Circle(pin, R_J, fc=PIN, ec=COL["Oj"] if rings else "#555555", lw=LW_RING if rings else 0.9, zorder=4))
    pts = {"O": np.zeros(2), "Oj": pin, "Ob": ob, "Og": og}
    for side, name, xi in ((1.0, "Os", 3), (-1.0, "Od", 6)):
        centre = np.array(f.dof[xi : xi + 2])
        q = np.array(bush_piece_outline_mm(0.0, 0.0, side)).T
        c, s = np.cos(f.dof[xi + 2]), np.sin(f.dof[xi + 2])
        ax.add_patch(Polygon(q @ np.array([[c, s], [-s, c]]) + centre, closed=True, fc=BUSH, ec=BUSH_EDGE, lw=0.9, zorder=5))
        pts[name] = centre
        ctr = 0.0 if side > 0 else np.pi
        half = PIECE.half_arc_rad()
        if land:  # sealing land = the groove arc that faces this bush (centre O_g)
            lo, hi = rotor_land_interval(phi, side)
            b = np.linspace(max(lo, ctr - half), min(hi, ctr + half), 80)
            ax.plot(og[0] + R_G * np.cos(b), og[1] + R_G * np.sin(b), color=COL["Og"], lw=4.2, solid_capstyle="butt", zorder=5.4)
        if rings:  # bush curved face (centre O_s / O_d)
            b = np.linspace(ctr - half, ctr + half, 80) + f.dof[xi + 2]
            ax.plot(centre[0] + R_P * np.cos(b), centre[1] + R_P * np.sin(b), color=COL[name], lw=1.6, zorder=5.6)
    v3.draw_vane(ax, st.vane_tip_m[1], z=6)
    if rings:  # cylinder bore circle (centre O)
        ax.add_patch(Circle((0, 0), v3.R_CYL, fc="none", ec=COL["O"], lw=1.6, ls=(0, (5, 3)), zorder=1.7))
    return pts


def _frames(folder: Path, draw, figsize) -> list[Path]:
    out = []
    for k, f in enumerate(v3.orbit()):
        fig, ax = plt.subplots(figsize=figsize)
        draw(ax, f)
        ax.set_aspect("equal")
        ax.set_xlabel("$x$ (mm)")
        ax.set_ylabel("$y$ (mm)")
        fig.tight_layout()
        p = base._frame_path(folder, k)
        fig.savefig(p, dpi=base.DPI)
        plt.close(fig)
        out.append(p)
    return out


# ---- slide 7 ---------------------------------------------------------------------------------


def kin_overall() -> Path:
    folder = HERE / "v4_kin_overall"
    dof = v3.orbit()
    tr = {"Oj": [], "Og": []}
    for f in dof:
        st = prescribed_state(GEOMETRY, f.theta)
        tr["Oj"].append(np.array(st.rotor_center_m) * MM)
        tr["Og"].append(np.array(st.cutout_center_m) * MM)

    def draw(ax, f):
        pts = mechanism(ax, f)
        ax.plot(*np.array(tr["Oj"]).T, color=TRACK["Oj"], lw=1.0, zorder=7)
        ax.plot(*np.array(tr["Og"]).T, color=TRACK["Og"], lw=2.4, alpha=0.6, zorder=7)
        mark(ax, pts, ("O", "Oj", "Ob", "Og", "Os", "Od"), size=5)
        ax.set_xlim(-46, 46)
        ax.set_ylim(-46, 46)

    return base._save_gif(_frames(folder, draw, (4.6, 4.6)), folder / "kin_overall.gif")


def kin_roller() -> Path:
    """True scale: the journal eccentricity e_j (um) and the 11 um clearance are not visible --
    the slide says so; what the panel shows is which circle each point is the centre of."""

    folder = HERE / "v4_kin_roller"
    dof = v3.orbit()
    ojs = np.array([np.array(prescribed_state(GEOMETRY, f.theta).rotor_center_m) * MM for f in dof])

    def draw(ax, f):
        pts = mechanism(ax, f)
        ax.plot(*ojs.T, color=TRACK["Oj"], lw=1.0, zorder=7)
        mark(ax, pts, ("O", "Oj", "Ob", "Og"), size=6)
        ax.set_xlim(-24, 24)
        ax.set_ylim(-20, 34)

    return base._save_gif(_frames(folder, draw, (4.2, 4.6)), folder / "kin_roller.gif")


def kin_bush() -> Path:
    """Unchanged rule (offsets and gaps x K_B about O_g), new colours, coloured circles."""

    folder = HERE / "v4_kin_bush"
    dof = v3.orbit()
    tracks = v3._bush_tracks(dof)

    def draw(ax, f):
        pts = v3.groove_zoom(ax, f, tracks=tracks, land_lines=False)
        st = prescribed_state(GEOMETRY, f.theta)
        phi = st.rotor_orientation_rad + f.dof[2]
        rr = R_P + v3.K_B * v3.C_C
        for side, name, xi in ((1.0, "Os", 3), (-1.0, "Od", 6)):
            ctr = 0.0 if side > 0 else np.pi
            half = PIECE.half_arc_rad()
            lo, hi = rotor_land_interval(phi, side)
            b = np.linspace(max(lo, ctr - half), min(hi, ctr + half), 80)
            ax.plot(pts["Og"][0] + rr * np.cos(b), pts["Og"][1] + rr * np.sin(b), color=COL["Og"], lw=4.2, solid_capstyle="butt", zorder=4.4)
            b = np.linspace(ctr - half, ctr + half, 80) + f.dof[xi + 2]
            ax.plot(pts[name][0] + R_P * np.cos(b), pts[name][1] + R_P * np.sin(b), color=COL[name], lw=1.6, zorder=4.6)
        for line in ax.lines:
            if line.get_marker() == "o":
                line.remove()
        mark(ax, pts, ("Og", "Os", "Od"), size=6)

    frames = []
    for k, f in enumerate(dof):
        fig, ax = plt.subplots(figsize=(4.0, 4.6))
        draw(ax, f)
        fig.tight_layout()
        p = base._frame_path(folder, k)
        fig.savefig(p, dpi=base.DPI)
        plt.close(fig)
        frames.append(p)
    return base._save_gif(frames, folder / "kin_bush.gif")


def bodies() -> Path:
    """Static figure: true-scale mechanism with the coloured circles, and the labels."""

    folder = HERE / "bodies"
    folder.mkdir(parents=True, exist_ok=True)
    f = v3.orbit()[9]  # theta = 45 deg
    fig, ax = plt.subplots(figsize=(5.2, 5.0))
    fig.subplots_adjust(0.02, 0.02, 0.98, 0.98)
    pts = mechanism(ax, f)
    mark(ax, pts, ("O", "Oj", "Ob", "Og", "Os", "Od"), size=5)
    ax.set_xlim(-46, 46)
    ax.set_ylim(-46, 46)
    ax.set_aspect("equal")
    ax.axis("off")
    kw = {"fontsize": 11, "fontfamily": "Malgun Gothic", "color": "#000000", "ha": "center", "va": "center", "annotation_clip": False, "arrowprops": {"arrowstyle": "-", "color": "#555555", "lw": 0.8, "clip_on": False}, "zorder": 20}
    th = np.radians(215)
    ax.annotate("$H$ 실린더", xy=((v3.R_CYL + 3) * np.cos(th), (v3.R_CYL + 3) * np.sin(th)), xytext=(-44, -46), **kw)
    ax.annotate("$C$ 롤러", xy=(-24.0, -14.0), xytext=(-46, -20), **kw)
    ax.annotate("$F$ 베인", xy=(0.0, 36.0), xytext=(-20, 44), **kw)
    ax.annotate("크랭크 핀", xy=tuple(pts["Oj"] + [6.0, -9.0]), xytext=(22, -46), **kw)
    ax.annotate("$B_S$", xy=tuple(pts["Os"] + [5.0, -3.0]), xytext=(26, 40), **kw)
    ax.annotate("$B_D$", xy=tuple(pts["Od"] + [-5.0, -3.0]), xytext=(-30, 40), **kw)
    out = folder / "bodies_theta045_v4.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


# ---- slide 22 left GIF -----------------------------------------------------------------------


def position22() -> Path:
    folder = HERE / "v4_position22"
    tr = {"Og": []}
    for f in v3.orbit():
        st = prescribed_state(GEOMETRY, f.theta)
        tr["Og"].append(np.array(st.cutout_center_m) * MM)

    def draw(ax, f):
        pts = mechanism(ax, f)
        ax.plot(*np.array(tr["Og"]).T, color=TRACK["Og"], lw=2.0, alpha=0.6, zorder=7)
        mark(ax, pts, ("O", "Oj", "Ob", "Og", "Os", "Od"), size=6)
        ax.set_xlim(-22, 22)
        ax.set_ylim(-8, 41)

    return base._save_gif(_frames(folder, draw, (4.0, 4.4)), folder / "position22.gif")


# ---- slide 10: what h_c(beta) and h_f(s) measure ----------------------------------------------


def hdef() -> Path:
    """Schematic (not to scale): groove arc about O_g, B_S curved face about O_s offset by e,
    flat face against the vane flank tilted by phi_k. Gaps exaggerated."""

    folder = HERE / "hdef"
    folder.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    og = np.array([0.0, 0.0])
    rg, rp = 8.0, 5.9  # exaggerated clearance
    e = np.array([0.45, 0.25])
    os_ = og + e
    tilt = np.radians(4.0)
    # groove (roller material outside the arc)
    b = np.linspace(-np.radians(48), np.radians(48), 200)
    ax.fill(np.r_[rg * np.cos(b), 11.5 * np.cos(b[::-1])], np.r_[rg * np.sin(b), 11.5 * np.sin(b[::-1])], color=ROTOR, zorder=1)
    ax.plot(rg * np.cos(b), rg * np.sin(b), color=COL["Og"], lw=3.0, zorder=3)
    # bush: curved face about O_s, flat face at x = flat (tilted by phi_k about O_s)
    flat_x = 2.6
    bb = np.linspace(-np.radians(46), np.radians(46), 200)
    face = np.c_[os_[0] + rp * np.cos(bb), os_[1] + rp * np.sin(bb)]
    yy = np.linspace(face[-1, 1], face[0, 1], 2)
    c, s = np.cos(tilt), np.sin(tilt)
    flat = np.c_[np.full(2, flat_x), yy - os_[1]] @ np.array([[c, s], [-s, c]]) + [0, os_[1]]
    ax.fill(np.r_[face[:, 0], flat[:, 0]], np.r_[face[:, 1], flat[:, 1]], color=BUSH, ec=BUSH_EDGE, lw=1.0, zorder=2)
    ax.plot(face[:, 0], face[:, 1], color=COL["Os"], lw=2.0, zorder=4)
    # vane flank (fixed) left of the flat
    vane_x = 1.2
    ax.fill([-3.0, vane_x, vane_x, -3.0], [-8, -8, 8, 8], color=v3.VANE, zorder=1)
    for p, k in ((og, "Og"), (os_, "Os")):
        ax.plot(*p, "o", color=COL[k], mec="#000000", ms=7, zorder=6)
    ax.annotate("$O_g$", og, xytext=(-0.2, -1.0), fontsize=12, zorder=7)
    ax.annotate("$O_s$", os_, xytext=(os_[0] + 0.2, os_[1] + 0.5), fontsize=12, zorder=7)
    # h_c at one beta
    beta = np.radians(22)
    pg = og + rg * np.array([np.cos(beta), np.sin(beta)])
    ax.plot([og[0], pg[0]], [og[1], pg[1]], color="#555555", lw=0.8, ls="--", zorder=3)
    d = pg - os_
    pp = os_ + rp * d / np.linalg.norm(d)
    ax.add_patch(FancyArrowPatch(pp, pg, arrowstyle="<->", mutation_scale=9, color="#000000", lw=1.1, zorder=7))
    ax.annotate(r"$h_c(\beta)$", pg, xytext=(pg[0] + 0.5, pg[1] + 0.4), fontsize=13, zorder=7)
    ax.add_patch(Arc(og, 4.0, 4.0, theta1=0, theta2=22, color="#000000", lw=0.9, zorder=7))
    ax.annotate(r"$\beta$", (1.95, 0.35), fontsize=12, zorder=7)
    # h_f at one s
    sp = 2.2
    pf = np.array([flat_x, sp]) @ np.array([[c, s], [-s, c]]) + [0, os_[1]]
    ax.add_patch(FancyArrowPatch((vane_x, pf[1]), pf, arrowstyle="<->", mutation_scale=9, color="#000000", lw=1.1, zorder=7))
    ax.annotate("$h_f(s)$", (vane_x, pf[1]), xytext=(vane_x - 2.7, pf[1] - 1.1), fontsize=13, color="white", zorder=7)
    ax.annotate("", xy=(vane_x - 1.6, 7.2), xytext=(vane_x - 1.6, 4.4), arrowprops={"arrowstyle": "->", "color": "white", "lw": 1.2})
    ax.annotate("$s$", (vane_x - 2.3, 5.6), fontsize=13, color="white")
    ax.annotate(r"$\varphi_k$", (flat_x + 0.15, -5.4), fontsize=12)
    ax.plot([flat_x, flat_x], [-6.5, -3.5], color="#555555", lw=0.8, ls=":")
    ax.annotate("베인 $F$", (-2.8, -7.4), fontsize=11, fontfamily="Malgun Gothic", color="white")
    ax.annotate("부시 $B_S$", (4.2, -1.0), fontsize=11, fontfamily="Malgun Gothic")
    ax.annotate("롤러 홈", (9.0, -6.0), fontsize=11, fontfamily="Malgun Gothic")
    ax.set_xlim(-3.0, 12.0)
    ax.set_ylim(-8.0, 8.0)
    ax.set_aspect("equal")
    ax.axis("off")
    out = folder / "hdef.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return out


# ---- appendix: Reynolds grid use -------------------------------------------------------------


def _zones(path: Path, strand: int = 3):
    lines = path.read_text(encoding="utf-8").splitlines()
    cur, out = None, []
    for line in lines:
        if line.startswith("ZONE"):
            st = int(re.search(r"STRANDID=(\d+)", line).group(1))
            th = float(re.search(r"theta=([\d.]+)deg", line).group(1))
            cur = (st, th, [])
            out.append(cur)
        elif cur is not None and re.match(r"^\s*-?[0-9]", line):
            cur[2].append([float(x) for x in line.split()])
    return [(th, np.array(d)) for st, th, d in out if st == strand]


def nodes() -> list[Path]:
    """Nodes on the Reynolds grid per crank angle: the grid always has 121 / 81 nodes spread over
    the solved span (which changes with theta); the uncavitated count is what carries pressure."""

    folder = ROOT / "results" / "stage5" / "reynolds_grid"
    folder.mkdir(parents=True, exist_ok=True)
    src = ROOT / "results" / "data" / "cavitation"
    rows, zones = {}, []
    for name in ("curved_in", "curved_out", "flat_in", "flat_out"):
        th, n_wet, span, n_live = [], [], [], []
        for t, a in _zones(src / f"cavitation_{name}.dat"):
            w = a[:, 4] > 0.5
            th.append(t)
            n_wet.append(int(w.sum()))
            span.append(float(np.ptp(a[w, 0])))
            n_live.append(int((a[w, 2] > 1e-6).sum()))
        rows[name] = (np.array(th), np.array(n_wet), np.array(span), np.array(n_live))
        zones.append(point_zone(name, [rows[name][0], rows[name][1], rows[name][2], rows[name][3]]))
    write_dat(
        ROOT / "results" / "data" / "stage5" / "reynolds_grid_use.dat",
        ["theta_deg", "grid_nodes", "solved_span_deg_or_mm", "uncavitated_nodes"],
        zones,
        title="Reynolds grid use per crank angle (1800 rpm, production floor); span: curved deg, flat mm",
    )
    outs = []
    lab = {"curved_in": ("흡입측 곡면", "-", COL["Os"]), "curved_out": ("토출측 곡면", "--", COL["Od"]), "flat_in": ("흡입측 평면", "-", COL["Os"]), "flat_out": ("토출측 평면", "--", COL["Od"])}
    for kind, total, unit in (("curved", 121, "풀이 구간 (deg)"), ("flat", 81, "풀이 구간 (mm)")):
        fig, (a1, a2) = plt.subplots(2, 1, figsize=(5.2, 4.2), sharex=True, gridspec_kw={"height_ratios": [1.6, 1]})
        for name in (f"{kind}_in", f"{kind}_out"):
            th, n_wet, span, n_live = rows[name]
            text, ls, col = lab[name]
            a1.plot(th, n_live, ls, color=col, lw=1.4, label=f"{text}: 캐비테이션 아닌 절점")
            a2.plot(th, span, ls, color=col, lw=1.4)
        a1.axhline(total, color="#000000", lw=0.8)
        a1.set_ylabel("절점 수", fontfamily="Malgun Gothic")
        a1.set_ylim(0, total * 1.08)
        a1.legend(prop={"family": "Malgun Gothic", "size": 8}, loc="lower left", frameon=False)
        a2.set_ylabel(unit, fontfamily="Malgun Gothic")
        a2.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
        a2.set_xlim(0, 360)
        a2.set_xticks(range(0, 361, 90))
        fig.tight_layout()
        p = folder / f"reynolds_nodes_{kind}.png"
        fig.savefig(p, dpi=200)
        plt.close(fig)
        outs.append(p)
    return outs


# ---- slide 30: 3 x 3 crank-angle errors --------------------------------------------------------

DOF = (
    ("e_jx", r"$e_{cx}$", 1e3, "µm"),
    ("e_jy", r"$e_{cy}$", 1e3, "µm"),
    ("dphi_r", r"$\delta\varphi_r$", 1e6, "µrad"),
    ("x_s", r"$x_s$", 1e3, "µm"),
    ("y_s", r"$y_s$", 1e3, "µm"),
    ("phi_s", r"$\varphi_s$", 1e6, "µrad"),
    ("x_d", r"$x_d$", 1e3, "µm"),
    ("y_d", r"$y_d$", 1e3, "µm"),
    ("phi_d", r"$\varphi_d$", 1e6, "µrad"),
)
ROWS = ((6, 7, 8, "토출측 부시 $B_D$", COL["Od"]), (3, 4, 5, "흡입측 부시 $B_S$", COL["Os"]), (0, 1, 2, "롤러 $C$", COL["Ob"]))


def orbit9() -> Path:
    r = json.loads((ROOT / "results" / "bench" / "cache" / "orbit_accuracy.json").read_text(encoding="utf-8"))
    th = np.array(r["theta_deg"])
    truth, k1, kk = np.array(r["truth"]), np.array(r["est_k1"]), np.array(r["est_mean"])
    fig, axes = plt.subplots(3, 3, figsize=(9.6, 6.4), sharex=True)
    for row, (a, b, c, name, col) in enumerate(ROWS):
        for j, i in enumerate((a, b, c)):
            key, sym, scale, unit = DOF[i]
            ax = axes[row, j]
            ax.axhline(0.0, color="#000000", lw=0.6)
            ax.plot(th, (k1[:, i] - truth[:, i]) * scale, color="#9aa5b1", lw=0.9, label="$K$ = 1")
            ax.plot(th, (kk[:, i] - truth[:, i]) * scale, color=col, lw=1.4, label=f"$K$ = {r['k']}")
            ax.set_title(f"{sym} 오차 ({unit})", fontsize=10, fontfamily="Malgun Gothic")
            ax.set_xlim(0, 360)
            ax.set_xticks(range(0, 361, 90))
            if row == 2:
                ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
        axes[row, 0].set_ylabel(name, fontfamily="Malgun Gothic", fontsize=10)
    axes[0, 2].legend(fontsize=8, frameon=False, loc="upper right")
    fig.tight_layout()
    folder = ROOT / "results" / "bench" / "figs"
    out = folder / "orbit_dof_error_3x3.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    zones = [point_zone(f"K={r['k']} phase average", [th] + [(kk[:, i] - truth[:, i]) * DOF[i][2] for i in range(9)]), point_zone("K=1 single cycle", [th] + [(k1[:, i] - truth[:, i]) * DOF[i][2] for i in range(9)]), point_zone("truth", [th] + [truth[:, i] * DOF[i][2] for i in range(9)])]
    write_dat(
        ROOT / "results" / "data" / "bench" / "orbit_dof_error.dat",
        ["theta_deg"] + [f"{d[0]}_{'um' if d[3] == 'µm' else 'urad'}" for d in DOF],
        zones,
        title="Synthetic bench: per-crank-angle 9-DOF error (estimate - truth), uniform-brightness view",
    )
    return out


JOBS = {"kin_overall": kin_overall, "kin_roller": kin_roller, "kin_bush": kin_bush, "bodies": bodies, "position22": position22, "hdef": hdef, "nodes": nodes, "orbit9": orbit9}


def main(argv: list[str]) -> int:
    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    for name in argv or [j for j in JOBS if j != "orbit9"]:
        print(name, JOBS[name]())
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
