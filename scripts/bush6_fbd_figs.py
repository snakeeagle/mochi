"""Free-body diagrams of the film-less contact model: (M0, M1, M2) x (bush, roller) (spec 9.5).

    PYTHONPATH=src python scripts/bush6_fbd_figs.py

Drawn on the real outlines (``bush_piece_outline_mm``, ``vane_outline_mm``, the groove circle,
``rotor_contour``) at theta = 45 deg, in the colours of deck slides 16 / 17 (vane green
#9BBB59, pieces #9DB4CC / #2F4F6F, roller #C6D9F1, forces #B03A2E). Gaps are exaggerated and
arrow lengths are not to scale. Directions come from the M1 quasi-static solution at 45 deg
(product pressure). Writes ``results/bush6_contact/figures/fbd/fbd_<model>_<body>.png``.
"""

from __future__ import annotations

import sys
from math import cos, pi, radians, sin
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import bush6_compare as C  # noqa: E402
import bush6_contact as B  # noqa: E402

from mochi.common.geometry import (
    MM,
    bush_piece_outline_mm,
    prescribed_state,
    rotor_contour,
    vane_outline_mm,
)  # noqa: E402
from mochi.common.journal import JOURNAL_RADIUS_M  # noqa: E402
from mochi.gt7.bush_contact6 import solve_static_frame  # noqa: E402

FIG = C.FIG / "fbd"
GREEN, PIECE, PIECE_EDGE, ROLLER, FORCE, DARK, ACCENT = (
    "#9BBB59",
    "#9DB4CC",
    "#2F4F6F",
    "#C6D9F1",
    "#B03A2E",
    "#1B2530",
    "#C98A1C",
)
THETA = radians(45.0)
#: Label size factor: the figure is shown about 2.5 in tall on the slide, so the 9-13 pt
#: labels are scaled up to stay near 10 pt there (lab rule: readable labels).
FS = 1.3


def _arrow(ax, x0, y0, dx, dy, *, style="solid", color=FORCE, lw=1.6, hollow=False, head=0.35):
    from matplotlib.patches import FancyArrow

    if hollow:
        ax.add_patch(
            FancyArrow(
                x0,
                y0,
                dx,
                dy,
                width=0.9,
                head_width=2.2,
                head_length=2.0,
                length_includes_head=True,
                facecolor="white",
                edgecolor=color,
                lw=1.4,
                zorder=6,
            )
        )
        return
    ax.annotate(
        "",
        xy=(x0 + dx, y0 + dy),
        xytext=(x0, y0),
        arrowprops=dict(
            arrowstyle=f"-|>,head_length={head},head_width={head * 0.5}",
            color=color,
            lw=lw,
            ls="--" if style == "dashed" else "-",
            shrinkA=0,
            shrinkB=0,
        ),
        zorder=6,
    )


def _curl(ax, x, y, r, sign, color, label, lw=1.4):
    """Moment symbol: a 270 deg arc with an arrowhead (sign +1 counter-clockwise)."""

    from matplotlib.patches import Arc

    ax.add_patch(Arc((x, y), 2 * r, 2 * r, theta1=45, theta2=315, color=color, lw=lw, zorder=6))
    end = radians(315 if sign > 0 else 45)
    tang = (-sin(end), cos(end)) if sign > 0 else (sin(end), -cos(end))
    ex, ey = x + r * cos(end), y + r * sin(end)
    ax.annotate(
        "",
        xy=(ex + 0.6 * r * tang[0], ey + 0.6 * r * tang[1]),
        xytext=(ex, ey),
        arrowprops=dict(arrowstyle="-|>,head_length=0.6,head_width=0.35", color=color, lw=lw),
        zorder=6,
    )
    ax.text(x + 1.15 * r, y + 0.9 * r, label, color=color, fontsize=12 * FS, zorder=7)


def _model_box(ax, words: str, math: str) -> None:
    """Model-specific statement, in a box above the drawing (outside the axes)."""

    ax.text(
        0.0,
        1.03,
        f"{words}:  {math}",
        transform=ax.transAxes,
        fontsize=11 * FS,
        color=ACCENT,
        va="bottom",
        ha="left",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=ACCENT, lw=1.6),
        zorder=9,
    )


def state_at_45():
    model = B.build_model("pc2", "M1")
    _, v = model.reference_state(THETA)
    fr = solve_static_frame(model, THETA, v)
    ev = model.evaluate(THETA, fr.q, v, damping=False)
    return model, fr.q, ev


def bush_figure(tag: str, model, q, ev) -> Path:
    plt = C._plt()
    st = prescribed_state(model.geometry, THETA)
    pose = ev["pose"]
    gx, gy = pose.groove[0] / MM, pose.groove[1] / MM
    fig, ax = plt.subplots(figsize=(5.4, 4.6))
    # rotor material near the groove
    poly = np.array(rotor_contour(model.geometry, THETA).material) / MM
    ax.fill(poly[:, 0], poly[:, 1], color=ROLLER, ec=DARK, lw=0.8, zorder=1)
    # groove circle drawn larger to show the gap
    t = np.linspace(0, 2 * pi, 400)
    rg = model.geometry.cutout_radius_m / MM + 0.35
    ax.fill(gx + rg * np.cos(t), gy + rg * np.sin(t), color="white", zorder=2)
    ax.plot(gx + rg * np.cos(t), gy + rg * np.sin(t), color=DARK, lw=0.8, zorder=2)
    vx, vy = vane_outline_mm(model.geometry, st.vane_tip_m[1])
    ax.fill(vx, vy, color=GREEN, ec=DARK, lw=0.8, zorder=3)
    pieces_xy = {}
    for k, side in enumerate((1.0, -1.0)):
        px, py = q[3 * k] / MM, q[3 * k + 1] / MM
        xs, ys = bush_piece_outline_mm(q[3 * k] + side * 0.40 * MM, q[3 * k + 1], side)
        xs = np.asarray(xs)
        ys = np.asarray(ys)
        # shrink about O_p so both gaps open on the drawing
        cx, cy = px + side * 0.40, py
        xs = cx + 0.955 * (xs - cx)
        ys = cy + 0.955 * (ys - cy)
        ax.fill(xs, ys, color=PIECE, ec=PIECE_EDGE, lw=1.0, zorder=4)
        pieces_xy[side] = (cx, cy)
    ax.plot([gx], [gy], "o", color=DARK, ms=4, zorder=8)
    ax.plot([gx], [gy], "o", ms=9, mfc="none", mec=ACCENT, mew=1.8, zorder=8)
    ax.text(gx - 2.4, gy - 1.9, r"$O_h$", fontsize=13 * FS, color=DARK, zorder=8)
    # forces on the IN piece (right): gas comb, contact nodes, friction, inertia
    side = 1.0
    cx, cy = pieces_xy[side]
    piece = ev["pieces"][0]
    r_draw = 0.955 * model.radius / MM
    lo, hi = piece.land
    p_s, p_e = model.config.recess_pressure_pa, model.chamber_pressures_at(THETA)[0]
    for b in np.linspace(lo, hi, 9):
        frac = (b - lo) / (hi - lo)
        L = 0.6 + 1.2 * (p_s + (p_e - p_s) * frac) / max(p_s, p_e)
        x0, y0 = cx + (r_draw + L) * cos(b), cy + (r_draw + L) * sin(b)
        _arrow(ax, x0, y0, -L * cos(b), -L * sin(b), color="#E8400C", lw=1.0, head=0.25)
    for b in np.linspace(-model.half_arc, lo, 3)[:-1]:
        L = 0.9
        _arrow(
            ax,
            cx + (r_draw + L) * cos(b),
            cy + (r_draw + L) * sin(b),
            -L * cos(b),
            -L * sin(b),
            color="#E8400C",
            lw=1.0,
            head=0.25,
        )
    ax.text(
        cx + r_draw + 1.3,
        cy + 1.6,
        r"$p(\beta)$, $\mathbf{F}_\mathrm{gas}$",
        fontsize=12 * FS,
        color="#E8400C",
        zorder=8,
    )
    ax.text(
        cx + r_draw + 1.3, cy - 0.2, "랜드: 선형 분포", fontsize=10 * FS, color="#E8400C", zorder=8
    )
    # contact nodes at the loaded part of the land
    nodes = piece.curved
    order = np.argsort(nodes.normal_n)[::-1]
    loaded = [order[0]]
    for i in order[1:]:
        if all(abs(nodes.coord[i] - nodes.coord[j]) > 0.12 for j in loaded):
            loaded.append(i)
        if len(loaded) == 3:
            break
    for i in loaded:
        b = nodes.coord[i]
        x0, y0 = cx + r_draw * cos(b), cy + r_draw * sin(b)
        _arrow(ax, x0, y0, -0.9 * cos(b), -0.9 * sin(b), color=FORCE, lw=2.0, head=0.3)
        _arrow(
            ax,
            x0,
            y0,
            0.8 * np.sign(nodes.friction_n[i] + 1e-30) * -sin(b),
            0.8 * np.sign(nodes.friction_n[i] + 1e-30) * cos(b),
            color=FORCE,
            lw=1.2,
            head=0.25,
        )
    b = nodes.coord[loaded[-1]]
    ax.text(
        cx + r_draw * cos(b) + 2.2,
        cy + r_draw * sin(b) + 0.4,
        r"$N_i,\ f_{t,i}$",
        fontsize=12 * FS,
        color=FORCE,
        zorder=8,
    )
    # flat nodes
    flat_x = cx + 0.955 * model.flat_offset / MM
    for s in np.linspace(-4.5, 4.5, 4):
        _arrow(ax, flat_x - 1.1, cy + s, 1.05, 0.0, color=FORCE, lw=2.0, head=0.3)
    up = 1.0 if ev["pieces"][0].flat.friction_n.sum() > 0 else -1.0
    _arrow(ax, flat_x + 0.12, cy - 5.0, 0.0, 1.2 * up, color=FORCE, lw=1.4, head=0.25)
    ax.text(flat_x - 4.6, cy - 7.4, r"$N_j,\ f_{t,j}$", fontsize=12 * FS, color=FORCE, zorder=8)
    # inertia (d'Alembert), dashed, at the CM
    cm_x, cm_y = cx + model.piece_cm_out / MM, cy
    acc = model.piece_reference(THETA, side)[2]
    a = np.hypot(*acc)
    _arrow(ax, cm_x, cm_y, -1.8 * acc[0] / a, -1.8 * acc[1] / a, style="dashed", color=DARK, lw=1.4)
    ax.text(
        flat_x + 0.15, cm_y - 1.5, r"$-m_p\mathbf{a}_G$", fontsize=12 * FS, color=DARK, zorder=8
    )
    ax.plot([cx], [cy], "+", color=DARK, ms=8, zorder=8)
    ax.text(cx + 0.4, cy + 0.5, r"$O_p$", fontsize=11 * FS, color=DARK, zorder=8)
    # model-specific highlight: where the groove position comes from
    # Hangul and mathtext go in separate text objects: the math font has no Hangul glyphs.
    math, words = {
        "M0": (r"$O_h = O_c + \ell_g\,\hat n(\varphi_\mathrm{ref})$", "홈 위치: 기준에 고정"),
        "M1": (
            r"$O_h = O_c + \ell_g\,\hat n(\varphi_\mathrm{ref}+\delta\varphi_r)$",
            "홈 위치: 롤러 모멘트 평형으로 풂",
        ),
        "M2": (
            r"$O_h = O_c + \mathbf{e}_c + \ell_g\,\hat n(\varphi_\mathrm{ref}+\delta\varphi_r)$",
            "홈 위치: 9 자유도 결과 재생",
        ),
    }[tag]
    _model_box(ax, words, math)
    ax.set_xlim(gx - 13.5, gx + 13.5)
    ax.set_ylim(gy - 9.5, gy + 10.5)
    ax.set_aspect("equal")
    ax.axis("off")
    path = FIG / f"fbd_{tag}_bush.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    C.fix_mixed_fonts(fig)
    fig.savefig(path, dpi=250, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return path


def roller_figure(tag: str, model, q, ev) -> Path:
    plt = C._plt()
    pose = ev["pose"]
    bx, by = pose.bore[0] / MM, pose.bore[1] / MM
    gx, gy = pose.groove[0] / MM, pose.groove[1] / MM
    fig, ax = plt.subplots(figsize=(5.0, 4.8))
    poly = np.array(rotor_contour(model.geometry, THETA).material) / MM
    ax.fill(poly[:, 0], poly[:, 1], color=ROLLER, ec=DARK, lw=1.0, zorder=1)
    t = np.linspace(0, 2 * pi, 300)
    rj = JOURNAL_RADIUS_M / MM
    ax.fill(bx + rj * np.cos(t), by + rj * np.sin(t), color="#E7EAEE", ec=DARK, lw=0.9, zorder=2)
    ax.text(bx + 0.12 * rj, by - 0.7 * rj, "크랭크 핀", fontsize=10 * FS, color=DARK, zorder=3)
    for (x, y), lab, dx, dy in (
        ((0, 0), r"$O$", -4.6, -0.6),
        (
            (pose.pin[0] / MM, pose.pin[1] / MM),
            r"$O_c = O_b$" if tag != "M2" else r"$O_c$",
            1.0,
            0.9,
        ),
        ((gx, gy), r"$O_h$", 1.0, -1.6),
    ):
        ax.plot([x], [y], "o", color=DARK, ms=4, zorder=8)
        ax.text(x + dx, y + dy, lab, fontsize=12 * FS, color=DARK, zorder=8)
    if tag == "M2":
        ax.plot([bx], [by], "o", color=ACCENT, ms=4, zorder=8)
        ax.annotate(
            r"$O_b = O_c + \mathbf{e}_c$",
            xy=(bx, by),
            xytext=(bx - 30.0, by + 12.0),
            fontsize=11 * FS,
            color=ACCENT,
            zorder=8,
            arrowprops=dict(arrowstyle="-|>", color=ACCENT, lw=1.2, shrinkB=3),
        )
    ax.plot([bx, gx], [by, gy], color=DARK, lw=0.9, ls="--", zorder=5)
    ax.text(
        0.5 * (bx + gx) + 1.0,
        0.5 * (by + gy) + 2.0,
        r"$\ell_g$",
        fontsize=12 * FS,
        color=DARK,
        zorder=8,
    )
    rot = ev["rotor"]
    ux, uy = pose.bore[0] / np.hypot(*pose.bore), pose.bore[1] / np.hypot(*pose.bore)
    r_r = model.rotor_radius / MM
    sx, sy = bx + r_r * ux, by + r_r * uy
    ax.plot([sx], [sy], "s", color=DARK, ms=4, zorder=8)
    ax.text(sx - 4.2, sy - 3.6, r"$C$", fontsize=12 * FS, color=DARK, zorder=8)

    def unit(v):
        n = np.hypot(*v)
        return (v[0] / n, v[1] / n) if n > 0 else (0.0, 0.0)

    L = 12.0
    gxu = unit(rot["gas"][:2])
    _arrow(ax, bx + 18.0, by - 14.0, L * gxu[0], L * gxu[1], color="#E8400C", lw=2.0)
    ax.text(
        bx + 18.0 + L * gxu[0] + 0.5,
        by - 14.0 + L * gxu[1],
        r"$\mathbf{F}_\mathrm{gas},\ M_\mathrm{gas}$",
        fontsize=12 * FS,
        color="#E8400C",
        zorder=8,
    )
    fbu = unit(ev["FB"])
    _arrow(ax, gx, gy, 0.65 * L * fbu[0], 0.65 * L * fbu[1], color=FORCE, lw=2.2)
    ax.text(
        gx + 0.65 * L * fbu[0] - 13.5,
        gy + 0.65 * L * fbu[1] - 2.0,
        r"$\mathbf{F}_B,\ M_B$",
        fontsize=12 * FS,
        color=FORCE,
        zorder=8,
    )
    _arrow(ax, sx + 5.5 * ux, sy + 5.5 * uy, -5.5 * ux, -5.5 * uy, color=FORCE, lw=2.0)
    ax.text(
        sx + 5.8 * ux + 0.8, sy + 5.8 * uy - 0.6, r"$N_c$", fontsize=12 * FS, color=FORCE, zorder=8
    )
    tx, ty = -uy, ux
    sg = -np.sign(rot["v_slide"])
    _arrow(ax, sx, sy, 4.0 * sg * tx, 4.0 * sg * ty, color=FORCE, lw=1.4)
    ax.text(
        sx + 4.0 * sg * tx - 10.5,
        sy + 4.0 * sg * ty + 0.6,
        r"$\mu_s N_c$",
        fontsize=12 * FS,
        color=FORCE,
        zorder=8,
    )
    fju = unit(rot["journal"][:2])
    _arrow(ax, bx, by, 0.7 * L * fju[0], 0.7 * L * fju[1], color=FORCE, lw=2.0)
    ax.text(
        bx + 0.7 * L * fju[0] - 4.6,
        by + 0.7 * L * fju[1] - 1.6,
        r"$\mathbf{F}_j$",
        fontsize=12 * FS,
        color=FORCE,
        zorder=8,
    )
    _curl(ax, bx - 0.45 * rj, by + 0.35 * rj, 2.2, -1.0, FORCE, r"$M_j$")
    _curl(
        ax,
        bx - 31.0,
        by - 19.0,
        2.2,
        1.0,
        DARK,
        r"$I_r(\ddot\varphi_\mathrm{ref}+\delta\ddot\varphi_r)$"
        if tag == "M1"
        else r"$I_r\ddot\varphi$",
        lw=1.2,
    )
    if tag in ("M0", "M2"):
        # prescribed / replayed motion: hollow arrows
        vb = unit(pose.bore_dot)
        _arrow(ax, bx + 4.0, by - 24.0, 9.0 * vb[0], 9.0 * vb[1], hollow=True, color=DARK)
        ax.text(
            bx + 2.0,
            by - 24.0,
            "처방 운동" if tag == "M0" else "9 자유도\n운동 재생",
            ha="right",
            va="top",
            fontsize=11 * FS,
            color=DARK,
            zorder=8,
        )
    words, math = {
        "M0": ("푸는 식 없음: 사후 계산만", r"$\mathbf{F}_j,\ N_c,\ M_j,\ M_B$"),
        "M1": ("롤러 모멘트 평형 (7번째 식)으로 풂", r"$\delta\varphi_r$"),
        "M2": ("푸는 식 없음 (입력): 잔차만", r"$R_M = I_r\ddot\varphi - \Sigma M$"),
    }[tag]
    _model_box(ax, words, math)
    ax.set_xlim(bx - 38, bx + 38)
    ax.set_ylim(by - 35, by + 35)
    ax.set_aspect("equal")
    ax.axis("off")
    path = FIG / f"fbd_{tag}_roller.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    C.fix_mixed_fonts(fig)
    fig.savefig(path, dpi=250, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return path


def main() -> int:
    model, q, ev = state_at_45()
    for tag in ("M0", "M1", "M2"):
        print(bush_figure(tag, model, q, ev))
        print(roller_figure(tag, model, q, ev))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
