"""Where the rotor gas moment M_gas (about O_b) comes from -- G-T 7 자유도 gas load, split by surface.

Same integral as mochi.common.chamber._wetted_rotor_force with land_mode="linear" (the film-less
contact models), taken apart:

* OD arc    -- roller outer circle about O_b: every element is radial, moment 0;
* chamber-side opening shape -- the chamber-side opening blends and the suction-side flat between
the OD and the groove (not circles about O_b);
* groove arc -- circle about O_h, so its force passes through O_h: M = l_g n x F. Five spans:
  mouth_out (p_c), OUT land (p_c -> p_rec linear), channel (p_rec), IN land (p_rec -> p_s),
  mouth_in (p_s).

The sum is checked against true_gas_load at every angle.

Run:  PYTHONPATH=src python -X utf8 scripts/gas_moment_sources.py [--condition pc2] [--theta 45 270]
Out:  results/gas_moment_sources/<condition>/
"""

from __future__ import annotations

import argparse
import json
import sys
from math import atan2, cos, sin
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Circle, FancyArrowPatch, Polygon  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from run_clearance_study import CONDITIONS  # noqa: E402

from mochi.common.chamber import (  # noqa: E402
    _GROOVE_POINT_TOL_M,
    arc_pressure_integral,
    build_cycle_trace,
    groove_arc_regions,
    in_seal_over_window,
    port_timed_pressures,
    true_gas_load,
)
from mochi.common.geometry import (  # noqa: E402
    RotaryGeometry,
    SwingBush,
    bush_piece_outline_mm,
    prescribed_state,
    rotor_contour,
    vane_outline_mm,
)
from mochi.common.journal import JOURNAL_RADIUS_M  # noqa: E402

MM = 1e3
P_SUC, P_DIS, P_REC = "#2f6fd0", "#d9352b", "#8a939e"
ROLLER, PIN, VANE, BUSH_EDGE = "#c6d9f1", "#b4bbc4", "#9bbb59", "#7f7f7f"
SPANS = ("mouth_out", "wet_out", "channel", "wet_in", "mouth_in")
KR = "Malgun Gothic"


def _style() -> None:
    plt.rcParams["font.family"] = ["Times New Roman", KR]
    plt.rcParams["mathtext.fontset"] = "custom"
    plt.rcParams["mathtext.rm"] = "Times New Roman"
    plt.rcParams["mathtext.it"] = "Times New Roman:italic"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 13


def split(geometry, bush, theta, trace, cond) -> dict:
    """Gas force/moment on the rotor by surface, plus the drawing data."""

    pr = port_timed_pressures(
        geometry, theta, trace=trace,
        suction_port_pressure_pa=cond.suction_pa,
        discharge_port_pressure_pa=cond.discharge_pa,
        polytropic_exponent=cond.polytropic_exponent,
    )
    ps, pc, prec = pr.suction_pressure_pa, pr.compression_pressure_pa, cond.recess_pa
    st = prescribed_state(geometry, theta)
    ob = np.array(st.rotor_center_m)
    oh = np.array(st.cutout_center_m)
    height = geometry.cylinder_height_m
    rg = geometry.cutout_radius_m
    loop = np.asarray(rotor_contour(geometry, theta).material, dtype=float)
    start, end = loop, np.roll(loop, -1, axis=0)
    tan = end - start
    length = np.hypot(tan[:, 0], tan[:, 1])
    good = length > 0
    area2 = float(np.sum(start[:, 0] * end[:, 1] - end[:, 0] * start[:, 1]))
    normal = np.stack([tan[:, 1], -tan[:, 0]], 1) if area2 > 0 else np.stack([-tan[:, 1], tan[:, 0]], 1)
    normal = normal / np.where(good, length, 1.0)[:, None]
    on_g = np.abs(np.hypot(loop[:, 0] - oh[0], loop[:, 1] - oh[1]) - rg) < _GROOVE_POINT_TOL_M
    groove_seg = on_g & np.roll(on_g, -1)
    mid = 0.5 * (start + end)
    covered = groove_seg | ((np.abs(mid[:, 0]) <= 0.5 * geometry.vane_width_m) & (mid[:, 1] >= st.vane_tip_m[1]))
    bore_deg = np.degrees(np.arctan2(mid[:, 0], mid[:, 1])) % 360.0
    p = np.where(bore_deg < np.degrees(theta) % 360.0, ps, pc)
    p = np.where(covered | ~good, 0.0, p)
    r_rot = geometry.rotor_radius_m
    od = (np.abs(np.hypot(start[:, 0] - ob[0], start[:, 1] - ob[1]) - r_rot) < 1e-6) & (
        np.abs(np.hypot(end[:, 0] - ob[0], end[:, 1] - ob[1]) - r_rot) < 1e-6
    )
    dfx = -p * length * height * normal[:, 0]
    dfy = -p * length * height * normal[:, 1]
    dm = (mid[:, 0] - ob[0]) * dfy - (mid[:, 1] - ob[1]) * dfx
    lip = ~od & ~covered & good
    parts = {
        "od": (float(dfx[od].sum()), float(dfy[od].sum()), float(dm[od].sum())),
        "lips": (float(dfx[lip].sum()), float(dfy[lip].sum()), float(dm[lip].sum())),
    }
    reg = groove_arc_regions(geometry, theta, bush)
    lever = oh - ob
    span_p = {"mouth_out": (pc, pc), "wet_out": (pc, prec), "channel": (prec, prec), "wet_in": (prec, ps), "mouth_in": (ps, ps)}
    for name in SPANS:
        a, b = getattr(reg, name)
        ic, is_ = arc_pressure_integral(*span_p[name], a, b)
        fx, fy = rg * height * ic, rg * height * is_
        parts[name] = (fx, fy, float(lever[0] * fy - lever[1] * fx))
    groove = tuple(sum(parts[n][i] for n in SPANS) for i in range(3))
    parts["groove"] = groove
    total = tuple(parts["od"][i] + parts["lips"][i] + groove[i] for i in range(3))
    ref = true_gas_load(
        geometry, theta, trace=trace, bush=bush, recess_pressure_pa=prec, land_mode="linear",
        suction_port_pressure_pa=cond.suction_pa, discharge_port_pressure_pa=cond.discharge_pa,
        polytropic_exponent=cond.polytropic_exponent,
    )
    return {
        "theta": theta, "ps": ps, "pc": pc, "prec": prec, "st": st, "ob": ob, "oh": oh, "reg": reg,
        "span_p": span_p, "parts": parts, "total": total,
        "ref": (*ref.rotor_force_n, ref.rotor_moment_about_center_nm),
        "loop": loop, "mid": mid, "normal": normal, "p": p, "od": od, "lip": lip,
    }


def _arrow(ax, tail, head, colour, lw=1.3, z=7):
    ax.add_patch(FancyArrowPatch(tuple(tail), tuple(head), arrowstyle="-|>", mutation_scale=9, color=colour, lw=lw, zorder=z, shrinkA=0, shrinkB=0))


def _pcolour(p, d) -> str:
    return P_SUC if abs(p - d["ps"]) < 1 else (P_DIS if abs(p - d["pc"]) < 1 else P_REC)


def _mix(c1: str, c2: str, t: float) -> tuple:
    a = np.array([int(c1[i : i + 2], 16) for i in (1, 3, 5)]) / 255
    b = np.array([int(c2[i : i + 2], 16) for i in (1, 3, 5)]) / 255
    return tuple((1 - t) * a + t * b)


def _context(ax, d, geometry, bush) -> None:
    st = d["st"]
    ax.add_patch(Polygon(d["loop"] * MM, closed=True, fc=ROLLER, ec="#000000", lw=0.9, zorder=2))
    ax.add_patch(Circle(d["ob"] * MM, JOURNAL_RADIUS_M * MM, fc=PIN, ec="#000000", lw=0.8, zorder=3))
    for side in (1.0, -1.0):
        bx, by = bush_piece_outline_mm(side * bush.piece_shift_m, st.cutout_center_m[1], side)
        ax.add_patch(Polygon(np.c_[bx, by], closed=True, fc="white", ec=BUSH_EDGE, lw=0.7, ls="--", zorder=4))
    vx, vy = vane_outline_mm(geometry, st.vane_tip_m[1])
    ax.add_patch(Polygon(np.c_[vx, vy], closed=True, fc=VANE, ec="#000000", lw=0.8, zorder=4.5, alpha=0.55))
    for key, name in (("ob", "$O_b$"), ("oh", "$O_h$")):
        x, y = d[key] * MM
        ax.plot(x, y, "o", ms=6, mfc="white" if key == "oh" else "#000000", mec="#000000", zorder=12)
        ax.text(x + 0.8, y - 1.6, name, fontsize=14, zorder=12, clip_on=True)


SPAN_ENDS = {"mouth_out": (P_DIS, P_DIS), "wet_out": (P_DIS, P_REC), "channel": (P_REC, P_REC), "wet_in": (P_REC, P_SUC), "mouth_in": (P_SUC, P_SUC)}


def groove_arrows(ax, d, scale, step_deg=5.0) -> None:
    """Groove-wall pressure: force on the rotor points away from O_h, line of action through O_h.
    Land arrows are coloured along their linear profile (end gas -> end gas)."""

    reg, oh, rg = d["reg"], d["oh"] * MM, GEOM.cutout_radius_m * MM
    for name in SPANS:
        a, b = getattr(reg, name)
        p0, p1 = d["span_p"][name]
        n = max(1, int(np.degrees(b - a) / step_deg))
        for t in np.linspace(a, b, n + 1)[:-1] + 0.5 * (b - a) / n:
            f = (t - a) / (b - a)
            p = p0 + (p1 - p0) * f
            u = np.array([cos(t), sin(t)])
            head = oh + rg * u
            tail = head - u * p / 1e6 * scale
            _arrow(ax, tail, head, _mix(*SPAN_ENDS[name], f), lw=1.1)


def _line_of_action(ob, fx, fy, m):
    """Point of the line of action nearest O_b (mm, N, N mm) and the unit direction."""

    f = np.array([fx, fy])
    return ob + m * np.array([fy, -fx]) / (f @ f), f / np.linalg.norm(f)


def schematic(d, geometry, bush, folder: Path) -> Path:
    fig, ax = plt.subplots(figsize=(7.2, 7.2))
    _context(ax, d, geometry, bush)
    ob = d["ob"] * MM
    oh = d["oh"] * MM
    scale = 2.2  # mm of arrow per MPa
    idx = np.flatnonzero(d["od"] & (d["p"] > 0))
    for i in idx[:: max(1, len(idx) // 36)]:
        head = d["mid"][i] * MM
        u = -d["normal"][i]
        tail = head - u * d["p"][i] / 1e6 * scale
        c = _pcolour(d["p"][i], d)
        _arrow(ax, tail, head, c)
        ax.plot([head[0], ob[0]], [head[1], ob[1]], color=c, lw=0.5, ls=":", zorder=5)
    lips = np.flatnonzero(d["lip"] & (d["p"] > 0))
    for i in lips[::3]:
        head = d["mid"][i] * MM
        tail = head + d["normal"][i] * d["p"][i] / 1e6 * scale
        _arrow(ax, tail, head, _pcolour(d["p"][i], d), lw=0.8)
    # resultants: chamber-side opening-shape groups either side of the vane and the groove arc, each with its arm about O_b
    height = geometry.cylinder_height_m
    seg_len = np.hypot(*(np.roll(d["loop"], -1, 0) - d["loop"]).T)
    groups = []
    for sel, colour, name in (
        (d["mid"][lips, 0] * MM < oh[0], P_DIS, "토출부 쪽 홈 입구 형상"),
        (d["mid"][lips, 0] * MM >= oh[0], P_SUC, "흡입부 쪽 홈 입구 형상"),
    ):
        ii = lips[sel]
        if ii.size == 0:
            continue
        w = d["p"][ii] * seg_len[ii] * height
        dfx, dfy = -w * d["normal"][ii, 0], -w * d["normal"][ii, 1]
        arm = (d["mid"][ii] - d["ob"]) * MM
        m = float(np.sum(arm[:, 0] * dfy - arm[:, 1] * dfx))  # N mm
        groups.append((float(dfx.sum()), float(dfy.sum()), m, np.average(d["mid"][ii] * MM, axis=0, weights=w), colour, name))
    fx, fy, mg = d["parts"]["groove"]
    groups.append((fx, fy, mg * 1e3, oh, "#000000", "홈 원호 (작용선이 $O_h$를 지남)"))
    handles = [
        Line2D([], [], color=P_SUC, lw=1.6, label="흡입부 $p_s$"),
        Line2D([], [], color=P_DIS, lw=1.6, label="토출부 $p_c$"),
        Line2D([], [], color="#000000", lw=0.6, ls=":", label="외경 원호: 작용선이 $O_b$를 지남 → 0"),
    ]
    for gx, gy, m, at, colour, name in groups:
        foot, u = _line_of_action(ob, gx, gy, m)
        pos = foot + u * np.dot(at - foot, u)
        f = np.hypot(gx, gy)
        _arrow(ax, pos - u * 8.0, pos, colour, lw=2.4, z=11)
        ax.plot(*np.c_[pos - u * 60, pos + u * 60], color=colour, lw=0.8, ls="--", zorder=10)
        ax.plot(*np.c_[ob, foot], color=colour, lw=2.2, zorder=10, solid_capstyle="butt")
        handles.append(Line2D([], [], color=colour, lw=2.2, label=f"{name}:\n  {f:.0f} N × 팔 {abs(m) / f:.2f} mm = {m:+.0f} N·mm"))
    handles.append(Line2D([], [], color="#000000", lw=0.8, ls="--", label="합력의 작용선 (굵은 선 = $O_b$에서의 팔)"))
    lim = 46
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_xlabel("$x$ (mm)")
    ax.set_ylabel("$y$ (mm)")
    leg = ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, prop={"family": KR, "size": 11},
                    title=f"θ = {np.degrees(d['theta']):.0f}°,  합 = {d['total'][2] * 1e3:+.0f} N·mm")
    leg.get_title().set_fontfamily(KR)
    leg._legend_box.align = "left"
    path = folder / f"gas_moment_schematic_theta{np.degrees(d['theta']):03.0f}.png"
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return path


def groove_zoom(d, geometry, bush, folder: Path) -> Path:
    fig, ax = plt.subplots(figsize=(6.4, 6.4))
    _context(ax, d, geometry, bush)
    groove_arrows(ax, d, 0.9, step_deg=5.0)
    oh = d["oh"] * MM
    fx, fy, _ = d["parts"]["groove"]
    u = np.array([fx, fy]) / np.hypot(fx, fy)
    _arrow(ax, oh, oh + u * 5.0, "#000000", lw=2.2, z=11)
    ax.plot(*np.c_[oh, oh + u * 30], color="#000000", lw=0.8, ls="--", zorder=10)
    ax.set_xlim(oh[0] - 12, oh[0] + 12)
    ax.set_ylim(oh[1] - 12, oh[1] + 12)
    ax.set_aspect("equal")
    ax.set_xlabel("$x$ (mm)")
    ax.set_ylabel("$y$ (mm)")
    handles = [
        Line2D([], [], color=P_DIS, lw=1.6, label="토출부 쪽: $p_c$ → (랜드) → $p_{rec}$"),
        Line2D([], [], color=P_REC, lw=1.6, label="홈 바닥: $p_{rec}$"),
        Line2D([], [], color=P_SUC, lw=1.6, label="흡입부 쪽: $p_{rec}$ → (랜드) → $p_s$"),
        Line2D([], [], color="#000000", lw=2.2, label=f"홈 합력 {np.hypot(fx, fy):.0f} N (작용선이 $O_h$를 지남)"),
        Line2D([], [], color="#000000", lw=0.8, ls="--", label="그 작용선"),
    ]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, prop={"family": KR, "size": 11})
    path = folder / f"gas_moment_groove_zoom_theta{np.degrees(d['theta']):03.0f}.png"
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return path


def contributions_bar(d, folder: Path) -> Path:
    names = ["od", "lips", *SPANS]
    labels = ["외경 원호", "홈 입구\n형상", "홈 입구\n토출부 쪽", "토출부 랜드", "홈 바닥\n(크랭크 쪽)", "흡입부 랜드", "홈 입구\n흡입부 쪽"]
    vals = [d["parts"][n][2] * 1e3 for n in names]
    cols = ["#7f7f7f", "#7f7f7f", P_DIS, _mix(P_DIS, P_REC, 0.5), P_REC, _mix(P_REC, P_SUC, 0.5), P_SUC]
    fig, ax = plt.subplots(figsize=(8.4, 4.2))
    ax.bar(range(len(vals)), vals, color=cols, width=0.62)
    ax.axhline(0, color="#000000", lw=0.8)
    ax.set_xticks(range(len(vals)), labels, fontsize=11, fontfamily=KR)
    ax.set_ylabel("$O_b$ 기준 모멘트 (N·mm)", fontfamily=KR)
    ax.grid(axis="y", color="#e6e6e6", lw=0.6)
    ax.set_axisbelow(True)
    path = folder / f"gas_moment_bar_theta{np.degrees(d['theta']):03.0f}.png"
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return path


GEOM = RotaryGeometry.default()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--condition", default="pc2", choices=sorted(CONDITIONS))
    ap.add_argument("--theta", type=float, nargs="*", default=[45.0, 270.0])
    args = ap.parse_args()
    _style()
    cond = CONDITIONS[args.condition]
    bush = SwingBush()
    trace = build_cycle_trace(GEOM, bush=bush)
    folder = ROOT / "results" / "gas_moment_sources" / args.condition
    folder.mkdir(parents=True, exist_ok=True)

    rows, worst = [], 0.0
    for deg in np.arange(0.0, 360.0, 1.0):
        th = np.radians(deg)
        if in_seal_over_window(GEOM, th):
            continue
        d = split(GEOM, bush, th, trace, cond)
        worst = max(worst, abs(d["total"][2] - d["ref"][2]))
        rows.append([deg, d["total"][2]] + [d["parts"][n][2] for n in ("od", "lips", "groove", *SPANS)] + [d["pc"], d["ps"]])
    rows = np.array(rows)

    fig, ax = plt.subplots(figsize=(8.0, 4.3))
    ax.plot(rows[:, 0], rows[:, 1] * 1e3, color="#000000", lw=2.0, label="$M_\\mathrm{gas}$ 합")
    ax.plot(rows[:, 0], rows[:, 4] * 1e3, color="#6d5fa8", lw=1.4, ls="--", label="홈 원호 ($\\ell_g\\hat n\\times\\mathbf{F}$)")
    ax.plot(rows[:, 0], rows[:, 3] * 1e3, color="#e07b00", lw=1.4, ls="-.", label="홈 입구 형상 (블렌드·평탄부)")
    ax.plot(rows[:, 0], rows[:, 2] * 1e3, color="#7f7f7f", lw=1.4, ls=":", label="외경 원호 (= 0)")
    ax.axhline(0, color="#000000", lw=0.6)
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel("크랭크각 $\\theta$ (°)", fontfamily=KR)
    ax.set_ylabel("$O_b$ 기준 가스 모멘트 (N·mm)", fontfamily=KR)
    ax.grid(color="#e6e6e6", lw=0.6)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=4, frameon=False, prop={"family": KR, "size": 11})
    fig.savefig(folder / "gas_moment_vs_theta.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    cols = ["theta_deg", "M_gas_Nm", "M_od_Nm", "M_lips_Nm", "M_groove_Nm"] + [f"M_{n}_Nm" for n in SPANS] + ["p_c_Pa", "p_s_Pa"]
    with open(folder / "gas_moment_vs_theta.dat", "w", encoding="utf-8") as fh:
        fh.write(f'TITLE = "{cond.label}: rotor gas moment about O_b by surface (G-T 7 DOF, linear land); crank side {cond.recess_pa:.0f} Pa"\n')
        fh.write("VARIABLES = " + " ".join(f'"{c}"' for c in cols) + "\n")
        fh.write(f'ZONE T="by surface", I={len(rows)}, F=POINT\n')
        for r in rows:
            fh.write(" ".join(f"{v:.6e}" for v in r) + "\n")

    summary = {"condition": cond.label, "check_max_abs_moment_error_Nm": worst, "snapshots": {}}
    for deg in args.theta:
        d = split(GEOM, bush, np.radians(deg), trace, cond)
        schematic(d, GEOM, bush, folder)
        groove_zoom(d, GEOM, bush, folder)
        contributions_bar(d, folder)
        fx, fy, m = d["parts"]["groove"]
        lever = abs(m) / np.hypot(fx, fy)
        summary["snapshots"][f"{deg:g}"] = {
            "p_s_MPa": d["ps"] / 1e6, "p_c_MPa": d["pc"] / 1e6, "p_rec_MPa": d["prec"] / 1e6,
            "M_gas_Nmm": d["total"][2] * 1e3,
            **{f"M_{n}_Nmm": d["parts"][n][2] * 1e3 for n in ("od", "lips", "groove", *SPANS)},
            **{f"F_{n}_N": [d["parts"][n][0], d["parts"][n][1]] for n in ("groove", *SPANS)},
            "groove_force_N": float(np.hypot(fx, fy)), "groove_lever_mm": lever * 1e3,
        }
    m = rows[:, 1] * 1e3
    summary["cycle"] = {
        "mean_abs_M_gas_Nmm": float(np.mean(np.abs(m))), "max_abs_M_gas_Nmm": float(np.max(np.abs(m))),
        "theta_at_max_deg": float(rows[np.argmax(np.abs(m)), 0]),
        "mean_abs_groove_Nmm": float(np.mean(np.abs(rows[:, 4]))) * 1e3,
        "mean_abs_lips_Nmm": float(np.mean(np.abs(rows[:, 3]))) * 1e3,
        "max_abs_od_Nmm": float(np.max(np.abs(rows[:, 2]))) * 1e3,
    }
    (folder / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=1, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
