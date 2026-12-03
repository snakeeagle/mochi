"""Summarise the R22 rig cases and the bush dig-depth sweep (run_clearance_study.py output).

Reads ``results/clearance_study/cases/*/orbit.npz`` + ``meta.json`` and writes

* ``results/clearance_study/data/summary_cases.dat`` / ``.csv`` -- one row per case, scalar
  metrics (piece motion ranges, minimum separations, contact fractions, friction powers);
* ``results/clearance_study/data/traces_<condition>_3600rpm.dat`` -- crank-angle traces of
  the sweep, one zone per dig depth;
* figures, one plot per file, in ``results/clearance_study/figures/<topic>/`` at slide size.

Run: ``PYTHONPATH=src python scripts/analyse_clearance_study.py``.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import predict_speed_sweep as pss  # noqa: E402

from mochi.common import preflight  # noqa: E402
from mochi.common.geometry import RotaryGeometry  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402

BASE = ROOT / "results" / "clearance_study"
CASES = BASE / "cases"
DATA = BASE / "data"
FIGS = BASE / "figures"
SIGMA_M = 0.53e-6
CONTACT_SEP_M = pss.CONTACT_LAMBDA * SIGMA_M
KR = "Malgun Gothic"
COND_STYLE = {
    "seer_a": dict(color="black", marker="o", ls="-", label="SEER A"),
    "pc2": dict(color="0.45", marker="s", ls="--", label="제품압력 (PC2)"),
}
SIZE = (4.6, 3.0)
DIG_SHOWN = (0, 50, 100)
DIG_LS = {0: "-", 50: "--", 100: ":"}


def style() -> None:
    plt.rcParams.update(
        {
            "font.family": ["Arial", KR],
            "font.size": 13,
            "axes.labelsize": 14,
            "xtick.labelsize": 12,
            "ytick.labelsize": 12,
            "legend.fontsize": 11,
            "legend.frameon": False,
            "axes.linewidth": 1.1,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "lines.linewidth": 1.8,
            "lines.markersize": 5.5,
            "mathtext.fontset": "custom",
            "mathtext.rm": "Times New Roman",
            "mathtext.it": "Times New Roman:italic",
            "mathtext.bf": "Times New Roman:bold:italic",
            "axes.unicode_minus": False,
            "savefig.dpi": 300,
        }
    )


def load() -> list[dict]:
    rows = []
    for folder in sorted(CASES.iterdir()):
        meta_path = folder / "meta.json"
        if not meta_path.exists():
            continue
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        z = np.load(folder / "orbit.npz")
        orbit = SimpleNamespace(**{k: z[k] for k in z.files})
        geometry = RotaryGeometry.default()
        tab = pss.table(geometry, orbit)
        order = np.argsort(tab[:, 0])
        tab = tab[order]
        col = {name: tab[:, i] for i, name in enumerate(pss.COLUMNS)}
        ch = {k[3:]: np.asarray(z[k])[order] for k in z.files if k.startswith("ch_")}
        meta["curved_poiseuille_w"] = float(z["curved_poiseuille_friction_power_w"])
        meta["flat_boundary_w"] = float(z["flat_boundary_friction_power_w"])
        # asperity force per crank angle as a trace column too
        col["in_asperity_force_n"] = ch["in_asperity_force_n"]
        col["out_asperity_force_n"] = ch["out_asperity_force_n"]
        rows.append({"meta": meta, "col": col, "ch": ch})
    return rows


def p2p(a: np.ndarray) -> float:
    return float(np.max(a) - np.min(a))


METRICS = [
    # name, unit, function(col, ch, meta)
    ("in_attitude_p2p_deg", "deg", lambda c, h, m: p2p(c["in_attitude_deg"])),
    ("out_attitude_p2p_deg", "deg", lambda c, h, m: p2p(c["out_attitude_deg"])),
    ("curved_poiseuille_w", "W", lambda c, h, m: m["curved_poiseuille_w"]),
    ("flat_boundary_w", "W", lambda c, h, m: m["flat_boundary_w"]),
    ("in_ecx_p2p_um", "um", lambda c, h, m: p2p(c["in_ecx_um"])),
    ("out_ecx_p2p_um", "um", lambda c, h, m: p2p(c["out_ecx_um"])),
    ("in_ecy_p2p_um", "um", lambda c, h, m: p2p(c["in_ecy_um"])),
    ("out_ecy_p2p_um", "um", lambda c, h, m: p2p(c["out_ecy_um"])),
    ("in_ec_max_um", "um", lambda c, h, m: float(np.max(c["in_ec_um"]))),
    ("out_ec_max_um", "um", lambda c, h, m: float(np.max(c["out_ec_um"]))),
    ("in_curved_sep_min_um", "um", lambda c, h, m: float(np.min(c["in_curved_sep_um"]))),
    ("out_curved_sep_min_um", "um", lambda c, h, m: float(np.min(c["out_curved_sep_um"]))),
    ("in_flat_sep_min_um", "um", lambda c, h, m: float(np.min(c["in_flat_sep_um"]))),
    ("out_flat_sep_min_um", "um", lambda c, h, m: float(np.min(c["out_flat_sep_um"]))),
    ("in_curved_contact_pct", "%", lambda c, h, m: 100 * float(np.mean(c["in_curved_contact"]))),
    ("out_curved_contact_pct", "%", lambda c, h, m: 100 * float(np.mean(c["out_curved_contact"]))),
    ("in_flat_contact_pct", "%", lambda c, h, m: 100 * float(np.mean(c["in_flat_contact"]))),
    ("out_flat_contact_pct", "%", lambda c, h, m: 100 * float(np.mean(c["out_flat_contact"]))),
    ("in_asperity_mean_n", "N", lambda c, h, m: float(np.mean(h["in_asperity_force_n"]))),
    ("out_asperity_mean_n", "N", lambda c, h, m: float(np.mean(h["out_asperity_force_n"]))),
    (
        "rotor_ej_max_um",
        "um",
        lambda c, h, m: float(np.max(np.hypot(c["rotor_ejx_um"], c["rotor_ejy_um"]))),
    ),
    ("rotor_dphi_p2p_deg", "deg", lambda c, h, m: p2p(c["rotor_dphi_deg"])),
    ("bush_friction_w", "W", lambda c, h, m: m["bush_friction_w"]),
    ("curved_friction_w", "W", lambda c, h, m: m["curved_friction_w"]),
    ("flat_friction_w", "W", lambda c, h, m: m["flat_friction_w"]),
    ("seal_friction_w", "W", lambda c, h, m: m["seal_friction_w"]),
    ("journal_friction_w", "W", lambda c, h, m: m["journal_friction_w"]),
]
COND_CODE = {"seer_a": 1.0, "pc2": 2.0}


def summary(rows: list[dict]) -> list[dict]:
    out = []
    for r in rows:
        m = r["meta"]
        s = {
            "case": m["case"],
            "condition": m["condition"],
            "rpm": m["rpm"],
            "dig_um": m["dig_um"],
            "mass_g": m["piece_mass_g"],
            "wall_s": m["wall_s"],
        }
        for name, _unit, fn in METRICS:
            s[name] = fn(r["col"], r["ch"], m)
        out.append(s)
    return out


def write_summary(summ: list[dict]) -> None:
    DATA.mkdir(parents=True, exist_ok=True)
    keys = ["condition_code", "rpm", "dig_um", "mass_g"] + [n for n, _, _ in METRICS]
    with open(DATA / "summary_cases.csv", "w", newline="", encoding="utf-8") as h:
        h.write(
            "# condition_code 1 = SEER A, 2 = Pressure condition 2; "
            "contact = separation < 4 sigma\n"
        )
        w = csv.writer(h)
        w.writerow(["case"] + keys)
        for s in summ:
            w.writerow(
                [s["case"]]
                + [
                    f"{COND_CODE[s['condition']] if k == 'condition_code' else s[k]:.6g}"
                    for k in keys
                ]
            )
    zones = []
    for cond in ("seer_a", "pc2"):
        for title, pick in (
            ("speeds dig 0", lambda s: s["dig_um"] == 0),
            ("sweep 3600 rpm", lambda s: s["rpm"] == 3600),
        ):
            sel = sorted(
                [s for s in summ if s["condition"] == cond and pick(s)],
                key=lambda s: (s["rpm"], s["dig_um"]),
            )
            if not sel:
                continue
            cols = [
                np.array([COND_CODE[cond] if k == "condition_code" else s[k] for s in sel], float)
                for k in keys
            ]
            zones.append(point_zone(f"{cond} {title}", cols))
    write_dat(DATA / "summary_cases.dat", keys, zones, title="R22 rig cases and bush dig sweep")


def write_traces(rows: list[dict]) -> None:
    names = (
        ["theta_deg"]
        + [c for c in pss.COLUMNS if c != "theta_deg"]
        + ["in_asperity_force_n", "out_asperity_force_n"]
    )
    for cond in ("seer_a", "pc2"):
        zones = []
        sel = sorted(
            [r for r in rows if r["meta"]["condition"] == cond and r["meta"]["rpm"] == 3600],
            key=lambda r: r["meta"]["dig_um"],
        )
        for r in sel:
            cols = [r["col"][n] for n in names[: len(pss.COLUMNS)]] + [
                r["ch"]["in_asperity_force_n"],
                r["ch"]["out_asperity_force_n"],
            ]
            zones.append(point_zone(f"dig {r['meta']['dig_um']} um", cols))
        if zones:
            write_dat(
                DATA / f"traces_{cond}_3600rpm.dat",
                names,
                zones,
                title=f"{cond} 3600 rpm crank-angle traces by dig depth",
            )


def save(fig, topic: str, name: str) -> None:
    folder = FIGS / topic
    folder.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(folder / f"{name}.png", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def legend_above(ax, ncol=2):
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(0.0, 1.01),
        ncol=ncol,
        frameon=False,
        borderaxespad=0.0,
        prop={"family": KR, "size": 11},
        handlelength=2.2,
        columnspacing=1.2,
    )


def sweep_plot(summ, topic, name, series, ylabel, ylim0=True):
    """series: list of (metric, piece label); conditions by colour/marker."""

    fig, ax = plt.subplots(figsize=SIZE)
    for cond, st in COND_STYLE.items():
        sel = sorted(
            [s for s in summ if s["condition"] == cond and s["rpm"] == 3600],
            key=lambda s: s["dig_um"],
        )
        if not sel:
            continue
        d = [s["dig_um"] for s in sel]
        for metric, piece, fill in series:
            ax.plot(
                d,
                [s[metric] for s in sel],
                color=st["color"],
                ls=st["ls"],
                marker=st["marker"],
                mfc=st["color"] if fill else "white",
                label=f"{st['label']}, {piece}",
            )
    ax.set_xlabel(r"판 깊이 $\delta$ (µm)", fontfamily=KR)
    ax.set_ylabel(ylabel, fontfamily=KR)
    ax.set_xticks(range(0, 101, 20))
    if ylim0:
        ax.set_ylim(bottom=0)
    legend_above(ax)
    save(fig, topic, name)


def speed_plot(summ, topic, name, series, ylabel):
    fig, ax = plt.subplots(figsize=SIZE)
    for cond, st in COND_STYLE.items():
        sel = sorted(
            [s for s in summ if s["condition"] == cond and s["dig_um"] == 0], key=lambda s: s["rpm"]
        )
        for metric, piece, fill in series:
            ax.plot(
                [s["rpm"] for s in sel],
                [s[metric] for s in sel],
                color=st["color"],
                ls=st["ls"],
                marker=st["marker"],
                mfc=st["color"] if fill else "white",
                label=f"{st['label']}" + (f", {piece}" if piece else ""),
            )
    ax.set_xlabel("회전수 (rpm)", fontfamily=KR)
    ax.set_ylabel(ylabel, fontfamily=KR)
    ax.set_xticks([1800, 2700, 3600, 4800])
    ax.set_ylim(bottom=0)
    legend_above(ax)
    save(fig, topic, name)


def trace_plot(rows, cond, topic, name, column, ylabel, ylim=None):
    fig, ax = plt.subplots(figsize=SIZE)
    sel = {
        r["meta"]["dig_um"]: r
        for r in rows
        if r["meta"]["condition"] == cond and r["meta"]["rpm"] == 3600
    }
    for dig in DIG_SHOWN:
        if dig in sel:
            r = sel[dig]
            ax.plot(
                r["col"]["theta_deg"],
                r["col"][column],
                color="black",
                ls=DIG_LS[dig],
                lw=1.6,
                label=rf"$\delta$ = {dig} µm",
            )
    ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily=KR)
    ax.set_ylabel(ylabel, fontfamily=KR)
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 90))
    if ylim is not None:
        ax.set_ylim(*ylim)
    legend_above(ax, ncol=3)
    save(fig, topic, name)


def friction_breakdown_plot(summ, cond, name):
    """Bush friction split into curved Poiseuille, curved shear (rest) and flat, vs dig."""

    sel = sorted(
        [s for s in summ if s["condition"] == cond and s["rpm"] == 3600],
        key=lambda s: s["dig_um"],
    )
    d = [s["dig_um"] for s in sel]
    fig, ax = plt.subplots(figsize=SIZE)
    ax.plot(d, [s["bush_friction_w"] for s in sel], "k-", marker="o", label="부시 전체")
    ax.plot(
        d,
        [s["curved_poiseuille_w"] for s in sel],
        "k--",
        marker="s",
        mfc="white",
        label="곡면 압력 유동 (Poiseuille)",
    )
    ax.plot(
        d,
        [s["curved_friction_w"] - s["curved_poiseuille_w"] for s in sel],
        color="0.5",
        ls="-.",
        marker="^",
        mfc="white",
        label="곡면 전단·돌기",
    )
    ax.plot(d, [s["flat_friction_w"] for s in sel], "k:", marker="v", mfc="white", label="평면")
    ax.set_xlabel(r"판 깊이 $\delta$ (µm)", fontfamily=KR)
    ax.set_ylabel("손실 동력 (W)", fontfamily=KR)
    ax.set_xticks(range(0, 101, 20))
    ax.set_ylim(bottom=0)
    legend_above(ax)
    save(fig, "sweep_3600rpm", name)


def figures(rows, summ) -> None:
    pieces = [("in", "흡입", True), ("out", "토출", False)]

    def both(metric):
        return [(metric.format(p=p), lab, fill) for p, lab, fill in pieces]

    # drawing bush, speed and pressure condition
    speed_plot(
        summ,
        "speeds",
        "bush_friction_vs_rpm",
        [("bush_friction_w", "", True)],
        "부시 손실 동력 (W)",
    )
    speed_plot(
        summ, "speeds", "asperity_vs_rpm", both("{p}_asperity_mean_n"), "평균 돌기 접촉력 (N)"
    )
    speed_plot(
        summ,
        "speeds",
        "curved_contact_vs_rpm",
        both("{p}_curved_contact_pct"),
        "곡면 접촉 구간 (%)",
    )
    speed_plot(summ, "speeds", "ecx_p2p_vs_rpm", both("{p}_ecx_p2p_um"), r"조각 중심 $x$ 진폭 (µm)")
    # dig sweep, 3600 rpm
    sweep_plot(
        summ,
        "sweep_3600rpm",
        "rotor_dphi_p2p_vs_dig",
        [("rotor_dphi_p2p_deg", "로터", True)],
        r"로터 자세각 편차 진폭 (°)",
    )
    sweep_plot(
        summ, "sweep_3600rpm", "ecx_p2p_vs_dig", both("{p}_ecx_p2p_um"), r"조각 중심 $x$ 진폭 (µm)"
    )
    sweep_plot(
        summ, "sweep_3600rpm", "ecy_p2p_vs_dig", both("{p}_ecy_p2p_um"), r"조각 중심 $y$ 진폭 (µm)"
    )
    sweep_plot(
        summ,
        "sweep_3600rpm",
        "curved_contact_vs_dig",
        both("{p}_curved_contact_pct"),
        "곡면 접촉 구간 (%)",
    )
    sweep_plot(
        summ,
        "sweep_3600rpm",
        "bush_friction_vs_dig",
        [("bush_friction_w", "부시", True)],
        "부시 손실 동력 (W)",
    )
    sweep_plot(
        summ,
        "sweep_3600rpm",
        "asperity_vs_dig",
        both("{p}_asperity_mean_n"),
        "평균 돌기 접촉력 (N)",
    )
    sweep_plot(
        summ,
        "sweep_3600rpm",
        "curved_sep_min_vs_dig",
        both("{p}_curved_sep_min_um"),
        "곡면 최소 간극 (µm)",
        ylim0=False,
    )
    for cond in ("seer_a", "pc2"):
        friction_breakdown_plot(summ, cond, f"friction_breakdown_{cond}")
    # crank-angle traces, 3600 rpm
    for cond in ("seer_a", "pc2"):
        topic = f"traces_{cond}"
        trace_plot(rows, cond, topic, "rotor_dphi", "rotor_dphi_deg", r"로터 자세각 편차 (°)")
        for p, lab, _ in pieces:
            trace_plot(rows, cond, topic, f"{p}_ecx", f"{p}_ecx_um", rf"{lab} 조각 중심 $x$ (µm)")
            trace_plot(rows, cond, topic, f"{p}_ecy", f"{p}_ecy_um", rf"{lab} 조각 중심 $y$ (µm)")
            trace_plot(
                rows,
                cond,
                topic,
                f"{p}_curved_sep",
                f"{p}_curved_sep_um",
                f"{lab} 곡면 최소 간극 (µm)",
            )
            trace_plot(
                rows, cond, topic, f"{p}_flat_sep", f"{p}_flat_sep_um", f"{lab} 평면 최소 간극 (µm)"
            )
            trace_plot(
                rows,
                cond,
                topic,
                f"{p}_asperity",
                f"{p}_asperity_force_n",
                f"{lab} 돌기 접촉력 (N)",
            )


def setup_figures() -> None:
    """Dig-depth schematic and nominal gaps vs dig depth, slide size, one plot each."""

    import make_clearance_plan_figures as plan
    from matplotlib.patches import Circle, Polygon, Rectangle

    mag = 10.0
    fig, ax = plt.subplots(figsize=(4.4, 3.6))
    ax.add_patch(Circle((0, 0), plan.R_G, fill=False, lw=1.5, color="black"))
    hv = plan.HALF_VANE
    ax.add_patch(Rectangle((-hv, -9.4), 2 * hv, 18.8, color="0.80", lw=0))
    for side, name in ((1.0, "$B_S$"), (-1.0, "$B_D$")):
        ax.add_patch(
            Polygon(plan.drawn_piece(0.0, mag, side), closed=True, fc="none", ec="black", lw=1.5)
        )
        ax.add_patch(
            Polygon(
                plan.drawn_piece(100.0, mag, side),
                closed=True,
                fc="0.92",
                ec="black",
                lw=1.2,
                ls=(0, (4, 2.5)),
            )
        )
        ax.text(side * 6.0, 0.0, name, ha="center", va="center", fontsize=14)
    ax.plot([0], [0], "k+", ms=9, mew=1.3)
    ax.text(-0.2, -0.5, "$O_h$", ha="right", va="top", fontsize=13)
    ax.text(0, 9.7, "베인", ha="center", va="bottom", fontsize=12, fontfamily=KR)
    ax.text(
        9.2,
        4.0,
        "실선: 도면\n점선: $\\delta$ = 100 µm\n(간극·판 깊이\n 10배 과장)",
        ha="left",
        va="center",
        fontsize=11,
        fontfamily=KR,
    )
    ax.set_xlim(-9.0, 16.5)
    ax.set_ylim(-9.8, 11.2)
    ax.set_aspect("equal")
    ax.axis("off")
    save(fig, "setup", "dig_schematic")

    d = np.arange(0, 101, 10, dtype=float)
    fig, ax = plt.subplots(figsize=SIZE)
    ax.plot(d, plan.PLAY + 2 * d, "k-", marker="o", label="옆 방향 유격 $c_f + h_c$")
    ax.plot(d, plan.C_C + d, "k--", marker="s", mfc="white", label="곡면 공칭 간극 $c_c$")
    ax.plot(d, plan.C_F + d, "k:", marker="^", mfc="white", label="평면 간극 $c_f$")
    ax.set_xlabel(r"판 깊이 $\delta$ (µm)", fontfamily=KR)
    ax.set_ylabel("공칭 간극 (µm)", fontfamily=KR)
    ax.set_xticks(range(0, 101, 20))
    ax.set_ylim(0, 240)
    legend_above(ax, ncol=2)
    save(fig, "setup", "gaps_vs_dig")


def main() -> int:
    preflight.guard_results([CASES], label="analyse_clearance_study")
    style()
    setup_figures()
    rows = load()
    summ = summary(rows)
    write_summary(summ)
    write_traces(rows)
    figures(rows, summ)
    keys = [
        "in_attitude_p2p_deg",
        "out_attitude_p2p_deg",
        "in_ecx_p2p_um",
        "out_ecx_p2p_um",
        "in_curved_sep_min_um",
        "out_curved_sep_min_um",
        "in_flat_sep_min_um",
        "out_flat_sep_min_um",
        "in_curved_contact_pct",
        "out_curved_contact_pct",
        "in_flat_contact_pct",
        "out_flat_contact_pct",
        "in_asperity_mean_n",
        "out_asperity_mean_n",
        "rotor_ej_max_um",
        "bush_friction_w",
        "seal_friction_w",
        "journal_friction_w",
        "wall_s",
    ]
    print("case".ljust(24) + " ".join(k[:12].rjust(12) for k in keys))
    for s in sorted(summ, key=lambda s: (s["condition"], s["rpm"], s["dig_um"])):
        print(s["case"].ljust(24) + " ".join(f"{s[k]:12.3f}" for k in keys))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
