"""Figures for the merged R22 jet-study deck (2026-11-12), drawn at slide size.

    PYTHONPATH=src python scripts/merged_deck_figures.py

Post-processing only; reads results that already exist and writes ``results/merged_deck/``
(PNG + Tecplot .dat each):

* ``flow_parts_D_arc_product_d100``: discharge curved film, chamber end, product pressure,
  delta = 100 um, last analysed revolution, true crank angle (theta = 360 (f t mod 1)); total,
  pressure and squeeze parts from ``results/film_mass_error/cases/pc2_d100.npz``.
* ``rc_vs_delta``: coupling ratio R_c = |dp_o| / |dp_film| (95th percentile over the leak
  pulses), leak capped at the orifice limit, K_o = 0.2 GPa, from
  ``results/oil_pocket_compress/compare.csv``.
* ``trust_flat_suction``: share of frames whose flow direction can be trusted
  (|E| <= 0.1 |Q_end|) inside each film end's own rig jet window, minimum over the flat-film
  ends and over the suction curved-film ends, from ``results/film_mass_error/jet_windows.csv``.
* ``trust_D_arc_chamber``: the same share for the discharge curved film's chamber end, with the
  stored error E and with its Gumbel part E_G only.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.film9.io import point_zone, write_dat  # noqa: E402

OUT = ROOT / "results" / "merged_deck"
MASS = ROOT / "results" / "film_mass_error"
COMP = ROOT / "results" / "oil_pocket_compress"
FIGSIZE = (4.8, 3.0)
DELTAS = (0, 50, 80, 100)
COND = (("pc2", "제품압력", "s", "#c0392b"), ("seer_a", "SEER A", "o", "#1f6fb4"))
COND_KR = {"제품압력": "pc2", "SEER A": "seer_a"}


def _style():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    return plt


def _legend(ax, ncol=2):
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=ncol,
        frameon=False,
        prop={"family": "Malgun Gothic", "size": 9},
        columnspacing=1.0,
        handlelength=2.2,
    )


def flow_parts() -> None:
    d = np.load(MASS / "cases" / "pc2_d100.npz")
    t = d["t"]
    last = slice(len(t) - 720, len(t))
    theta = 360.0 * np.mod(t[last] * 60.0, 1.0)
    order = np.argsort(theta)
    th = theta[order]
    parts = {
        "전체": (d["out_curved__chamber_total"][last][order], "-", "black", 1.0),
        "압력 유동": (d["out_curved__chamber_P"][last][order], "--", "#1f6fb4", 1.0),
        "압착 유동": (d["out_curved__chamber_Q"][last][order], ":", "#8e44ad", 1.2),
    }
    plt = _style()
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    for name, (q, ls, col, lw) in parts.items():
        ax.plot(th, q, ls=ls, color=col, lw=lw, label=name)
    ax.set_yscale("symlog", linthresh=1.0e2, linscale=0.5)
    ax.set_ylim(-1.0e7, 1.0e7)
    ax.set_yticks([-1e6, -1e4, 0, 1e4, 1e6])
    ax.set_yticklabels([r"$-10^6$", r"$-10^4$", "0", r"$10^4$", r"$10^6$"])
    ax.minorticks_off()
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 90))
    ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontsize=11, fontfamily="Malgun Gothic")
    ax.set_ylabel(r"챔버 쪽 끝 유량 $\dot{m}$ (mg/s)", fontsize=10, fontfamily="Malgun Gothic")
    ax.tick_params(labelsize=10)
    ax.grid(alpha=0.25)
    _legend(ax, ncol=3)
    fig.savefig(OUT / "flow_parts_D_arc_product_d100.png", dpi=220)
    plt.close(fig)
    write_dat(
        OUT / "flow_parts_D_arc_product_d100.dat",
        ["theta_deg", "mdot_total_mg_s", "mdot_pressure_mg_s", "mdot_squeeze_mg_s"],
        [point_zone("product delta 100 um", [th, *(v[0] for v in parts.values())])],
        title="Discharge curved film chamber-end mass flow and its pressure and squeeze parts, "
        "product pressure, delta 100 um, last revolution, true crank angle, + into the chamber",
    )


def rc_vs_delta() -> None:
    rows = list(csv.DictReader(open(COMP / "compare.csv", encoding="utf-8-sig")))
    plt = _style()
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    zones = []
    for key, label, mk, col in COND:
        y = []
        for dlt in DELTAS:
            r = next(
                x
                for x in rows
                if x["condition_key"] == key
                and int(x["delta_um"]) == dlt
                and x["leak"] == "QLcap"
                and x["compressibility"] == "K0.2"
            )
            y.append(float(r["Rc_p95_reference"]))
        y = np.array(y)
        ax.plot(DELTAS, y, marker=mk, color=col, lw=1.3, ms=5, label=label)
        zones.append(point_zone(label, [np.array(DELTAS, float), y]))
    ax.axhline(0.1, color="0.35", ls="--", lw=0.9)
    ax.set_yscale("log")
    ax.set_ylim(0.01, 10)
    ax.set_xlim(-5, 105)
    ax.set_xticks(DELTAS)
    ax.set_xlabel(r"판 깊이 $\delta$ (µm)", fontsize=11, fontfamily="Malgun Gothic")
    ax.set_ylabel(r"결합 비 $R_c$ (95 백분위)", fontsize=10, fontfamily="Malgun Gothic")
    ax.tick_params(labelsize=10)
    ax.grid(alpha=0.25, which="both")
    _legend(ax)
    fig.savefig(OUT / "rc_vs_delta.png", dpi=220)
    plt.close(fig)
    write_dat(
        OUT / "rc_vs_delta.dat",
        ["delta_um", "Rc_p95"],
        zones,
        title="Coupling ratio |dp_o|/|dp_film|, 95th percentile over the leak pulses, leak capped "
        "at the orifice limit, K_o = 0.2 GPa (oil_pocket_compress/compare.csv)",
    )


def _windows() -> list[dict]:
    with open(MASS / "jet_windows.csv", encoding="utf-8-sig") as f:
        lines = [ln for ln in f if not ln.lstrip('"').startswith("#")]  # drop the comment row
    return [r for r in csv.DictReader(lines) if r["own_side_window"] == "True"]


def trust_flat_suction(rows: list[dict]) -> None:
    groups = (
        ("평면 막 네 끝", lambda r: "평면" in r["film"], "-"),
        ("흡입 곡면 두 끝", lambda r: r["film"] == "흡입 곡면", "--"),
    )
    plt = _style()
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    zones = []
    for gname, pick, ls in groups:
        for key, label, mk, col in COND:
            y = []
            for dlt in DELTAS:
                sel = [
                    float(r["reliable_share_of_frames"])
                    for r in rows
                    if COND_KR[r["condition"]] == key and int(r["delta_um"]) == dlt and pick(r)
                ]
                y.append(100.0 * min(sel))
            y = np.array(y)
            ax.plot(
                DELTAS,
                y,
                ls=ls,
                marker=mk,
                color=col,
                mfc=col if ls == "-" else "white",
                lw=1.3,
                ms=5,
                label=f"{gname}, {label}",
            )
            zones.append(point_zone(f"{gname} {label}", [np.array(DELTAS, float), y]))
    ax.set_ylim(90, 100.5)
    ax.set_xlim(-5, 105)
    ax.set_xticks(DELTAS)
    ax.set_xlabel(r"판 깊이 $\delta$ (µm)", fontsize=11, fontfamily="Malgun Gothic")
    ax.set_ylabel("방향 신뢰 프레임 (%)", fontsize=10, fontfamily="Malgun Gothic")
    ax.tick_params(labelsize=10)
    ax.grid(alpha=0.25)
    _legend(ax)
    fig.savefig(OUT / "trust_flat_suction.png", dpi=220)
    plt.close(fig)
    write_dat(
        OUT / "trust_flat_suction.dat",
        ["delta_um", "reliable_share_pct"],
        zones,
        title="Share of frames with |E| <= 0.1 |Q_end| inside the film end's own rig jet window "
        "(discharge 0-90 deg, suction 180-270 deg), minimum over the ends of the group, stored E",
    )


def trust_d_arc(rows: list[dict]) -> None:
    plt = _style()
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    zones = []
    for col_name, kind, ls in (
        ("reliable_share_of_frames", "저장된 $E$", "--"),
        ("gumbel_only_reliable_share_of_frames", "Gümbel 부분 $E_G$", "-"),
    ):
        for key, label, mk, col in COND:
            y = []
            for dlt in DELTAS:
                r = next(
                    x
                    for x in rows
                    if COND_KR[x["condition"]] == key
                    and int(x["delta_um"]) == dlt
                    and x["film"] == "토출 곡면"
                    and x["end"] == "챔버 쪽"
                )
                y.append(100.0 * float(r[col_name]))
            y = np.array(y)
            ax.plot(
                DELTAS,
                y,
                ls=ls,
                marker=mk,
                color=col,
                mfc=col if ls == "-" else "white",
                lw=1.3,
                ms=5,
                label=f"{kind}, {label}",
            )
            zones.append(point_zone(f"{col_name} {label}", [np.array(DELTAS, float), y]))
    ax.set_ylim(0, 105)
    ax.set_xlim(-5, 105)
    ax.set_xticks(DELTAS)
    ax.set_xlabel(r"판 깊이 $\delta$ (µm)", fontsize=11, fontfamily="Malgun Gothic")
    ax.set_ylabel("방향 신뢰 프레임 (%)", fontsize=10, fontfamily="Malgun Gothic")
    ax.tick_params(labelsize=10)
    ax.grid(alpha=0.25)
    _legend(ax)
    fig.savefig(OUT / "trust_D_arc_chamber.png", dpi=220)
    plt.close(fig)
    write_dat(
        OUT / "trust_D_arc_chamber.dat",
        ["delta_um", "reliable_share_pct"],
        zones,
        title="Discharge curved film chamber end, share of frames with |E| <= 0.1 |Q_end| inside "
        "0-90 deg, stored E (bookkeeping mismatch included) and Gumbel part E_G only",
    )


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    flow_parts()
    rc_vs_delta()
    rows = _windows()
    trust_flat_suction(rows)
    trust_d_arc(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
