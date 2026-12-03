"""Crank angle against the direction of the oil leaving each bush film, for the plate depth delta.

    PYTHONPATH=src python scripts/jet_direction.py

The rig footage shows a jet out of the bush into the discharge side at theta = 0-90 deg and into
the suction side at theta = 180-270 deg (user, 2026-10-29; ``film_flow_field.JET_WINDOWS``). The
plate depth delta (bush curved radius R_p - delta, flat d_f + delta) was introduced to make the
pressure (Poiseuille) flow from the 4 MPa crank side large enough to give jets in that direction.
This script checks, per film and per delta, which way the oil leaves the chamber end of the film.

Inputs (nothing is integrated, nothing is re-solved):

* chamber-end mass flow m = rho q B, q = U h / 2 - h^3/(12 mu) dp/ds in the wall frame of the
  piece, s + toward the chamber end (+ = out of the film into the chamber), 720 samples per
  revolution over 10 revolutions, grid 162 / 242, of the base runs: delta = 0, 10, 50, 100 um in
  ``results/fluctuation_diag/runs`` (the runs of slides 19-24) and 20-90 um in
  ``results/jet_direction/runs`` (``scripts/jet_direction_runs.py``, same protocol). Depths whose
  run is missing are left out.
* ``results/inertia_map_q/frames/<cond>_dig<d>_base.npz`` (0, 10, 50, 100 um only): the pressure
  part of that flow and the end and minimum gaps, from the replay of those runs.
* ``results/inertia_map_q/<cond>/d<d>/map_S_arc.npz``: gap h(s) of the suction curved film.
* ``results/clearance_study/cases/<cond>_3600rpm_dig<d>/orbit.npz``: minimum curved film of each
  piece, last of 4 revolutions, 180 samples, delta = 0-100 um every 10 um (positions only).

theta is the true crank angle omega t (as slides 19-24, not the 5.96 deg-low diagnosis angle).
Outputs ``results/jet_direction/``: figures (PNG) with Tecplot .dat beside each, summary.json.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.film9.io import point_zone, write_dat  # noqa: E402

FRAMES = ROOT / "results" / "inertia_map_q" / "frames"
RUN_DIRS = (
    ROOT / "results" / "fluctuation_diag" / "runs",
    ROOT / "results" / "jet_direction" / "runs",
)
MAPS = ROOT / "results" / "inertia_map_q"
SWEEP = ROOT / "results" / "clearance_study" / "cases"
OUT = ROOT / "results" / "jet_direction"
RPM = 3600.0
OMEGA = 2.0 * math.pi * RPM / 60.0
PER_REV = 720
ALL_DIGS = tuple(range(0, 101, 10))
FRAME_DIGS = (0, 10, 50, 100)
DIGS: tuple[int, ...] = FRAME_DIGS  # set in main() to the depths with runs under both conditions
SWEEP_DIGS = tuple(range(0, 101, 10))
CONDITIONS = (("seer_a", "SEER_A", "SEER A"), ("pc2", "product", "제품압력"))
#: rig-footage jet windows (deg): discharge piece films, suction piece films
WINDOW = {"D": (0.0, 90.0), "S": (180.0, 270.0)}
FILM_LABEL = {
    "D_arc": "토출 곡면",
    "S_arc": "흡입 곡면",
    "D_flat": "토출 평면",
    "S_flat": "흡입 평면",
}
RUN_FILM = {"D_arc": "out_curved", "S_arc": "in_curved", "D_flat": "out_flat", "S_flat": "in_flat"}
PROFILE_THETA = 225.0
FIGSIZE = (4.8, 3.0)


def _style():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    return plt


def run_path(cond: str, dig: int) -> Path | None:
    for folder in RUN_DIRS:
        path = folder / f"{cond}_dig{dig:03d}_base.npz"
        if path.exists():
            return path
    return None


def available_digs() -> tuple[int, ...]:
    return tuple(d for d in ALL_DIGS if all(run_path(c, d) is not None for c, _, _ in CONDITIONS))


def load(cond: str, dig: int, film: str) -> dict[str, np.ndarray]:
    """Chamber-end flow of one film, (revolution, sample) arrays in mg/s, columns by theta.

    The flow is the run's own (``fluctuation_diag._film_ends``); the replay frames, where they
    exist, add its pressure part and the gaps (identical flow, checked to 1e-15)."""

    r = np.load(run_path(cond, dig))
    t = r["t"]
    if t.size % PER_REV:
        raise ValueError(f"{cond} {dig}: {t.size} samples is not whole revolutions")
    revs = t.size // PER_REV
    theta = np.degrees(OMEGA * t[:PER_REV]) % 360.0
    order = np.argsort(theta)

    def grid(a: np.ndarray) -> np.ndarray:
        return a.reshape(revs, PER_REV)[:, order]

    m = grid(r[f"{RUN_FILM[film]}_chamber"])  # mg/s
    nan = np.full_like(m, np.nan)
    out = {"theta": theta[order], "m": m, "m_pressure": nan, "h_end": nan, "h_min": nan}
    frames = FRAMES / f"{cond}_dig{dig:03d}_base.npz"
    if dig in FRAME_DIGS and frames.exists():
        f = np.load(frames)
        if not np.allclose(f["t"], t):
            raise ValueError(f"{frames.name} is not the replay of {cond} {dig}")
        out["m_pressure"] = grid(f[f"{film}__chamber_mdot_pressure"] * 1.0e6)
        out["h_end"] = grid(f[f"{film}__chamber_h"] * 1.0e6)
        out["h_min"] = grid(f[f"{film}__h_min_all"] * 1.0e6)
    out.update(dt=float(np.mean(np.diff(t))), revs=revs)
    return out


def window_stats(d: dict, film: str) -> dict[str, float]:
    lo, hi = WINDOW[film[0]]
    w = (d["theta"] >= lo) & (d["theta"] < hi)
    m, mp = d["m"][:, w], d["m_pressure"][:, w]
    per_rev = np.sum(m, axis=1) * d["dt"]  # mg per revolution inside the window
    per_rev_p = np.sum(mp, axis=1) * d["dt"]
    median = np.median(d["m"], axis=0)[w]
    agree = np.mean(np.sign(m) == np.sign(median)[None, :])
    return {
        "window_deg": [lo, hi],
        "share_frames_into_chamber": float(np.mean(m > 0.0)),
        "median_mdot_mg_s": float(np.median(m)),
        "mass_into_chamber_per_rev_mg": float(np.mean(per_rev)),
        "mass_per_rev_min_mg": float(np.min(per_rev)),
        "mass_per_rev_max_mg": float(np.max(per_rev)),
        "pressure_part_per_rev_mg": float(np.mean(per_rev_p)),
        "revolution_sign_agreement": float(agree),
        "h_end_median_um": float(np.median(d["h_end"][:, w])),
        "h_min_median_um": float(np.median(d["h_min"][:, w])),
        "max_abs_mdot_mg_s": float(np.max(np.abs(m))),
    }


def signed_log(m: np.ndarray) -> np.ndarray:
    return np.sign(m) * np.log10(1.0 + np.abs(m))  # m in mg/s, 1 mg/s reference


def figure_direction(film: str, data: dict, decades: int = 6) -> None:
    """Rows: condition x delta. Colour: phase median of the chamber-end flow, signed log.

    ``decades``: colour range +-10^decades mg/s (6 for the curved films, 3 for the flat films,
    whose flow is a few tens of mg/s and would vanish on the curved scale)."""

    plt = _style()
    rows, labels, zones = [], [], []
    theta = None
    for cond, _, label in CONDITIONS:
        for dig in DIGS:
            d = data[(cond, dig, film)]
            theta = d["theta"]
            med = np.median(d["m"], axis=0)
            rows.append(signed_log(med))
            labels.append(
                f"{label}  {dig}"
                if dig == DIGS[0]
                else (f"{dig}" if dig % 20 == 0 or len(DIGS) <= 5 else "")
            )
            zones.append(point_zone(f"{label} delta {dig} um", [theta, med]))
        if cond == CONDITIONS[0][0]:
            rows.append(np.full_like(rows[-1], np.nan))
            labels.append("")
    img = np.array(rows)
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    step = theta[1] - theta[0]
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("white")
    im = ax.imshow(
        np.ma.masked_invalid(img),
        aspect="auto",
        cmap=cmap,
        vmin=-float(decades),
        vmax=float(decades),
        extent=(theta[0] - step / 2, theta[-1] + step / 2, len(rows) - 0.5, -0.5),
        interpolation="nearest",
    )
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(labels, fontsize=9 if len(DIGS) <= 5 else 8)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 45))
    ax.tick_params(axis="x", labelsize=10)
    ax.set_xlabel(r"$\theta$ (°)", fontsize=11)
    ax.set_ylabel(r"$\delta$ (µm)", fontsize=11)
    lo, hi = WINDOW[film[0]]
    # rig jet window as a bar above the axes, outside the data
    ax.plot([lo, hi], [-1.05, -1.05], color="black", lw=4, clip_on=False, solid_capstyle="butt")
    right = hi < 180.0  # label on the free side of the bar
    ax.text(
        hi + 4 if right else lo - 4,
        -1.05,
        "실험 제트 구간",
        fontsize=9,
        va="center",
        ha="left" if right else "right",
        fontfamily="Malgun Gothic",
        clip_on=False,
    )
    cb = fig.colorbar(im, ax=ax, pad=0.02, aspect=18)
    step_tick = 2 if decades > 3 else 1
    ticks = list(range(-decades, decades + 1, step_tick))
    cb.set_ticks(ticks)
    cb.set_ticklabels(
        [("−" if v < 0 else "+" if v > 0 else "") + (f"$10^{abs(v)}$" if v else "0") for v in ticks]
    )
    cb.ax.tick_params(labelsize=9)
    cb.set_label(
        r"$\dot m$ (mg/s): $+$ 챔버로, $-$ 크랭크 쪽", fontsize=9, fontfamily="Malgun Gothic"
    )
    fig.savefig(OUT / f"direction_{film}.png", dpi=220)
    plt.close(fig)
    write_dat(
        OUT / f"direction_{film}.dat",
        ["theta_deg", "mdot_chamber_end_median_mg_s"],
        zones,
        title=f"{film}: chamber-end oil mass flow, median over 10 revolutions (+ into the "
        f"chamber), 3600 rpm, true crank angle omega t",
    )


def figure_window_mass(stats: dict, kind: str = "arc") -> None:
    """Oil out of the chamber end inside the rig jet window against delta, ``kind`` arc or flat."""

    plt = _style()
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    style = {"seer_a": ("o", "#1f6fb4"), "pc2": ("s", "#c0392b")}
    zones = []
    for film, ls in ((f"D_{kind}", "-"), (f"S_{kind}", "--")):
        for cond, _, label in CONDITIONS:
            y = np.array([stats[cond][str(d)][film]["mass_into_chamber_per_rev_mg"] for d in DIGS])
            mk, col = style[cond]
            lo, hi = WINDOW[film[0]]
            ax.plot(
                DIGS,
                y,
                ls=ls,
                marker=mk,
                color=col,
                ms=5,
                lw=1.3,
                mfc=col if film.startswith("D") else "white",
                label=f"{FILM_LABEL[film]} {lo:.0f}–{hi:.0f}°, {label}",
            )
            zones.append(point_zone(f"{film} {label}", [np.array(DIGS, float), y]))
    if kind == "arc":
        ax.set_yscale("symlog", linthresh=0.1, linscale=0.6)
        ax.set_ylim(-1.0, 3.0e3)
    else:  # flat films: tenths of a mg, linear
        ax.set_ylim(-0.1, 0.2)
    ax.axhline(0.0, color="black", lw=0.8)
    ax.set_xticks(range(0, 101, 20) if len(DIGS) > 5 else DIGS)
    ax.set_xlim(-5, 105)
    ax.set_xlabel(r"$\delta$ (µm)", fontsize=11)
    ax.set_ylabel("구간 안 챔버로 나간 오일 (mg/회전)", fontsize=10, fontfamily="Malgun Gothic")
    ax.tick_params(labelsize=10)
    ax.grid(alpha=0.25)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=2,
        frameon=False,
        fontsize=8.5,
        columnspacing=1.0,
        handlelength=2.2,
    )
    stem = "window_mass" if kind == "arc" else "window_mass_flat"
    fig.savefig(OUT / f"{stem}.png", dpi=220)
    plt.close(fig)
    write_dat(
        OUT / f"{stem}.dat",
        ["delta_um", "mass_into_chamber_per_rev_mg"],
        zones,
        title=f"Oil out of the {kind} film chamber end inside the rig jet window, mean of 10 "
        f"revolutions (+ into the chamber); D_{kind} 0-90 deg, S_{kind} 180-270 deg, 3600 rpm",
    )


def sweep_throat(kind: str = "curved") -> dict:
    """Minimum film of each piece inside its jet window, sweep; ``kind`` curved or flat."""

    out: dict = {}
    for cond, _, _ in CONDITIONS:
        rows = []
        for dig in SWEEP_DIGS:
            o = np.load(SWEEP / f"{cond}_3600rpm_dig{dig:03d}" / "orbit.npz")
            th = np.degrees(o["crank_angle_rad"]) % 360.0
            wd = (th >= WINDOW["D"][0]) & (th < WINDOW["D"][1])
            ws = (th >= WINDOW["S"][0]) & (th < WINDOW["S"][1])
            hd, hs = o[f"out_{kind}_film_m"] * 1e6, o[f"in_{kind}_film_m"] * 1e6
            rows.append([dig, np.median(hd[wd]), hd[wd].max(), np.median(hs[ws]), hs[ws].max()])
        out[cond] = np.array(rows, dtype=float)
    return out


def figure_throat(throat: dict, kind: str = "curved") -> None:
    name = {"curved": "곡면", "flat": "평면"}[kind]
    plt = _style()
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    style = {"seer_a": ("o", "#1f6fb4"), "pc2": ("s", "#c0392b")}
    zones = []
    for cond, _, label in CONDITIONS:
        a = throat[cond]
        mk, col = style[cond]
        ax.plot(
            a[:, 0],
            a[:, 1],
            "-",
            marker=mk,
            color=col,
            ms=4.5,
            lw=1.3,
            label=f"토출 {name} 0–90°, {label}",
        )
        ax.plot(
            a[:, 0],
            a[:, 3],
            "--",
            marker=mk,
            color=col,
            ms=4.5,
            lw=1.3,
            mfc="white",
            label=f"흡입 {name} 180–270°, {label}",
        )
        zones.append(point_zone(label, [a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4]]))
    if kind == "curved":
        ax.set_yscale("log")
        ax.set_ylim(0.03, 300)
    else:
        ax.set_ylim(0.0, 4.0)
    ax.set_xlim(-5, 105)
    ax.set_xticks(range(0, 101, 20))
    ax.set_xlabel(r"$\delta$ (µm)", fontsize=11)
    ax.set_ylabel(r"최소 간극 $h_\min$ 중앙값 (µm)", fontsize=10, fontfamily="Malgun Gothic")
    ax.tick_params(labelsize=10)
    ax.grid(alpha=0.25, which="major")
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=2,
        frameon=False,
        fontsize=8.5,
        columnspacing=1.0,
        handlelength=2.2,
    )
    stem = "throat_vs_delta" if kind == "curved" else "flat_gap_vs_delta"
    fig.savefig(OUT / f"{stem}.png", dpi=220)
    plt.close(fig)
    tag = "arc" if kind == "curved" else "flat"
    write_dat(
        OUT / f"{stem}.dat",
        [
            "delta_um",
            f"hmin_D_{tag}_0_90_median_um",
            f"hmin_D_{tag}_0_90_max_um",
            f"hmin_S_{tag}_180_270_median_um",
            f"hmin_S_{tag}_180_270_max_um",
        ],
        zones,
        title=f"Minimum {kind} film inside the rig jet windows, plate-depth sweep (last of 4 "
        "revolutions, 180 samples), 3600 rpm; 0.05 um is the contact floor of the solver",
    )


def figure_profile() -> dict:
    """Gap along the suction curved film at theta = 225 deg (middle of its jet window)."""

    plt = _style()
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    colours = {0: "#4c4c4c", 50: "#e08a00", 100: "#c0392b"}
    zones, info = [], {}
    for dig, col in colours.items():
        m = np.load(MAPS / "product" / f"d{dig:03d}" / "map_S_arc.npz")
        k = int(np.argmin(np.abs(m["theta_deg"] - PROFILE_THETA)))
        ok = np.isfinite(m["s"][k])
        s, h, p = m["s"][k][ok] * 1e3, m["h"][k][ok] * 1e6, m["p"][k][ok] * 1e-6
        j = int(np.argmin(h))
        info[str(dig)] = {
            "theta_deg": float(m["theta_deg"][k]),
            "h_recess_end_um": float(h[0]),
            "h_chamber_end_um": float(h[-1]),
            "h_throat_um": float(h[j]),
            "s_throat_mm": float(s[j]),
            "p_recess_end_MPa": float(p[0]),
            "p_chamber_end_MPa": float(p[-1]),
        }
        ax.plot(s, h, color=col, lw=1.4, label=f"δ = {dig} µm")
        zones.append(point_zone(f"delta {dig} um", [s, h, p]))
    ax.set_yscale("log")
    ax.set_ylim(0.2, 150)
    ax.set_xlabel(
        r"$s$ (mm): $-$ 크랭크 쪽, $+$ 흡입 챔버 쪽", fontsize=10, fontfamily="Malgun Gothic"
    )
    ax.set_ylabel(r"$h$ (µm)", fontsize=11)
    ax.tick_params(labelsize=10)
    ax.grid(alpha=0.25, which="major")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=9)
    fig.savefig(OUT / "suction_gap_profile.png", dpi=220)
    plt.close(fig)
    write_dat(
        OUT / "suction_gap_profile.dat",
        ["s_mm", "h_um", "p_MPa"],
        zones,
        title=f"Suction curved film along s (+ toward the chamber end), product pressure, "
        f"theta = {PROFILE_THETA:g} deg, last revolution of the 10-revolution base run",
    )
    return info


def figure_lift() -> dict:
    """Steady 1-D Reynolds estimate: the suction curved film of theta = 225 deg lifted evenly.

    q = (U/2 int 12 mu/h^2 ds - (p_chamber - p_recess)) / int 12 mu/h^3 ds, constant along s
    (no squeeze, no cavitation), + into the chamber. The solver's own gap and wall speed of the
    frame are used; only the even lift is added. An estimate of how far the piece must leave its
    curved face for the crank-side pressure to beat the drag of the hole wall, not a solver result.
    """

    from mochi.common.oil import LUBRICANT_VISCOSITY_PA_S as mu
    from mochi.common.oil import OIL, OIL_TEMPERATURE_C, density_kg_m3

    rho = density_kg_m3(OIL_TEMPERATURE_C, OIL)
    height = float(np.load(FRAMES / "pc2_dig000_base.npz")["height_m"])
    lifts = np.arange(0.0, 20.01, 0.5)
    plt = _style()
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    colours = {0: "#4c4c4c", 50: "#e08a00", 100: "#c0392b"}
    zones, info = [], {}
    for dig, col in colours.items():
        m = np.load(MAPS / "product" / f"d{dig:03d}" / "map_S_arc.npz")
        k = int(np.argmin(np.abs(m["theta_deg"] - PROFILE_THETA)))
        ok = np.isfinite(m["s"][k])
        s, h0, p = m["s"][k][ok], m["h"][k][ok], m["p"][k][ok]
        u = float(np.median(m["U"][k][ok]))
        mdot = []
        for lift in lifts:
            h = h0 + lift * 1e-6
            i3 = np.trapezoid(12.0 * mu / h**3, s)
            i2 = np.trapezoid(12.0 * mu / h**2, s)
            q = (0.5 * u * i2 - (p[-1] - p[0])) / i3
            mdot.append(q * rho * height * 1e6)
        mdot = np.array(mdot)
        up = np.flatnonzero((mdot[:-1] <= 0.0) & (mdot[1:] > 0.0))  # mdot dips before it rises
        if up.size:
            j = int(up[-1])
            cross = float(lifts[j] - mdot[j] * (lifts[j + 1] - lifts[j]) / (mdot[j + 1] - mdot[j]))
        else:
            cross = float("nan")
        info[str(dig)] = {
            "U_m_s": u,
            "lift_for_zero_flow_um": cross,
            "mdot_at_lift_um": {f"{v:g}": float(np.interp(v, lifts, mdot)) for v in (0, 5, 10, 20)},
        }
        ax.plot(lifts, mdot, color=col, lw=1.4, label=f"δ = {dig} µm")
        zones.append(point_zone(f"delta {dig} um", [lifts, mdot]))
    ax.set_yscale("symlog", linthresh=10.0, linscale=0.6)
    ax.axhline(0.0, color="black", lw=0.8)
    ax.set_xlim(0, 20)
    ax.set_ylim(-30, 3e3)
    ax.set_xlabel(r"곡면 들림 $\Delta h$ (µm)", fontsize=10, fontfamily="Malgun Gothic")
    ax.set_ylabel(r"$\dot m$ (mg/s): $+$ 흡입 챔버로", fontsize=10, fontfamily="Malgun Gothic")
    ax.tick_params(labelsize=10)
    ax.grid(alpha=0.25, which="major")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=9)
    fig.savefig(OUT / "suction_lift_estimate.png", dpi=220)
    plt.close(fig)
    write_dat(
        OUT / "suction_lift_estimate.dat",
        ["lift_um", "mdot_mg_s"],
        zones,
        title=f"Suction curved film, product pressure, theta = {PROFILE_THETA:g} deg, gap lifted "
        f"evenly: steady 1-D Reynolds flow (no squeeze), + into the suction chamber; estimate",
    )
    return info


def figure_flat_parts(data: dict, cond: str = "pc2", dig: int = 100) -> dict:
    """Chamber-end flow of both flat films over the last revolution, total and pressure part."""

    plt = _style()
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    colours = {"D_flat": "#c0392b", "S_flat": "#1f6fb4"}
    zones, info = [], {}
    for film, col in colours.items():
        d = data[(cond, dig, film)]
        th, m, mp = d["theta"], d["m"][-1], d["m_pressure"][-1]
        ax.plot(th, m, color=col, lw=1.4, label=f"{FILM_LABEL[film]} 전체")
        ax.plot(th, mp, color=col, lw=1.2, ls="--", label=f"{FILM_LABEL[film]} 압력 유동")
        zones.append(point_zone(film, [th, m, mp, m - mp]))
        info[film] = {
            "max_abs_total_mg_s": float(np.max(np.abs(m))),
            "max_abs_pressure_mg_s": float(np.max(np.abs(mp))),
            "rms_pressure_over_rms_total": float(np.sqrt(np.mean(mp**2) / np.mean(m**2))),
        }
    ax.set_yscale("symlog", linthresh=0.1, linscale=0.6)
    ax.axhline(0.0, color="black", lw=0.8)
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 45))
    ax.set_ylim(-300, 300)
    ax.set_xlabel(r"$\theta$ (°)", fontsize=11)
    ax.set_ylabel(r"$\dot m$ (mg/s): $+$ 챔버로", fontsize=10, fontfamily="Malgun Gothic")
    ax.tick_params(labelsize=10)
    ax.grid(alpha=0.25, which="major")
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=2,
        frameon=False,
        fontsize=8.5,
        columnspacing=1.0,
        handlelength=2.2,
    )
    fig.savefig(OUT / "flat_flow_parts.png", dpi=220)
    plt.close(fig)
    write_dat(
        OUT / "flat_flow_parts.dat",
        ["theta_deg", "mdot_total_mg_s", "mdot_pressure_mg_s", "mdot_shear_mg_s"],
        zones,
        title=f"Flat films, chamber-end mass flow and its pressure part, {cond} delta {dig} um, "
        f"last revolution, + into the chamber",
    )
    return info


def flat_required_gap() -> dict:
    """Uniform gap h at which the crank-side pressure flow beats the vane drag on the suction flat:
    U h/2 + h^3 (p_recess - p_chamber)/(12 mu L) = 0  ->  h^2 = 6 mu L |U| / (p_recess - p_ch),
    over the suction jet window (U < 0 there). Solver's own U, L and end pressures; estimate."""

    from mochi.common.oil import LUBRICANT_VISCOSITY_PA_S as mu

    out = {}
    for cond_dir in ("product", "SEER_A"):
        m = np.load(MAPS / cond_dir / "d100" / "map_S_flat.npz")
        th = m["theta_deg"]
        lo, hi = WINDOW["S"]
        need = []
        for k in np.flatnonzero((th >= lo + 10.0) & (th <= hi - 10.0)):  # away from U = 0
            ok = np.isfinite(m["s"][k])
            s, p, u = m["s"][k][ok], m["p"][k][ok], float(np.median(m["U"][k][ok]))
            dp = p[0] - p[-1]
            if dp > 0 and u < 0:
                need.append(math.sqrt(6.0 * mu * (s[-1] - s[0]) * abs(u) / dp) * 1e6)
        out[cond_dir] = {"min_um": float(np.min(need)), "max_um": float(np.max(need))}
    return out


def main() -> int:
    global DIGS
    OUT.mkdir(parents=True, exist_ok=True)
    DIGS = available_digs()
    print("depths with runs:", DIGS)
    data, stats = {}, {}
    for cond, _, _ in CONDITIONS:
        stats[cond] = {}
        for dig in DIGS:
            stats[cond][str(dig)] = {}
            for film in FILM_LABEL:
                d = load(cond, dig, film)
                data[(cond, dig, film)] = d
                stats[cond][str(dig)][film] = window_stats(d, film)
    for film in ("D_arc", "S_arc"):
        figure_direction(film, data)
    for film in ("D_flat", "S_flat"):
        figure_direction(film, data, decades=3)
    figure_window_mass(stats)
    figure_window_mass(stats, "flat")
    throat = sweep_throat()
    figure_throat(throat)
    flat_gap = sweep_throat("flat")
    figure_throat(flat_gap, "flat")
    profile = figure_profile()
    lift = figure_lift()
    flat_parts = figure_flat_parts(data)
    flat_need = flat_required_gap()
    summary = {
        "windows_deg": WINDOW,
        "rpm": RPM,
        "theta": "true crank angle omega t",
        "window_stats": stats,
        "sweep_throat_um": {
            c: {
                "delta_um": a[:, 0].tolist(),
                "D_arc_0_90_median": a[:, 1].tolist(),
                "D_arc_0_90_max": a[:, 2].tolist(),
                "S_arc_180_270_median": a[:, 3].tolist(),
                "S_arc_180_270_max": a[:, 4].tolist(),
            }
            for c, a in throat.items()
        },
        "sweep_flat_gap_um": {
            c: {
                "delta_um": a[:, 0].tolist(),
                "D_flat_0_90_median": a[:, 1].tolist(),
                "S_flat_180_270_median": a[:, 3].tolist(),
            }
            for c, a in flat_gap.items()
        },
        "suction_profile_product": profile,
        "suction_lift_estimate_product": lift,
        "flat_flow_parts_product_d100": flat_parts,
        "suction_flat_required_gap_um_d100": flat_need,
    }
    (OUT / "summary.json").write_text(
        json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8"
    )
    for cond, _, label in CONDITIONS:
        for dig in DIGS:
            for film in FILM_LABEL:
                s = stats[cond][str(dig)][film]
                into = s["share_frames_into_chamber"] * 100
                print(
                    f"{label:5s} {dig:3d} {film:6s} into {into:5.1f}% "
                    f"mass/rev {s['mass_into_chamber_per_rev_mg']:+9.3f} "
                    f"({s['mass_per_rev_min_mg']:+.3f}..{s['mass_per_rev_max_mg']:+.3f}) "
                    f"P {s['pressure_part_per_rev_mg']:+9.3f} "
                    f"agree {s['revolution_sign_agreement']:.2f} "
                    f"hmin {s['h_min_median_um']:.2f} hend {s['h_end_median_um']:.2f}"
                )
    print(json.dumps({"profile": profile, "lift": lift}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
