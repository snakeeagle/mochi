"""Tables, figures and verdicts of the fluctuation diagnosis (docs/FLUCTUATION_DIAGNOSIS_SPEC.md).

Reads ``results/fluctuation_diag/runs/*.npz`` written by ``fluctuation_diag.py`` and writes
``indicators.csv``, ``H1_numerics.csv``, ``H2_dynamics.csv``, ``H3_contact.csv``,
``H4_cavitation.csv``, ``bounce.csv``, ``summary.json`` and ``fig/`` (one plot per file, each with a
.dat). ``report.md`` is written by hand from these.

The thresholds are the specification's defaults and are not tuned to the result. Heavy use is made
of the specification's own definitions; where a definition had to be made concrete, the choice is
written next to it and repeated in the report.
"""

from __future__ import annotations

import csv
import json
import math
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.signal import coherence, find_peaks, hilbert

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]

import run_clearance_study as rcs  # noqa: E402

import mochi.film9.dynamics as dyn  # noqa: E402
from mochi.common import frames  # noqa: E402
from mochi.common.films import film_thicknesses_m, flat_contact_length_m  # noqa: E402
from mochi.common.geometry import RotaryGeometry  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402

OUT = ROOT / "results" / "fluctuation_diag"
RUNS = OUT / "runs"
FIG = OUT / "fig"
CONDITIONS = {"seer_a": "SEER A", "pc2": "제품압력"}
DIGS = (0, 10, 50, 100)
FLUCTUATING = (50, 100)
RPM = 3600
# The specification's default 20 f_c cuts through the first spectral lobe of the single, repeating
# pulse at top dead centre, which reaches about 40 f_c at every depth including the drawing shape:
# f_fl then lands on the cut itself (21 f_c). Section 2.3 allows moving it, reported, on all cases.
F_CUT_ORDERS = 40.0
F_CUT_DEFAULT_ORDERS = 20.0
PRIMARY = "out_curved_chamber"
ENDS = tuple(
    f"{p}_{k}_{e}" for p in ("in", "out") for k in ("curved", "flat") for e in ("recess", "chamber")
)
DOF = ("e_jx", "e_jy", "dphi_r", "x_in", "y_in", "phi_in", "x_out", "y_out", "phi_out")
CONTACT_M = 4.0 * 0.53e-6


def load(name: str) -> dict | None:
    path = RUNS / f"{name}.npz"
    if not path.exists():
        return None
    with np.load(path, allow_pickle=True) as z:
        return {k: z[k] for k in z.files}


def spectrum(q: np.ndarray, fs: float) -> tuple[np.ndarray, np.ndarray]:
    amp = np.abs(np.fft.rfft(q - q.mean())) / q.size
    return np.fft.rfftfreq(q.size, 1.0 / fs), amp


def high_pass(q: np.ndarray, fs: float, f_cut: float) -> np.ndarray:
    coeffs = np.fft.rfft(q - q.mean())
    coeffs[np.fft.rfftfreq(q.size, 1.0 / fs) <= f_cut] = 0.0
    return np.fft.irfft(coeffs, q.size)


def indicators(q: np.ndarray, per_rev: int, fc: float, cut: float = F_CUT_ORDERS) -> dict:
    """The five indicators of section 2.3, for one flow signal over whole cycles."""

    fs = per_rev * fc
    cycles = q.size // per_rev
    table = q[: cycles * per_rev].reshape(cycles, per_rev)
    phase = table.mean(axis=0)
    rest = table - phase
    denom = math.sqrt(float(np.mean((phase - phase.mean()) ** 2)))
    ccv = math.sqrt(float(np.mean(rest**2))) / denom if denom > 0 else float("nan")
    f_cut = cut * fc
    hf_signal = high_pass(q, fs, f_cut)
    total = math.sqrt(float(np.mean((q - q.mean()) ** 2)))
    hf = math.sqrt(float(np.mean(hf_signal**2))) / total if total > 0 else float("nan")
    freq, amp = spectrum(q, fs)
    band = freq > f_cut
    f_fl = float(freq[band][int(np.argmax(amp[band]))])
    envelope = np.abs(hilbert(hf_signal))
    threshold = 3.0 * float(np.median(envelope))
    mask = envelope > threshold
    fold = mask[: cycles * per_rev].reshape(cycles, per_rev).mean(axis=0)
    return {
        "ccv": ccv,
        "hf": hf,
        "f_fl": f_fl,
        "f_fl_orders": f_fl / fc,
        "hf_signal": hf_signal,
        "envelope": envelope,
        "threshold": threshold,
        "mask": mask,
        "fold": fold,
        "windows": windows_text(fold, per_rev),
        "phase": phase,
        "freq": freq,
        "amp": amp,
    }


def windows_text(fold: np.ndarray, per_rev: int, share: float = 0.5) -> str:
    """Crank-angle ranges where the envelope is over its threshold in at least half the cycles."""

    on = fold >= share
    if not on.any():
        return "없음"
    edges = np.flatnonzero(np.diff(np.r_[False, on, False].astype(int)))
    parts = []
    for a, b in zip(edges[::2], edges[1::2], strict=True):
        if b - a >= per_rev // 180:  # at least 2 deg
            parts.append(f"{a * 360.0 / per_rev:.0f}–{b * 360.0 / per_rev:.0f}")
    return ", ".join(parts) if parts else "없음"


def onset_deg(fold: np.ndarray, per_rev: int) -> float | None:
    """Start of the longest fluctuation window on the circle (half the cycles over threshold)."""

    on = fold >= 0.5
    if not on.any():
        return None
    if on.all():
        return 0.0
    start = int(np.flatnonzero(~on)[0])
    roll = np.roll(on, -start)
    edge = np.flatnonzero(np.diff(np.r_[False, roll, False].astype(int)))
    lengths = edge[1::2] - edge[::2]
    first = edge[::2][int(np.argmax(lengths))]
    return ((first + start) % per_rev) * 360.0 / per_rev


def within(events: np.ndarray, times: np.ndarray, tol: float) -> np.ndarray:
    """For each time, whether an event lies within +-tol."""

    if events.size == 0:
        return np.zeros(times.shape, dtype=bool)
    idx = np.searchsorted(events, times)
    left = np.abs(times - events[np.clip(idx - 1, 0, events.size - 1)])
    right = np.abs(times - events[np.clip(idx, 0, events.size - 1)])
    return np.minimum(left, right) <= tol


def peaks_of(ind: dict) -> np.ndarray:
    peaks, _ = find_peaks(ind["envelope"], height=ind["threshold"])
    return peaks


def periodicity(run: dict, per_rev: int = 180) -> dict:
    """Largest position change between revolutions (spec 2.2): by revolution, for the 9 DOF."""

    y = run["coarse_y"]
    revs = y.shape[1] // per_rev
    table = y[:, : revs * per_rev].reshape(9, revs, per_rev)
    diff = np.abs(np.diff(table, axis=1))
    lengths = diff[[0, 1, 3, 4, 6, 7]].max(axis=(0, 2)) * 1e6
    angles = np.degrees(diff[[2, 5, 8]].max(axis=(0, 2)))
    ok = (lengths <= 0.05) & (angles <= 1.0e-4)
    return {
        "um_by_rev": lengths,
        "deg_by_rev": angles,
        "first_ok_rev": int(np.argmax(ok)) + 2 if ok.any() else None,
        "last_um": float(lengths[-1]),
        "last_deg": float(angles[-1]),
    }


def separations(run: dict, dig: int) -> dict[str, np.ndarray]:
    """True separations (um) of the four films, with the solver's definitions."""

    bush = rcs.dug_bush(dig)
    geometry = replace(RotaryGeometry.default(), frequency_hz=RPM / 60.0)
    omega = geometry.angular_speed_rad_s
    throw, lever = geometry.eccentricity_m, geometry.cutout_offset_m
    gap_c = geometry.cutout_radius_m - bush.piece_outer_radius_m
    gap_f, _ = film_thicknesses_m(geometry, bush)
    half_arc = bush.half_arc_rad()
    full = dyn.full_flat_contact_length_m(bush)
    shift = bush.piece_shift_m
    y, t = run["y"], run["t"]
    out = {k: np.zeros(t.size) for k in ("in_curved", "in_flat", "out_curved", "out_flat")}
    for j, tj in enumerate(t):
        theta = float(omega * tj)
        phi = dyn._reference_attitude(geometry, theta)[0] + y[2, j]
        pin = frames.crank_pin_position(throw, theta)
        bore = frames.BodyState(pin[0] + y[0, j], pin[1] + y[1, j], phi, 0.0, 0.0, 0.0)
        (gx, gy), _ = frames.groove_centre(bore, lever)
        length = flat_contact_length_m(geometry, theta, bush)
        for side, ix, iy, ip, name in ((1.0, 3, 4, 5, "in"), (-1.0, 6, 7, 8, "out")):
            ex, ey = y[ix, j] - gx, y[iy, j] - gy
            center = frames.face_centre_angle(side, y[ip, j])
            lo, hi = dyn.rotor_land_interval(phi, side)
            b0, b1 = max(lo, center - half_arc), min(hi, center + half_arc)
            beta = np.linspace(b0, b1, 121)
            out[f"{name}_curved"][j] = np.min(frames.curved_gap(beta, ex, ey, gap_c)) * 1e6
            tilt = frames.flat_tilt(side, y[ip, j])
            approach = frames.flat_approach(side, y[ix, j], shift)
            wet = frames.wet_offset(full, length)
            centre = frames.flat_gap(wet, gap_f, approach, tilt)  # at the wetted-pad centre
            out[f"{name}_flat"][j] = (centre - abs(tilt) * 0.5 * length) * 1e6
    return out


def eccentricity(run: dict, dig: int) -> tuple[np.ndarray, np.ndarray]:
    """OUT piece centre relative to the groove centre, world frame (m)."""

    geometry = replace(RotaryGeometry.default(), frequency_hz=RPM / 60.0)
    omega = geometry.angular_speed_rad_s
    throw, lever = geometry.eccentricity_m, geometry.cutout_offset_m
    y, t = run["y"], run["t"]
    theta = omega * t
    phi = np.array([dyn._reference_attitude(geometry, float(a))[0] for a in theta]) + y[2]
    groove = np.empty((2, len(theta)))
    for i, (a, p) in enumerate(zip(theta, phi, strict=True)):
        pin_x, pin_y = frames.crank_pin_position(throw, float(a))
        rotor = frames.BodyState(pin_x + y[0][i], pin_y + y[1][i], float(p), 0.0, 0.0, 0.0)
        groove[:, i] = frames.groove_centre(rotor, lever)[0]
    return y[6] - groove[0], y[7] - groove[1]


def edges(mask: np.ndarray, t: np.ndarray) -> np.ndarray:
    return t[np.flatnonzero(np.diff(mask.astype(int)) != 0)]


def ratio(a: float, b: float) -> float:
    return abs(a - b) / abs(b) if b else float("inf")


def verdict_h1(rows: list[dict]) -> str:
    """Spec 3.1 for one case: rows are T2 vs base, T4 vs T2, G2 vs base."""

    t4 = next(r for r in rows if r["compare"] == "T4/T2")
    g2 = next(r for r in rows if r["compare"] == "G2/base")
    worst_big = max(t4["worst"], g2["worst"])
    if worst_big >= 0.30:
        return "지지"
    if worst_big < 0.10:
        return "기각"
    return "불확정"


def write_csv(name: str, rows: list[dict]) -> None:
    keys = list(rows[0])
    with open(OUT / name, "w", newline="", encoding="utf-8-sig") as handle:
        w = csv.DictWriter(handle, keys)
        w.writeheader()
        w.writerows(rows)


def plot_style():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["font.size"] = 11
    return plt


def save_plot(fig, stem: str) -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / f"{stem}.png", dpi=220)


def _dat(stem: str, names: list[str], columns: list, title: str) -> None:
    write_dat(FIG / f"{stem}.dat", names, [point_zone(stem, columns)], title=title)


def bounce_stats(run: dict, dig: int, decomposition: dict | None) -> dict:
    """Bouncing of the OUT piece on the curved wall: events, rebound ratio, flow sources.

    The rebound ratio is the normal gap rate just after an event over the one just before, taken
    from the state's velocities rather than from differences of the 720-per-revolution samples.
    """

    t = run["t"]
    q = run[PRIMARY]
    sep = separations(run, dig)["out_curved"]
    on = sep < CONTACT_M * 1e6
    change = np.diff(on.astype(int))
    enter, leave = np.flatnonzero(change == 1), np.flatnonzero(change == -1)
    cycles = t.size / 720.0
    row = {
        "events_per_cycle": round(enter.size / cycles, 1),
        "sep_max_um": round(float(sep.max()), 1),
        "sep_min_um": round(float(sep.min()), 2),
        "q_max_mg_s": float(f"{np.abs(q).max():.3g}"),
        "q_rms_mg_s": float(f"{q.std():.3g}"),
        "asperity_force_max_n": float(f"{run['out_curved_force'].max():.3g}"),
        "q2_share_gap_over_10um": round(float(np.sum(q[sep > 10.0] ** 2) / np.sum(q**2)), 3),
    }
    if decomposition is None:
        return row
    d = decomposition

    def variance(a: np.ndarray) -> float:
        return float(np.sum((a - a.mean()) ** 2))

    row["var_share_pressure"] = round(variance(d["pressure"]) / variance(d["full"]), 3)
    row["var_share_squeeze"] = round(variance(d["squeeze"]) / variance(d["full"]), 3)
    ex, ey = eccentricity(run, dig)
    norm = np.hypot(ex, ey)
    rate = -(ex * d["v_x"] + ey * d["v_y"]) / np.where(norm > 0, norm, 1.0)
    ratios, speeds = [], []
    for a in enter:
        later = leave[leave > a]
        if later.size == 0:
            continue
        before, after = rate[a], rate[later[0] + 1]
        if before < 0 < after:
            ratios.append(after / -before)
            speeds.append(-before)
    row["rebound_median"] = round(float(np.median(ratios)), 2) if ratios else ""
    row["rebound_count"] = len(ratios)
    row["impact_speed_max_m_s"] = round(float(np.max(speeds)), 2) if speeds else ""
    row["impact_speed_median_m_s"] = round(float(np.median(speeds)), 3) if speeds else ""
    return row


def load_decomposition(name: str) -> dict | None:
    path = OUT / "decomposition" / f"{name}.npz"
    if not path.exists():
        return None
    with np.load(path) as z:
        return {k: z[k] for k in z.files}


def converged_label(inds: dict) -> str:
    """Spec 3.1: the coarsest setting changing the indicators by under 10 %, else the finest."""

    def worst(x: str, y: str) -> float | None:
        if x not in inds or y not in inds:
            return None
        return max(
            ratio(inds[x]["ccv"], inds[y]["ccv"]),
            ratio(inds[x]["hf"], inds[y]["hf"]),
            ratio(inds[x]["f_fl"], inds[y]["f_fl"]),
        )

    tol = ""
    if (worst("T2", "base") or 0.0) >= 0.10:
        tol = "T2"
    if (worst("T4", "T2") or 0.0) >= 0.10:
        tol = "T4"
    grid = ""
    if (worst("G2", "base") or 0.0) >= 0.10:
        grid = "G2"
        fine = worst("G4", "G2")
        if not tol and fine is not None and fine >= 0.10:
            grid = "G4"
    return (tol + grid) or "base"


def analyse() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    plt = plot_style()
    fc = RPM / 60.0
    per_rev = 720
    ind_rows, h1_rows, h2_rows, h3_rows, h4_rows = [], [], [], [], []
    period_rows, bounce_rows = [], []
    verdicts: dict[str, dict] = {}
    base: dict[tuple[str, int], dict] = {}
    for cond in CONDITIONS:
        for dig in DIGS:
            run = load(f"{cond}_dig{dig:03d}_base")
            if run is None:
                continue
            base[(cond, dig)] = run
            p = periodicity(run)
            period_rows.append(
                {
                    "condition": cond,
                    "dig_um": dig,
                    "last_rev_change_um": round(p["last_um"], 4),
                    "last_rev_change_deg": round(p["last_deg"], 6),
                    "first_rev_within_limits": p["first_ok_rev"] or "not reached",
                    "elapsed_s": round(float(run["elapsed_s"])),
                    "bush_friction_w": round(float(run["bush_friction_w"]), 1),
                }
            )
    for name in sorted(p.stem for p in RUNS.glob("*.npz") if not p.stem.startswith("pilot")):
        run = load(name)
        condition, dig_text, label = name.rsplit("_", 2)
        dig = int(dig_text.removeprefix("dig"))
        for end in ENDS:
            ind = indicators(run[end], per_rev, fc)
            default = indicators(run[end], per_rev, fc, F_CUT_DEFAULT_ORDERS)
            ind_rows.append(
                {
                    "condition": condition,
                    "dig_um": dig,
                    "setting": label,
                    "signal": end,
                    "ccv": round(ind["ccv"], 4),
                    "hf": round(ind["hf"], 4),
                    "f_fl_hz": round(ind["f_fl"], 1),
                    "f_fl_over_fc": round(ind["f_fl_orders"], 1),
                    "windows_deg": ind["windows"],
                    "hf_at_20fc": round(default["hf"], 4),
                    "f_fl_over_fc_at_20fc": round(default["f_fl_orders"], 1),
                }
            )
        bounce_rows.append(
            {
                "condition": condition,
                "dig_um": dig,
                "setting": label,
                "bush_friction_w": round(float(run["bush_friction_w"]), 1),
                **bounce_stats(run, dig, load_decomposition(name)),
            }
        )
    write_csv("indicators.csv", ind_rows)
    write_csv("periodicity.csv", period_rows)
    keys = list(dict.fromkeys(k for r in bounce_rows for k in r))
    for r in bounce_rows:
        for k in keys:
            r.setdefault(k, "")
    write_csv("bounce.csv", [{k: r[k] for k in keys} for r in bounce_rows])

    for cond in CONDITIONS:
        verdicts[cond] = {"indicators": {}, "H1": {}, "setting": {}, "after_h1": {}}
        ref = indicators(base[(cond, 10)][PRIMARY], per_rev, fc)
        # ---------------------------------------------------------------- H1 first (spec order)
        chosen: dict[int, str] = {}
        for dig in FLUCTUATING:
            run = base[(cond, dig)]
            ind0 = indicators(run[PRIMARY], per_rev, fc)
            half = run[PRIMARY].size // 2
            a = indicators(run[PRIMARY][:half], per_rev, fc)
            b = indicators(run[PRIMARY][half:], per_rev, fc)
            scatter = max(
                ratio(a["ccv"], b["ccv"]), ratio(a["hf"], b["hf"]), ratio(a["f_fl"], b["f_fl"])
            )
            steps = run["steps"]
            lus = np.diff(steps[:, 2], prepend=steps[0, 2])
            in_range = steps[:, 0] >= run["t"][0]
            h_us = steps[in_range, 1] * 1e6
            retries = lus[in_range] >= 2
            retry_times = steps[:, 0][in_range][retries]
            tol = 1.0 / (2.0 * ind0["f_fl"])
            retry_overlap = (
                float(np.mean(within(run["t"][ind0["mask"]], retry_times, tol)))
                if retry_times.size
                else 0.0
            )
            labels = ("T2", "T4", "G2", "G4", "T4G2", "P1")
            sets = {lab: load(f"{cond}_dig{dig:03d}_{lab}") for lab in labels}
            inds = {
                lab: indicators(r[PRIMARY], per_rev, fc) for lab, r in sets.items() if r is not None
            }
            inds["base"] = ind0
            rows_here = []
            for compare, x, y in (
                ("T2/base", "T2", "base"),
                ("T4/T2", "T4", "T2"),
                ("G2/base", "G2", "base"),
                ("G4/G2", "G4", "G2"),
                ("T4G2/T4", "T4G2", "T4"),
                ("P1/base", "P1", "base"),
            ):
                if x not in inds or y not in inds:
                    continue
                changes = {
                    "ccv": ratio(inds[x]["ccv"], inds[y]["ccv"]),
                    "hf": ratio(inds[x]["hf"], inds[y]["hf"]),
                    "f_fl": ratio(inds[x]["f_fl"], inds[y]["f_fl"]),
                }
                rows_here.append(
                    {
                        "condition": cond,
                        "dig_um": dig,
                        "compare": compare,
                        "ccv": round(inds[x]["ccv"], 4),
                        "hf": round(inds[x]["hf"], 4),
                        "f_fl_over_fc": round(inds[x]["f_fl_orders"], 1),
                        "ccv_change": round(changes["ccv"], 3),
                        "hf_change": round(changes["hf"], 3),
                        "f_fl_change": round(changes["f_fl"], 3),
                        "worst": round(max(changes.values()), 3),
                        "scatter_within_run_worst": round(scatter, 3),
                        "base_h_median_us": round(float(np.median(h_us)), 3),
                        "base_nyquist_over_f_fl": round(
                            1.0 / (2.0 * np.median(h_us) * 1e-6) / ind0["f_fl"], 1
                        ),
                        "retry_steps_per_cycle": round(float(retries.sum()) / 10.0, 1),
                        "retry_steps_overlap_window": round(retry_overlap, 3),
                        "unconverged_accepted_steps": 0,
                        "E10": "해당 없음: 막은 직접 해법 (반복 없음)",
                    }
                )
            h1_rows += rows_here
            verdict = verdict_h1(rows_here)
            verdicts[cond]["H1"][dig] = verdict
            label = "base" if verdict == "기각" else converged_label(inds)
            if load(f"{cond}_dig{dig:03d}_{label}") is None:
                # the follow-up runs are not finished: finest single setting available
                label = next(lab for lab in ("G4", "G2", "T4", "T2", "base") if lab in inds)
            chosen[dig] = label
            verdicts[cond]["setting"][dig] = label
            other = indicators(load(f"{cond}_dig{dig:03d}_{label}")[PRIMARY], per_rev, fc)
            verdicts[cond]["after_h1"][dig] = {
                "ccv": other["ccv"],
                "hf": other["hf"],
                "f_fl_orders": other["f_fl_orders"],
                "windows": other["windows"],
                "fluctuating": bool(other["ccv"] >= 3 * ref["ccv"] or other["hf"] >= 3 * ref["hf"]),
            }
        # ---------------------------------------------------------------- H2-H4
        to_do = [(dig, "base") for dig in DIGS]
        to_do += [(dig, lab) for dig, lab in chosen.items() if lab != "base"]
        for dig, label in to_do:
            run = load(f"{cond}_dig{dig:03d}_{label}")
            used = chosen.get(dig, "base") == label
            q = run[PRIMARY]
            ind = indicators(q, per_rev, fc)
            t = run["t"]
            fl = ind["f_fl"]
            tol = 1.0 / (2.0 * fl)
            if label == "base":
                verdicts[cond]["indicators"][dig] = {
                    "fluctuating": bool(ind["ccv"] >= 3 * ref["ccv"] or ind["hf"] >= 3 * ref["hf"]),
                    "ccv": ind["ccv"],
                    "hf": ind["hf"],
                    "f_fl": fl,
                    "f_fl_orders": ind["f_fl_orders"],
                    "windows": ind["windows"],
                }
                signal_figures(plt, cond, dig, t, q, ind, fc, per_rev)
            fs = per_rev * fc
            coh = {}
            for i, dof in enumerate(DOF):
                f, c = coherence(q, run["y"][i], fs=fs, nperseg=144, noverlap=72)
                coh[dof] = float(c[int(np.argmin(np.abs(f - fl)))])
            best = max(coh, key=coh.get)
            if label == "base":
                coherence_figure(plt, cond, dig, coh, ind["f_fl_orders"])
            swing_events, swing_counts = [], {}
            for key in (
                "in_curved_min_at",
                "out_curved_min_at",
                "in_flat_min_at",
                "out_flat_min_at",
            ):
                sign = np.sign(run[key])
                flips = np.flatnonzero((sign[1:] != sign[:-1]) & (sign[1:] != 0) & (sign[:-1] != 0))
                swing_counts[key] = len(flips) / (t.size / per_rev)
                swing_events.append(t[flips + 1])
            swing_all = np.sort(np.concatenate(swing_events))
            mask = ind["mask"]
            swing_overlap = float(np.mean(within(swing_all, t[mask], tol))) if mask.any() else 0.0
            # The OUT piece: x is pinned by the 1 um flat film, y (along the vane) is the free
            # direction in which it lifts off the groove, so y is the axis for f_n and zeta.
            angles = run["stiff_theta"]
            stiff = run["stiff"]
            m = float(run["piece_mass_kg"])
            start = onset_deg(ind["fold"], per_rev)
            before = ((start if start is not None else 0.0) - 5.0) % 360.0
            pick = int(np.argmin(np.abs(((angles - before + 180.0) % 360.0) - 180.0)))
            k, c_val = stiff[pick, 2], stiff[pick, 3]
            f_n = math.sqrt(k / m) / (2.0 * math.pi) if k > 0 else float("nan")
            zeta = c_val / (2.0 * math.sqrt(k * m)) if k > 0 else float("nan")
            match = bool(k > 0 and abs(fl - f_n) <= 0.2 * f_n)
            idx = (angles * per_rev / 360.0).astype(int) % per_rev
            inside = ind["fold"][idx] >= 0.5
            k_in, c_in = stiff[inside, 2], stiff[inside, 3]
            positive = k_in > 0
            f_n_in = np.sqrt(k_in[positive] / m) / (2.0 * math.pi)
            zeta_in = c_in[positive] / (2.0 * np.sqrt(k_in[positive] * m))
            h2 = "불확정"
            if coh[best] >= 0.8 and (match or swing_overlap >= 0.7):
                h2 = "지지"
            elif coh[best] < 0.5 and swing_overlap < 0.3:
                h2 = "기각"
            h2_rows.append(
                {
                    "condition": cond,
                    "dig_um": dig,
                    "setting": label,
                    "coherence_max": round(coh[best], 3),
                    "dof": best,
                    "swing_per_cycle": round(sum(swing_counts.values()), 2),
                    "swing_out_curved_per_cycle": round(swing_counts["out_curved_min_at"], 2),
                    "swing_overlap": round(swing_overlap, 3),
                    "swing_overlap_by_chance": round(float(np.mean(within(swing_all, t, tol))), 3),
                    "theta_for_k_c_deg": round(float(angles[pick]), 1),
                    "axis": "y",
                    "k_n_m": f"{k:.4g}",
                    "c_n_s_m": f"{c_val:.4g}",
                    "f_n_hz": round(f_n, 1) if f_n == f_n else "k<=0",
                    "zeta": round(zeta, 3) if zeta == zeta else "k<=0",
                    "window_k_positive_share": round(float(positive.mean()), 3)
                    if inside.any()
                    else "",
                    "window_c_median": round(float(np.median(c_in)), 1) if inside.any() else "",
                    "window_f_n_median_hz": round(float(np.median(f_n_in)), 1)
                    if f_n_in.size
                    else "",
                    "window_zeta_median": round(float(np.median(zeta_in)), 3)
                    if f_n_in.size
                    else "",
                    "f_fl_hz": round(fl, 1),
                    "f_fl_matches_f_n": match,
                    "verdict": h2 if dig in FLUCTUATING and used else "",
                }
            )
            sep = separations(run, dig)
            peaks = peaks_of(ind)
            contact_counts, contact_edges = {}, []
            for film, s in sep.items():
                e = edges(s < CONTACT_M * 1e6, t)
                contact_counts[film] = (e.size / 2.0) / (t.size / per_rev)
                contact_edges.append(e)
            all_edges = np.sort(np.concatenate(contact_edges))
            peak_times = t[peaks]
            peak_overlap = float(np.mean(within(all_edges, peak_times, tol))) if peaks.size else 0.0
            out_edges = contact_edges[list(sep).index("out_curved")]
            out_overlap = float(np.mean(within(out_edges, peak_times, tol))) if peaks.size else 0.0
            row3 = {
                "condition": cond,
                "dig_um": dig,
                "setting": label,
                "events_per_cycle_total": round(sum(contact_counts.values()), 2),
                "events_per_cycle_out_curved": round(contact_counts["out_curved"], 2),
                "peaks_per_cycle": round(peaks.size / (t.size / per_rev), 2),
                "peak_overlap_any_film": round(peak_overlap, 3),
                "peak_overlap_out_curved": round(out_overlap, 3),
                "overlap_by_chance": round(float(np.mean(within(all_edges, t, tol))), 3),
                "out_curved_sep_min_um": round(float(sep["out_curved"].min()), 2),
                "out_curved_sep_max_um": round(float(sep["out_curved"].max()), 1),
            }
            changes, ccv_changes = [], []
            prefix = "" if label == "base" else label
            for lab in ("K05", "K2"):
                alt = load(f"{cond}_dig{dig:03d}_{prefix}{lab}")
                if alt is None:
                    row3[f"{lab}_hf"] = row3[f"{lab}_ccv"] = row3[f"{lab}_f_fl_over_fc"] = ""
                    continue
                other = indicators(alt[PRIMARY], per_rev, fc)
                row3[f"{lab}_hf"] = round(other["hf"], 4)
                row3[f"{lab}_ccv"] = round(other["ccv"], 4)
                row3[f"{lab}_f_fl_over_fc"] = round(other["f_fl_orders"], 1)
                changes += [ratio(other["hf"], ind["hf"]), ratio(other["f_fl"], ind["f_fl"])]
                ccv_changes.append(ratio(other["ccv"], ind["ccv"]))
            worst = max(changes) if changes else float("nan")
            row3["k_change_worst"] = round(worst, 3) if changes else ""
            row3["k_ccv_change_worst"] = round(max(ccv_changes), 3) if ccv_changes else ""
            h3 = "불확정"
            if changes and peak_overlap >= 0.7 and worst >= 0.3:
                h3 = "지지"
            elif changes and peak_overlap < 0.3 and worst < 0.1:
                h3 = "기각"
            row3["verdict"] = h3 if dig in FLUCTUATING and used else ""
            h3_rows.append(row3)
            if label == "base":
                contact_figure(plt, cond, dig, t, ind, sep["out_curved"], per_rev, fc)
            row4 = {"condition": cond, "dig_um": dig, "setting": label}
            jump_times, film_jumps = [], {}
            for film in ("in_curved", "in_flat", "out_curved", "out_flat"):
                n_cav = run[f"{film}_cav_n"]
                lo, hi = run[f"{film}_cav_lo"], run[f"{film}_cav_hi"]
                both = (n_cav[1:] > 0) & (n_cav[:-1] > 0)
                moved = (np.abs(np.diff(lo)) >= 2) | (np.abs(np.diff(hi)) >= 2)
                appear = (n_cav[1:] > 0) != (n_cav[:-1] > 0)
                jumps = (both & moved) | appear
                jump_times.append(t[1:][jumps])
                film_jumps[film] = t[1:][jumps]
                row4[f"{film}_jumps_per_cycle"] = round(jumps.sum() / (t.size / per_rev), 2)
                row4[f"{film}_cav_share"] = round(float(np.mean(n_cav > 0)), 3)
                e = run[f"{film}_mass_error"]
                ends = np.r_[run[f"{film}_recess"], run[f"{film}_chamber"]]
                rms_q = math.sqrt(float(np.mean(ends**2)))
                rms_e = math.sqrt(float(np.mean(e**2)))
                row4[f"{film}_E_over_Q"] = round(rms_e / rms_q, 5) if rms_q else ""
                # against the signal that fluctuates: does this film's error matter to that flow?
                row4[f"{film}_E_over_signal"] = round(rms_e / math.sqrt(float(np.mean(q**2))), 6)
                clean = n_cav == 0
                row4[f"{film}_E_over_Q_uncavitated"] = (
                    round(math.sqrt(float(np.mean(e[clean] ** 2))) / rms_q, 6)
                    if clean.any() and rms_q
                    else ""
                )
            all_jumps = np.sort(np.concatenate(jump_times))
            row4["peak_overlap"] = round(
                float(np.mean(within(all_jumps, peak_times, tol))) if peaks.size else 0.0, 3
            )
            row4["overlap_by_chance"] = round(float(np.mean(within(all_jumps, t, tol))), 3)
            row4["peak_overlap_out_curved_jumps"] = round(
                float(np.mean(within(film_jumps["out_curved"], peak_times, tol)))
                if peaks.size
                else 0.0,
                3,
            )
            row4["used_for_verdict"] = used
            h4_rows.append(row4)
            if label == "base":
                cavitation_figures(plt, cond, dig, t, run, per_rev, fc)
        # H4 verdict: the mass error of the film that fluctuates, growing with depth
        for dig in FLUCTUATING:
            label = chosen[dig]
            r = next(
                x
                for x in h4_rows
                if x["condition"] == cond and x["dig_um"] == dig and x["setting"] == label
            )
            e_q = r["out_curved_E_over_Q"]
            lower = [
                x["out_curved_E_over_Q"]
                for x in h4_rows
                if x["condition"] == cond and x["dig_um"] < dig and x["setting"] == "base"
            ]
            verdict = "불확정"
            if e_q > 0.01 and all(v <= e_q for v in lower) and r["peak_overlap"] >= 0.7:
                verdict = "지지"
            elif e_q < 0.001 and r["peak_overlap"] < 0.3:
                verdict = "기각"
            r["verdict"] = verdict
        # settings comparison figures
        for dig in FLUCTUATING:
            stems = ["base", "T2", "T4", "G2", "G4", "T4G2", "P1", "K05", "K2"]
            stems = [lab for lab in stems if load(f"{cond}_dig{dig:03d}_{lab}") is not None]
            others = [
                indicators(load(f"{cond}_dig{dig:03d}_{lab}")[PRIMARY], per_rev, fc)
                for lab in stems
            ]
            ccv, hf = [o["ccv"] for o in others], [o["hf"] for o in others]
            fig, ax = plt.subplots(figsize=(4.6, 2.6), constrained_layout=True)
            x = np.arange(len(stems))
            ax.plot(x, ccv, "o", color="#1f77b4", label="CCV")
            ax.plot(x, hf, "s", color="#d62728", label="HF")
            ax.set_xticks(x, stems, fontsize=9)
            ax.set_xlabel("설정")
            ax.set_ylabel("요동 지표")
            ax.set_ylim(bottom=0)
            ax.grid(alpha=0.3)
            ax.legend(
                frameon=False, fontsize=9, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2
            )
            stem = f"settings_{cond}_dig{dig:03d}"
            save_plot(fig, stem)
            plt.close(fig)
            _dat(stem, ["setting_index", "ccv", "hf"], [x, ccv, hf], stem + ": " + " ".join(stems))
    write_csv("H1_numerics.csv", h1_rows)
    write_csv("H2_dynamics.csv", h2_rows)
    write_csv("H3_contact.csv", h3_rows)
    h4_keys = sorted(
        {k for r in h4_rows for k in r},
        key=lambda k: (k != "condition", k != "dig_um", k != "setting", k),
    )
    for r in h4_rows:
        for k in h4_keys:
            r.setdefault(k, "")
    write_csv("H4_cavitation.csv", [{k: r[k] for k in h4_keys} for r in h4_rows])
    trend_figures(plt, bounce_rows, h2_rows, h4_rows, base, per_rev, fc)
    mechanism_figures(plt, base, per_rev, fc)
    repeatability(plt, base, per_rev)
    verdict_outputs(plt, verdicts, h2_rows, h3_rows, h4_rows, per_rev)
    spike_figures(plt, per_rev)
    (OUT / "summary.json").write_text(
        json.dumps(verdicts, ensure_ascii=False, indent=1, default=str), encoding="utf-8"
    )
    print(json.dumps(verdicts, ensure_ascii=False, indent=0, default=str)[:3000])


def signal_figures(plt, cond, dig, t, q, ind, fc, per_rev) -> None:
    theta = (t - t[0]) * fc * 360.0
    n = 3 * per_rev
    fig, ax = plt.subplots(figsize=(4.6, 2.6), constrained_layout=True)
    ax.plot(theta[-n:] - theta[-n], q[-n:], lw=0.6, color="#1f77b4")
    ax.set_yscale("symlog", linthresh=max(1.0, 1e-3 * float(np.abs(q).max())))
    ax.set_xlabel(r"마지막 3 사이클 크랭크각 (°)", fontfamily="Malgun Gothic")
    ax.set_ylabel("토출 곡면 챔버 끝 유량 (mg/s)", fontsize=9)
    ax.grid(alpha=0.3)
    stem = f"signal_{cond}_dig{dig:03d}"
    save_plot(fig, stem)
    plt.close(fig)
    _dat(stem, ["theta_deg", "q_mg_s"], [theta[-n:] - theta[-n], q[-n:]], stem)
    fig, ax = plt.subplots(figsize=(4.6, 2.6), constrained_layout=True)
    theta_pa = np.arange(per_rev) * 360.0 / per_rev
    ax.plot(theta_pa, ind["phase"], lw=0.7, color="#1f77b4")
    ax.set_yscale("symlog", linthresh=max(1.0, 1e-3 * float(np.abs(q).max())))
    ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
    ax.set_ylabel("위상 평균 유량 (mg/s)")
    ax.grid(alpha=0.3)
    stem = f"phase_mean_{cond}_dig{dig:03d}"
    save_plot(fig, stem)
    plt.close(fig)
    _dat(stem, ["theta_deg", "q_pa_mg_s"], [theta_pa, ind["phase"]], stem)
    fig, ax = plt.subplots(figsize=(4.6, 2.6), constrained_layout=True)
    ax.semilogy(ind["freq"][1:] / fc, ind["amp"][1:], lw=0.5, color="#1f77b4")
    ax.axvline(F_CUT_ORDERS, color="k", ls="--", lw=0.8, label=r"$f_\mathrm{cut}$")
    ax.axvline(ind["f_fl_orders"], color="#d62728", ls=":", lw=1.0, label=r"$f_\mathrm{fl}$")
    ax.set_xlim(0, 180)
    ax.set_xlabel(r"주파수 / $f_c$", fontfamily="Malgun Gothic")
    ax.set_ylabel("진폭 (mg/s)")
    ax.grid(alpha=0.3)
    ax.legend(frameon=False, fontsize=9, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    stem = f"spectrum_{cond}_dig{dig:03d}"
    save_plot(fig, stem)
    plt.close(fig)
    _dat(stem, ["order", "amp_mg_s"], [ind["freq"][1:] / fc, ind["amp"][1:]], stem)


DOF_LABEL = (
    r"$e_{c,x}$",
    r"$e_{c,y}$",
    r"$\delta\varphi_r$",
    r"$x_s$",
    r"$y_s$",
    r"$\varphi_s$",
    r"$x_d$",
    r"$y_d$",
    r"$\varphi_d$",
)


def coherence_figure(plt, cond, dig, coh, order) -> None:
    fig, ax = plt.subplots(figsize=(4.6, 2.6), constrained_layout=True)
    x = np.arange(len(DOF))
    values = [coh[d] for d in DOF]
    ax.bar(x, values, color="#1f77b4")
    ax.axhline(0.8, color="k", ls="--", lw=0.8)
    ax.axhline(0.5, color="k", ls=":", lw=0.8)
    ax.set_xticks(x, DOF_LABEL)
    ax.set_ylim(0, 1.02)
    ax.set_ylabel(
        rf"$f_\mathrm{{fl}}$ = {order:.0f} $f_c$ 에서 coherence", fontfamily="Malgun Gothic"
    )
    ax.grid(alpha=0.3, axis="y")
    stem = f"h2_coherence_{cond}_dig{dig:03d}"
    save_plot(fig, stem)
    plt.close(fig)
    _dat(stem, ["dof_index", "coherence"], [x, values], stem + ": " + " ".join(DOF))


def contact_figure(plt, cond, dig, t, ind, sep, per_rev, fc) -> None:
    n = per_rev
    theta = (t[-n:] - t[-n]) * fc * 360.0
    on = sep[-n:] < CONTACT_M * 1e6
    env = ind["envelope"][-n:]
    fig, ax = plt.subplots(figsize=(4.6, 2.6), constrained_layout=True)
    ax.fill_between(
        theta, 0, 1, where=on, color="0.8", transform=ax.get_xaxis_transform(), label="접촉"
    )
    ax.plot(theta, env, lw=0.7, color="#d62728", label="고주파 포락선")
    ax.axhline(ind["threshold"], color="k", ls="--", lw=0.8, label="중앙값의 3 배")
    ax.set_yscale("symlog", linthresh=max(1.0, 1e-3 * float(env.max())))
    ax.set_xlim(0, 360)
    ax.set_xlabel(r"마지막 사이클 크랭크각 (°)", fontfamily="Malgun Gothic")
    ax.set_ylabel("유량 포락선 (mg/s)")
    ax.legend(frameon=False, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3)
    stem = f"h3_contact_{cond}_dig{dig:03d}"
    save_plot(fig, stem)
    plt.close(fig)
    _dat(stem, ["theta_deg", "envelope_mg_s", "contact"], [theta, env, on.astype(float)], stem)


def cavitation_figures(plt, cond, dig, t, run, per_rev, fc) -> None:
    n = per_rev
    theta = (t[-n:] - t[-n]) * fc * 360.0
    lo = run["out_curved_cav_lo"][-n:]
    hi = run["out_curved_cav_hi"][-n:]
    fig, ax = plt.subplots(figsize=(4.6, 2.6), constrained_layout=True)
    ax.plot(theta, lo, ".", ms=1.5, color="#1f77b4", label="시작 절점")
    ax.plot(theta, hi, ".", ms=1.5, color="#d62728", label="끝 절점")
    ax.set_xlim(0, 360)
    ax.set_xlabel(r"마지막 사이클 크랭크각 (°)", fontfamily="Malgun Gothic")
    ax.set_ylabel("토출 곡면 캐비테이션 경계")
    ax.grid(alpha=0.3)
    ax.legend(frameon=False, fontsize=9, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    stem = f"h4_boundary_{cond}_dig{dig:03d}"
    save_plot(fig, stem)
    plt.close(fig)
    _dat(
        stem,
        ["theta_deg", "node_lo", "node_hi"],
        [theta, np.nan_to_num(lo, nan=-1.0), np.nan_to_num(hi, nan=-1.0)],
        stem,
    )
    e = run["out_curved_mass_error"][-n:]
    fig, ax = plt.subplots(figsize=(4.6, 2.6), constrained_layout=True)
    ax.plot(theta, e, lw=0.7, color="#1f77b4")
    ax.set_yscale("symlog", linthresh=max(1.0, 1e-3 * float(np.abs(e).max())))
    ax.set_xlim(0, 360)
    ax.set_xlabel(r"마지막 사이클 크랭크각 (°)", fontfamily="Malgun Gothic")
    ax.set_ylabel(r"질량 보존 오차 $E$ (mg/s)")
    ax.grid(alpha=0.3)
    stem = f"h4_mass_error_{cond}_dig{dig:03d}"
    save_plot(fig, stem)
    plt.close(fig)
    _dat(stem, ["theta_deg", "e_mg_s"], [theta, e], stem)


COLORS = {"seer_a": "#1f77b4", "pc2": "#d62728"}


def _trend(plt, stem, ylabel, series, log=False, lines=()):
    """One quantity against the dig depth, one curve per pressure condition."""

    fig, ax = plt.subplots(figsize=(3.8, 2.6), constrained_layout=True)
    columns = [np.array(DIGS, dtype=float)]
    names = ["dig_um"]
    for cond, values in series.items():
        ax.plot(DIGS, values, "o-", color=COLORS[cond], label=CONDITIONS[cond])
        columns.append(np.array(values, dtype=float))
        names.append(cond)
    if log:
        ax.set_yscale("log")
    for value in lines:
        ax.axhline(value, color="k", ls="--", lw=0.8)
    ax.set_xlabel(r"판 깊이 $\delta$ (µm)", fontfamily="Malgun Gothic")
    ax.set_ylabel(ylabel, fontfamily="Malgun Gothic", fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(frameon=False, fontsize=9, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    save_plot(fig, stem)
    plt.close(fig)
    _dat(stem, names, columns, stem)


def _num(value) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def trend_figures(plt, bounce_rows, h2_rows, h4_rows, base, per_rev, fc) -> None:
    def pick(rows, key):
        return {
            cond: [
                _num(
                    next(
                        r[key]
                        for r in rows
                        if r["condition"] == cond and r["dig_um"] == d and r["setting"] == "base"
                    )
                )
                for d in DIGS
            ]
            for cond in CONDITIONS
        }

    _trend(
        plt, "trend_events", "토출 곡면 접촉 횟수 / 사이클", pick(bounce_rows, "events_per_cycle")
    )
    _trend(plt, "trend_rebound", "되튐 비 (중앙값)", pick(bounce_rows, "rebound_median"))
    _trend(plt, "trend_gap_max", "토출 곡면 최대 간극 (µm)", pick(bounce_rows, "sep_max_um"))
    _trend(plt, "trend_q_max", "최대 유량 (mg/s)", pick(bounce_rows, "q_max_mg_s"), log=True)
    _trend(
        plt,
        "trend_share_pressure",
        "압력 유동의 분산 비율",
        pick(bounce_rows, "var_share_pressure"),
    )
    _trend(plt, "trend_damping", r"막 감쇠 $c$ (N·s/m)", pick(h2_rows, "window_c_median"), log=True)
    _trend(
        plt, "trend_f_n", r"고유진동수 $f_n$ (Hz)", pick(h2_rows, "window_f_n_median_hz"), log=True
    )
    _trend(
        plt,
        "trend_zeta",
        r"감쇠비 $\zeta$",
        pick(h2_rows, "window_zeta_median"),
        log=True,
        lines=(1.0,),
    )
    _trend(
        plt,
        "trend_mass_error",
        r"토출 곡면 $E/Q$",
        pick(h4_rows, "out_curved_E_over_Q"),
        log=True,
        lines=(0.001, 0.01),
    )
    _trend(
        plt,
        "trend_cav_share",
        "토출 곡면 캐비테이션 프레임 비율",
        pick(h4_rows, "out_curved_cav_share"),
    )
    ccv = {
        cond: [indicators(base[(cond, d)][PRIMARY], per_rev, fc)["ccv"] for d in DIGS]
        for cond in CONDITIONS
    }
    _trend(plt, "trend_ccv", "CCV", ccv)


def mechanism_figures(plt, base, per_rev, fc) -> None:
    """Gap and flow by source over the last cycle, one plot per file."""

    for (cond, dig), run in base.items():
        d = load_decomposition(f"{cond}_dig{dig:03d}_base")
        if d is None:
            continue
        n = per_rev
        theta = (run["t"][-n:] - run["t"][-n]) * fc * 360.0
        sep = separations(run, dig)["out_curved"][-n:]
        fig, ax = plt.subplots(figsize=(4.8, 2.6), constrained_layout=True)
        ax.plot(theta, sep, lw=0.8, color="#1f77b4")
        ax.axhline(CONTACT_M * 1e6, color="k", ls="--", lw=0.8)
        ax.set_xlim(0, 360)
        ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
        ax.set_ylabel("토출 곡면 최소 간극 (µm)", fontsize=10)
        ax.grid(alpha=0.3)
        stem = f"mech_gap_{cond}_dig{dig:03d}"
        save_plot(fig, stem)
        plt.close(fig)
        _dat(stem, ["theta_deg", "sep_um"], [theta, sep], stem)
        full, pressure, squeeze = d["full"][-n:], d["pressure"][-n:], d["squeeze"][-n:]
        fig, ax = plt.subplots(figsize=(4.8, 2.6), constrained_layout=True)
        ax.plot(theta, pressure, lw=1.1, color="#d62728", label="압력 유동")
        ax.plot(theta, squeeze, lw=0.7, color="#2ca02c", label="squeeze 유동")
        ax.plot(theta, full, lw=0.5, color="k", label="전체")
        linear = max(1.0, 1e-3 * float(np.abs(full).max()))
        ax.set_yscale("symlog", linthresh=linear)
        top = int(np.ceil(np.log10(float(np.abs(full).max()))))
        powers = [10.0**e for e in range(top, int(np.log10(linear)), -2)]
        ax.set_yticks([*powers, 0.0, *(-v for v in powers)])
        ax.set_xlim(0, 360)
        ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
        ax.set_ylabel("챔버 끝 유량 (mg/s)", fontsize=10)
        ax.grid(alpha=0.3)
        ax.legend(frameon=False, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3)
        stem = f"mech_flow_{cond}_dig{dig:03d}"
        save_plot(fig, stem)
        plt.close(fig)
        _dat(
            stem,
            ["theta_deg", "q_mg_s", "pressure_mg_s", "squeeze_mg_s"],
            [theta, full, pressure, squeeze],
            stem,
        )


def detrended_ccv(table: np.ndarray) -> float:
    """CCV after removing, angle by angle, a straight line over the cycles (the slow drift)."""

    cycle = np.arange(table.shape[0]) - (table.shape[0] - 1) / 2.0
    slope = (table * cycle[:, None]).sum(axis=0) / np.sum(cycle**2)
    rest = table - table.mean(axis=0) - np.outer(cycle, slope)
    phase = table.mean(axis=0)
    return math.sqrt(float(np.mean(rest**2))) / math.sqrt(
        float(np.mean((phase - phase.mean()) ** 2))
    )


def repeatability(plt, base, per_rev) -> None:
    """Is the cycle-to-cycle part a drift, a switch between branches, or sensitivity to the start?

    Not a verdict of the specification: it says what the CCV of each setting is made of. The 1 nm
    run (P1) differs from base only by 1 nm in the initial OUT piece y.
    """

    labels = ("base", "T2", "T4", "G2", "G4", "T4G2", "P1", "K05", "K2")
    rows = []
    colors = {"base": "k", "T2": "#1f77b4", "T4": "#d62728", "G2": "#2ca02c", "G4": "#9467bd"}
    colors.update({"T4G2": "#ff7f0e", "P1": "#8c564b"})
    for cond in CONDITIONS:
        for dig in DIGS:
            fig, ax = plt.subplots(figsize=(4.8, 2.6), constrained_layout=True)
            columns, names = [], []
            reference = base[(cond, dig)]
            for label in labels:
                run = load(f"{cond}_dig{dig:03d}_{label}")
                if run is None:
                    continue
                q = run[PRIMARY]
                cycles = q.size // per_rev
                table = q[: cycles * per_rev].reshape(cycles, per_rev)
                rms = table.std(axis=1)
                last = table[-3:]
                phase = last.mean(axis=0)
                row = {
                    "condition": cond,
                    "dig_um": dig,
                    "setting": label,
                    "ccv": round(indicators(q, per_rev, RPM / 60.0)["ccv"], 4),
                    "ccv_detrended": round(detrended_ccv(table), 4),
                    "ccv_last3": round(
                        math.sqrt(float(np.mean((last - phase) ** 2)))
                        / math.sqrt(float(np.mean((phase - phase.mean()) ** 2))),
                        4,
                    ),
                    "rms_first_mg_s": float(f"{rms[0]:.3g}"),
                    "rms_last_mg_s": float(f"{rms[-1]:.3g}"),
                    "rms_min_mg_s": float(f"{rms.min():.3g}"),
                    "rms_max_mg_s": float(f"{rms.max():.3g}"),
                    "peak_min_mg_s": float(f"{np.abs(table).max(axis=1).min():.3g}"),
                    "peak_max_mg_s": float(f"{np.abs(table).max(axis=1).max():.3g}"),
                }
                if label != "base":
                    gap = np.abs(run["y"][7] - reference["y"][7]) * 1e6
                    row["y_out_difference_from_base_max_um"] = round(float(gap.max()), 3)
                    row["q_correlation_with_base_min"] = round(
                        min(
                            float(np.corrcoef(a, b)[0, 1])
                            for a, b in zip(
                                table,
                                reference[PRIMARY][: cycles * per_rev].reshape(cycles, per_rev),
                                strict=True,
                            )
                        ),
                        3,
                    )
                rows.append(row)
                if label in colors:
                    index = np.arange(1, cycles + 1)
                    ax.plot(index, rms, "o-", ms=3, lw=1.0, color=colors[label], label=label)
                    columns.append(rms)
                    names.append(f"rms_{label}")
            if dig in FLUCTUATING:
                ax.set_xlabel("분석 사이클 번호", fontfamily="Malgun Gothic")
                ax.set_ylabel("사이클별 유량 RMS (mg/s)", fontfamily="Malgun Gothic", fontsize=10)
                ax.set_ylim(bottom=0)
                ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
                ax.grid(alpha=0.3)
                ax.legend(
                    frameon=False, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4
                )
                stem = f"repeat_rms_{cond}_dig{dig:03d}"
                save_plot(fig, stem)
                _dat(stem, ["cycle", *names], [index, *columns], stem)
            plt.close(fig)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    write_csv("repeatability.csv", [{k: r.get(k, "") for k in keys} for r in rows])

    fig, ax = plt.subplots(figsize=(4.8, 2.6), constrained_layout=True)
    series = {
        "seer_a_dig050": ("SEER A 50 µm", "#1f77b4", "--"),
        "seer_a_dig100": ("SEER A 100 µm", "#1f77b4", "-"),
        "pc2_dig050": ("제품압력 50 µm", "#d62728", "--"),
        "pc2_dig100": ("제품압력 100 µm", "#d62728", "-"),
    }
    columns, names = [], []
    for name, (text, color, style) in series.items():
        run, ref = load(f"{name}_P1"), load(f"{name}_base")
        gap = np.abs(run["y"][7] - ref["y"][7]) * 1e6
        cycles = gap.size // per_rev
        worst = gap[: cycles * per_rev].reshape(cycles, per_rev).max(axis=1)
        index = np.arange(1, cycles + 1)
        ax.semilogy(index, worst, "o", ls=style, ms=3, lw=1.0, color=color, label=text)
        columns.append(worst)
        names.append(name)
    ax.set_xlabel("분석 사이클 번호", fontfamily="Malgun Gothic")
    ax.set_ylabel(r"$y_d$ 차이의 사이클 최댓값 (µm)", fontfamily="Malgun Gothic", fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(frameon=False, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    save_plot(fig, "p1_divergence")
    plt.close(fig)
    _dat("p1_divergence", ["cycle", *names], [index, *columns], "1 nm initial offset against base")

    for (cond, dig), run in base.items():
        n = per_rev
        theta = (run["t"][-n:] - run["t"][-n]) * (RPM / 60.0) * 360.0
        y_out = (run["y"][7][-n:] - run["y"][7][-n:].mean()) * 1e6
        fig, ax = plt.subplots(figsize=(4.8, 2.6), constrained_layout=True)
        ax.plot(theta, y_out, lw=0.8, color="#1f77b4")
        ax.set_xlim(0, 360)
        ax.set_xlabel(r"크랭크각 $	heta$ (°)", fontfamily="Malgun Gothic")
        ax.set_ylabel(r"$y_d$ - 평균 (µm)", fontfamily="Malgun Gothic")
        ax.grid(alpha=0.3)
        stem = f"h2_dof_{cond}_dig{dig:03d}"
        save_plot(fig, stem)
        plt.close(fig)
        _dat(stem, ["theta_deg", "y_out_um"], [theta, y_out], stem)


def _verdict_of(table: list[dict], cond: str, dig: int, setting: str) -> str:
    return next(
        r["verdict"]
        for r in table
        if r["condition"] == cond and r["dig_um"] == dig and r["setting"] == setting
    )


def verdict_outputs(plt, verdicts, h2_rows, h3_rows, h4_rows, per_rev) -> None:
    """The verdict matrix (rule outcomes only) and the contact stiffness sensitivity."""

    cases = [(cond, dig) for cond in CONDITIONS for dig in FLUCTUATING]
    rows = []
    for cond, dig in cases:
        setting = verdicts[cond]["setting"][dig]

        rows.append(
            {
                "condition": cond,
                "dig_um": dig,
                "setting": setting,
                "H1": verdicts[cond]["H1"][dig],
                "H2": _verdict_of(h2_rows, cond, dig, setting),
                "H3": _verdict_of(h3_rows, cond, dig, setting),
                "H4": _verdict_of(h4_rows, cond, dig, setting),
            }
        )
    write_csv("verdicts.csv", rows)
    fill = {"지지": "#f4b6b0", "불확정": "#e6e6e6", "기각": "#b9d7ea"}
    fig, ax = plt.subplots(figsize=(4.8, 2.6), constrained_layout=True)
    names = ("H1", "H2", "H3", "H4")
    for column, row in enumerate(rows):
        for line, name in enumerate(names):
            ax.add_patch(
                plt.Rectangle(
                    (column, line), 1, 1, facecolor=fill[row[name]], edgecolor="w", linewidth=2
                )
            )
            ax.text(
                column + 0.5,
                line + 0.5,
                row[name],
                ha="center",
                va="center",
                fontfamily="Malgun Gothic",
                fontsize=11,
            )
    ax.set_xlim(0, len(rows))
    ax.set_ylim(len(names), 0)
    ax.set_xticks(
        [i + 0.5 for i in range(len(rows))],
        [CONDITIONS[r["condition"]] + chr(10) + f"{r['dig_um']} µm" for r in rows],
        fontfamily="Malgun Gothic",
        fontsize=10,
    )
    ax.set_yticks(
        [i + 0.5 for i in range(len(names))],
        ["H1 수치", "H2 동역학", "H3 접촉", "H4 캐비테이션"],
        fontfamily="Malgun Gothic",
        fontsize=10,
    )
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for side in ax.spines.values():
        side.set_visible(False)
    save_plot(fig, "verdict_matrix")
    plt.close(fig)

    factors = np.array([0.5, 1.0, 2.0])
    styles = {
        ("seer_a", 50): ("SEER A 50 µm", "#1f77b4", "--"),
        ("seer_a", 100): ("SEER A 100 µm", "#1f77b4", "-"),
        ("pc2", 50): ("제품압력 50 µm", "#d62728", "--"),
        ("pc2", 100): ("제품압력 100 µm", "#d62728", "-"),
    }
    for quantity, ylabel, log in (
        ("ccv", "CCV", False),
        ("peak", "최대 유량 (mg/s)", True),
    ):
        fig, ax = plt.subplots(figsize=(3.8, 2.6), constrained_layout=True)
        columns, labels = [factors], ["k_factor"]
        for cond, dig in cases:
            setting = verdicts[cond]["setting"][dig]
            prefix = "" if setting == "base" else setting
            middle = load(f"{cond}_dig{dig:03d}_{setting}")
            runs = [
                load(f"{cond}_dig{dig:03d}_{prefix}K05"),
                middle,
                load(f"{cond}_dig{dig:03d}_{prefix}K2"),
            ]
            if quantity == "ccv":
                values = [indicators(r[PRIMARY], per_rev, RPM / 60.0)["ccv"] for r in runs]
            else:
                values = [float(np.abs(r[PRIMARY]).max()) for r in runs]
            text, color, style = styles[(cond, dig)]
            ax.plot(factors, values, "o", ls=style, color=color, label=text, ms=4)
            columns.append(np.array(values))
            labels.append(f"{cond}_{dig}")
        ax.set_xscale("log", base=2)
        ax.set_xticks(factors, ["0.5", "1", "2"])
        if log:
            ax.set_yscale("log")
        ax.set_xlabel("접촉 탄성계수 배율", fontfamily="Malgun Gothic")
        ax.set_ylabel(ylabel, fontfamily="Malgun Gothic", fontsize=10)
        ax.grid(alpha=0.3)
        ax.legend(frameon=False, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
        stem = f"h3_k_{quantity}"
        save_plot(fig, stem)
        plt.close(fig)
        _dat(stem, labels, columns, stem)


def spike_figures(plt, per_rev) -> None:
    """Why a cycle has the flow spike or not: the gap at the pressure peak, and Q against h^3 dp."""

    name, dig = "seer_a_dig100_T4G2", 100
    run, d = load(name), load_decomposition(name)
    sep = separations(run, dig)["out_curved"]
    cycles = run[PRIMARY].size // per_rev
    q = np.abs(d["full"][: cycles * per_rev].reshape(cycles, per_rev))
    window = np.arange(per_rev) * 360.0 / per_rev
    near = (window >= 340.0) & (window <= 355.0)
    peak = q[:, near].max(axis=1)
    big, small = int(np.argmax(peak)), int(np.argmin(peak))
    shift = np.where(window > 180.0, window - 360.0, window)
    order = np.argsort(shift)
    fig, ax = plt.subplots(figsize=(4.8, 2.6), constrained_layout=True)
    columns, names = [shift[order]], ["theta_deg"]
    for cycle, color, text in (
        (big, "#d62728", f"사이클 {big + 1}: $\\theta$ = 340–355° 최대 유량 {peak[big]:.1e} mg/s"),
        (
            small,
            "#1f77b4",
            f"사이클 {small + 1}: $\\theta$ = 340–355° 최대 유량 {peak[small]:.1e} mg/s",
        ),
    ):
        gap = sep[cycle * per_rev : (cycle + 1) * per_rev][order]
        ax.plot(shift[order], gap, lw=1.0, color=color, label=text)
        columns.append(gap)
        names.append(f"gap_cycle_{cycle + 1}_um")
    ax.axvline(-12.0, color="k", ls="--", lw=0.8)
    ax.set_xlim(-30, 40)
    ax.set_xlabel(r"크랭크각 $\theta$ - 360° (°)", fontfamily="Malgun Gothic")
    ax.set_ylabel("토출 곡면 최소 간극 (µm)", fontfamily="Malgun Gothic", fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(
        frameon=False,
        prop={"family": "Malgun Gothic", "size": 8},
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=1,
    )
    save_plot(fig, "spike_gap_seer_a_dig100")
    plt.close(fig)
    _dat("spike_gap_seer_a_dig100", names, columns, "gap in a cycle with and without the spike")

    fig, ax = plt.subplots(figsize=(4.8, 2.6), constrained_layout=True)
    cases = {
        "seer_a_dig050_G4": ("SEER A 50 µm", "#1f77b4"),
        "seer_a_dig100_T4G2": ("SEER A 100 µm", "#17becf"),
        "pc2_dig050_base": ("제품압력 50 µm", "#d62728"),
        "pc2_dig100_base": ("제품압력 100 µm", "#ff7f0e"),
    }
    rows = []
    for case, (text, color) in cases.items():
        run, d = load(case), load_decomposition(case)
        depth = int(case.split("_dig")[1][:3])
        gap = separations(run, depth)["out_curved"]
        x = (np.clip(gap, 0.0, None) * 1e-6) ** 3 * np.abs(d["dp_pa"])
        y = np.abs(d["pressure"])
        keep = (x > 0) & (y > 0) & (gap > 10.0)
        ax.loglog(x[keep], y[keep], ".", ms=1.2, color=color, label=text, rasterized=True)
        rows.append((case, np.log10(y[keep] / x[keep])))
        columns_case = [x[keep], y[keep], gap[keep]]
        write_dat(
            FIG / f"q_vs_h3dp_{case}.dat",
            ["h3dp_m3pa", "q_pressure_mg_s", "gap_um"],
            [point_zone(case, columns_case)],
            title="pressure flow against gap cubed times end pressure difference",
        )
    ax.set_xlabel(r"$h_\min^3\,|\Delta p|$ (m$^3$·Pa)", fontsize=10)
    ax.set_ylabel("압력 유동 (mg/s)", fontfamily="Malgun Gothic", fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(
        frameon=False,
        fontsize=8,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=2,
        markerscale=6,
    )
    save_plot(fig, "q_vs_h3dp")
    plt.close(fig)
    for case, logs in rows:
        print(case, "log10(q/h3dp) median, p5, p95:", np.percentile(logs, [50, 5, 95]).round(2))


if __name__ == "__main__":
    analyse()
