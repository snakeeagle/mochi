"""Tables for the encoder-free crank angle (scripts/run_crank_bench.py): crank-angle error,
9-DOF and four-clearance error, against the encoder angle through the same chain and seeds.

Writes ``results/bench/crank/summary.txt``, ``results/data/bench/crank_accuracy.dat`` and
``crank_angle_error.dat``, and one PNG per figure in ``results/bench/crank/``.

Usage: PYTHONPATH=src;. python scripts/crank_bench_report.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "src")]

from bench.pipeline import gap as G  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402

CACHE = ROOT / "results" / "bench" / "cache"
OUT = ROOT / "results" / "bench" / "crank"
DAT = ROOT / "results" / "data" / "bench"
SC = np.array([1e3, 1e3, 1e6, 1e3, 1e3, 1e6, 1e3, 1e3, 1e6])
DOF = ["e_cx_um", "e_cy_um", "dphi_r_urad", "x_s_um", "y_s_um", "phi_s_urad"]
DOF += ["x_d_um", "y_d_um", "phi_d_urad"]
GAPS = ["in_curved_um", "in_flat_um", "out_curved_um", "out_flat_um"]
SEEDS = (1, 2, 3, 4)


def load(name: str) -> dict:
    return json.loads((CACHE / "crank" / f"{name}.json").read_text(encoding="utf-8"))


def wrap(d):
    return (np.asarray(d) + 180.0) % 360.0 - 180.0


def circ_mean_deg(a):
    r = np.radians(np.asarray(a))
    return np.degrees(np.arctan2(np.sin(r).mean(axis=0), np.cos(r).mean(axis=0))) % 360.0


def stats(truth, est, th_true_deg, th_est_deg=None):
    """RMS / bias of DOF and gaps (gaps at the angle the pipeline reports)."""

    th_e = np.radians(th_true_deg if th_est_deg is None else th_est_deg)
    d = (est - truth) * SC
    gt = [G.gaps(t, x) for t, x in zip(np.radians(th_true_deg), truth, strict=True)]
    ge = [G.gaps(t, x) for t, x in zip(th_e, est, strict=True)]
    g = {k: np.array([b[k] - a[k] for a, b in zip(gt, ge, strict=True)]) for k in GAPS}
    return {
        "rms": np.sqrt(np.mean(d**2, axis=0)),
        "bias": d.mean(axis=0),
        "gap_rms": np.array([np.sqrt(np.mean(g[k] ** 2)) for k in GAPS]),
        "gap_bias": np.array([np.mean(g[k]) for k in GAPS]),
    }


def averaged(runs: list[dict], mode: str) -> dict:
    """Phase average over the seeds (same angles), as orbit_accuracy's K = 4 column."""

    truth = np.array(runs[0]["truth"])
    th = np.array(runs[0]["theta_true_deg"])
    est = np.mean([np.array(r["est_modes"][mode]) for r in runs], axis=0)
    th_e = None if mode == "encoder" else circ_mean_deg([r["theta_modes_deg"][mode] for r in runs])
    return stats(truth, est, th, th_e)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    enc = [load(f"encoder_seed{s}_ripple0") for s in SEEDS]
    runs = [load(f"frame_seed{s}_ripple0") for s in SEEDS]
    rip = [load(f"frame_seed{s}_ripple0.5") for s in (1, 2, 3)]
    th = np.array(runs[0]["theta_true_deg"])
    lines = [
        "Crank angle from the roller geometry (no encoder) -- 1800 rpm orbit, 72 frames, 5 deg",
        "view, camera, noise as orbit_accuracy; 'avg 4' = phase average over 4 noise seeds",
        "",
    ]
    res = {"encoder angle (avg 4)": averaged(enc, "encoder")}
    th_err = {}
    for mode in ("frame", "constant"):
        res[f"{mode} (avg 4)"] = averaged(runs, mode)
        errs = np.array([wrap(np.array(r["theta_modes_deg"][mode]) - th) for r in runs])
        th_err[mode] = errs
        lines.append(
            f"crank angle error {mode:8s}: RMS {np.sqrt(np.mean(errs**2)):.4f} deg, "
            f"max {np.abs(errs).max():.4f} deg (single seeds)"
        )
    sil = np.array([wrap(np.array(r["theta_image_deg"]) - th) for r in runs])
    lines.append(
        f"silhouette seed error     : RMS {np.sqrt(np.mean(sil**2)):.3f} deg, "
        f"max {np.abs(sil).max():.3f} deg"
    )
    sc_enc = ", ".join(f"{r['scale_err_pct']:+.3f}" for r in enc)
    sc_img = ", ".join(f"{r['scale_err_pct']:+.3f}" for r in runs)
    lines.append(f"scale error, encoder      : {sc_enc} %")
    lines.append(f"scale error, no encoder   : {sc_img} %")
    for mode in ("frame", "constant"):
        one = [
            stats(
                np.array(r["truth"]),
                np.array(r["est_modes"][mode]),
                np.array(r["theta_true_deg"]),
                np.array(r["theta_modes_deg"][mode]),
            )
            for r in rip
        ]
        res[f"{mode}, 0.5 deg ripple (1 seed, mean of 3)"] = {
            k: np.mean([x[k] for x in one], axis=0) for k in one[0]
        }
    lines += ["", f"{'case':44s}" + "".join(f"{n:>14s}" for n in DOF + GAPS)]
    for name, s_ in res.items():
        for what in ("rms", "bias"):
            vals = np.r_[s_[what], s_["gap_" + what]]
            lines.append(f"{name + ' ' + what:44s}" + "".join(f"{v:14.2f}" for v in vals))
    text = "\n".join(lines)
    (OUT / "summary.txt").write_text(text + "\n", encoding="utf-8")
    print(text)
    idx = np.arange(len(DOF + GAPS))
    zones = [
        point_zone(n, [idx, np.r_[s_["rms"], s_["gap_rms"]], np.r_[s_["bias"], s_["gap_bias"]]])
        for n, s_ in res.items()
    ]
    write_dat(
        DAT / "crank_accuracy.dat",
        ["quantity_index", "rms", "bias"],
        zones,
        title="Encoder-free crank angle, RMS/bias (um, urad) of " + ", ".join(DOF + GAPS),
    )
    write_dat(
        DAT / "crank_angle_error.dat",
        ["theta_deg"] + [f"{m}_seed{s}_deg" for m in th_err for s in SEEDS],
        [point_zone("crank angle error per seed", [th] + [e for m in th_err for e in th_err[m]])],
        title="Crank angle error (estimate - truth), frame and constant modes",
    )
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    for mode, label in (("frame", "프레임별 (롤러 중심)"), ("constant", "등속 맞춤")):
        fig, ax = plt.subplots(figsize=(5.0, 3.0))
        ax.axhline(0, color="#000000", lw=0.6)
        for e in th_err[mode]:
            ax.plot(th, e, lw=0.9)
        ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
        ax.set_ylabel("크랭크각 오차 (°)", fontfamily="Malgun Gothic")
        ax.set_title(f"{label}, 잡음 시드 4개", fontfamily="Malgun Gothic", fontsize=10)
        ax.set_xlim(0, 360)
        fig.tight_layout()
        fig.savefig(OUT / f"crank_angle_error_{mode}.png", dpi=150)
        plt.close(fig)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
