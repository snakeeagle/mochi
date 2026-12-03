"""PC2 45 Hz (2700 rpm) stable: measured films (groove chamfer map w(beta)) vs the G-T 7 DOF model,
static (M1-A) and dynamic (M1-B), both at 2700 rpm. Same GIF formats as ws_groove_map_case.py, with
the two G-T 7 models in place of the 9-DOF film model.

    PYTHONPATH=src python scripts/bush6_contact_2700.py            # the two model runs
    PYTHONPATH=src python scripts/bush6_contact_2700.py fields     # their film fields (src mochi)
    RIG_CASE=45 python scripts/ws_groove_map_gt7.py gif in_curved  # (kit mochi) and out_curved
    RIG_CASE=45 python scripts/ws_groove_map_gt7.py binned

The measurement is the cache of ws_groove_map_case.py (run its `data` first). Model frames are taken
at the 0.5 deg step nearest to each frame's nominal crank angle.
Output -> results/chamfer_profile/PC2_45Hz_stable_ws_flat_plate_groove_wmap/gif/*_gt7.gif
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

os.environ.setdefault("RIG_CASE", "45")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import ws_groove_map_case as GM  # noqa: E402

FP, WC = GM.FP, GM.WC
OUT = GM.OUT
FIELDS = {"45": WC.ROOT / "results" / "bush6_contact_2700rpm" / "pc2" / "gt7_fields.npz",
          "seer60": WC.ROOT / "results" / "bush6_contact" / "seer_a" / "gt7_fields.npz",
          "60": WC.ROOT / "results" / "bush6_contact" / "pc2" / "gt7_fields.npz"}[FP.CASE]
MODELS = ("M1_A", "M1_B")
LAB = {"M1_A": f"G-T 7 자유도 정역학 {WC.RPM} rpm", "M1_B": f"G-T 7 자유도 동역학 {WC.RPM} rpm"}
STYLE = {"M1_A": dict(color="#1f4fbf", ls="--", lw=1.5), "M1_B": dict(color="#2ca02c", ls="-", lw=1.1)}


def load_fields():
    z = np.load(FIELDS)
    th = z["theta_deg"]
    beta, sfc, shift = z["beta_deg"], z["s_flat_centre_mm"], z["flat_shift_mm"]

    def prof(m, j):
        out = {}
        for f in WC.FILMS:
            h = z[f"{m}__{f}_um"][j]
            x = beta if f.endswith("curved") else sfc - shift[j]
            ok = np.isfinite(h)
            out[f] = (x[ok], h[ok])
        return out

    return th, prof


def model_profiles(theta_rad):
    th, prof = load_fields()
    idx = [int(round((np.degrees(t) % 360.0) / 0.5)) % len(th) for t in theta_rad]
    return {m: [prof(m, j) for j in idx] for m in MODELS}


def cmd_gif(film):
    plt = WC.mpl()
    from matplotlib.ticker import MultipleLocator
    from PIL import Image

    c = FP._cache()
    th, fr = c["theta"], c["frames"]
    meas = [p[film] for p in c["prof"]["fp"]]
    mod = model_profiles(th)
    vals = np.concatenate([m[1] for m in meas] + [p[film][1] for m in MODELS for p in mod[m]])
    vals = vals[np.isfinite(vals)]
    lo0, hi0 = min(-10.0, float(np.percentile(vals, 0.5))), float(np.percentile(vals, 99.5))
    step = 25.0 if hi0 - lo0 <= 200 else 50.0
    lo, hi = step * np.floor(lo0 / step), step * np.ceil(hi0 / step)
    xs = np.concatenate([m[0] for m in meas] + [p[film][0] for m in MODELS for p in mod[m]])
    fig, ax = plt.subplots(figsize=(4.8, 3.3))
    ax.axhline(0.0, color="#000000", lw=0.6)
    lines = {m: ax.plot([], [], label=LAB[m], **STYLE[m])[0] for m in MODELS}
    lm, = ax.plot([], [], color=WC.COLOUR[film], lw=1.7, label=GM.LAB_NEW)
    ax.set_xlim(float(np.min(xs)), float(np.max(xs)))
    ax.set_ylim(lo, hi)
    ax.yaxis.set_major_locator(MultipleLocator(step))
    ax.set_xlabel(WC.XLAB[film], fontsize=10)
    ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=10)
    ax.tick_params(labelsize=9)
    tt = ax.set_title(f"{WC.TITLE[film]}   θ = 000.0°   (bmp 000)", fontsize=9, pad=44)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    frames = []
    for i in range(len(th)):
        for m in MODELS:
            lines[m].set_data(*mod[m][i][film])
        lm.set_data(*meas[i])
        tt.set_text(f"{WC.TITLE[film]}   θ = {np.degrees(th[i]) % 360:5.1f}°   (bmp {int(fr[i]) + 1})")
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]).convert("P", palette=Image.ADAPTIVE, colors=64))
    plt.close(fig)
    name = f"film_profile_{film}_gt7"
    frames[0].save(OUT / "gif" / f"{name}.gif", save_all=True, append_images=frames[1:], duration=120, loop=0)
    n1 = int(np.ceil(360.0 / (360.0 * WC.RPM / 60.0 / 2000.0)))
    FP.stills(name, frames[:n1], [np.degrees(t) % 360 for t in th[:n1]], [int(x) + 1 for x in fr[:n1]])
    print("gif", name, len(frames))


def cmd_binned():
    """2 x 2 over the crank angle: measured (5 deg bins, median of ~10 revolutions) vs M1-A, M1-B at the bin centre."""
    plt = WC.mpl()
    from matplotlib.ticker import MultipleLocator
    from PIL import Image

    c = FP._cache()
    th = np.degrees(c["theta"]) % 360
    centres = np.arange(0, 360, 5) + 2.5
    mod = model_profiles(np.radians(centres))
    grids, Bm = {}, {}
    for f in WC.FILMS:
        xs = np.concatenate([p[f][0] for p in c["prof"]["fp"]])
        grids[f] = np.linspace(np.percentile(xs, 0.5), np.percentile(xs, 99.5), 121)
        arr = np.full((len(centres), 121), np.nan)
        for k, cc in enumerate(centres):
            sel = np.where(np.abs(((th - cc + 180) % 360) - 180) <= 2.5)[0]
            st = [np.interp(grids[f], *c["prof"]["fp"][i][f], left=np.nan, right=np.nan) for i in sel]
            if st:
                arr[k] = np.nanmedian(np.array(st), axis=0)
        Bm[f] = arr
    vals = np.concatenate([Bm[f].ravel() for f in WC.FILMS] + [p[f][1] for m in MODELS for p in mod[m] for f in WC.FILMS])
    vals = vals[np.isfinite(vals)]
    step = 25.0 if np.percentile(vals, 99) - min(-10.0, np.percentile(vals, 1)) <= 200 else 50.0
    ylo = step * np.floor(min(-10.0, np.percentile(vals, 1) - 5) / step)
    yhi = step * np.ceil((np.percentile(vals, 99) + 5) / step)
    fig, axs = plt.subplots(2, 2, figsize=(8.6, 5.9))
    lines = {}
    for ax, f in zip(axs.ravel(), WC.FILMS):
        ax.axhline(0, color="k", lw=0.6)
        for m in MODELS:
            lines[(f, m)], = ax.plot([], [], label=LAB[m], **STYLE[m])
        lines[(f, "fp")], = ax.plot([], [], color=WC.COLOUR[f], lw=1.8, label=GM.LAB_NEW)
        ax.set_xlim(grids[f][0], grids[f][-1])
        ax.set_ylim(ylo, yhi)
        ax.yaxis.set_major_locator(MultipleLocator(step))
        ax.set_title(WC.TITLE[f], fontsize=9)
        ax.set_xlabel(WC.XLAB[f], fontsize=9)
        ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=9)
        ax.tick_params(labelsize=8)
    h, lab = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, loc="upper center", ncol=1, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.995))
    sup = fig.text(0.5, 0.842, "", ha="center", fontsize=9.5)
    fig.tight_layout(rect=(0, 0, 1, 0.825))
    frames = []
    for k, cc in enumerate(centres):
        for f in WC.FILMS:
            lines[(f, "fp")].set_data(grids[f], Bm[f][k])
            for m in MODELS:
                lines[(f, m)].set_data(*mod[m][k][f])
        sup.set_text(f"{FP.CASE_TXT}:  θ = {cc:5.1f}°  (측정: 5° 구간, 약 10회전 중앙값)")
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]).convert("P", palette=Image.ADAPTIVE, colors=64))
    plt.close(fig)
    frames[0].save(OUT / "gif" / "gap_map_compare_gt7.gif", save_all=True, append_images=frames[1:], duration=150, loop=0)
    FP.stills("gap_map_compare_gt7", frames, list(centres), None)
    print("binned", len(frames))


def cmd_summary():
    """Minimum clearances (5 deg bins, median of medians) of the measurement and the two models."""
    import json

    c = FP._cache()
    th = np.degrees(c["theta"]) % 360
    centres = np.arange(0, 360, 5) + 2.5
    mod = model_profiles(np.radians(centres))
    out = {}
    for f in WC.FILMS:
        g = np.array([x[f + "_um"] for x in c["gaps"]["fp"]])
        b = np.array([np.median(g[np.abs(((th - cc + 180) % 360) - 180) <= 2.5]) for cc in centres])
        line = {"meas": dict(median=float(np.median(b)), neg_pct=float(100 * np.mean(b < 0)))}
        for m in MODELS:
            mm = np.array([np.min(p[f][1]) if len(p[f][1]) else np.nan for p in mod[m]])
            line[m] = dict(median=float(np.nanmedian(mm)), min=float(np.nanmin(mm)), max=float(np.nanmax(mm)))
        out[f] = line
        print(f, json.dumps(line))
    (OUT / "data" / "summary_numbers_gt7.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "binned"
    if cmd == "gif":
        cmd_gif(sys.argv[2])
    elif cmd == "binned":
        cmd_binned()
    elif cmd == "summary":
        cmd_summary()
    else:
        raise SystemExit(f"unknown command {cmd}")
