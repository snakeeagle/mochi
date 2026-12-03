"""Clearance map over the crank angle, kit default (C0.1) vs microscope chamfer widths (2026-11-13).

    python scripts/gap_map_gif.py <dir_c01_run> <dir_wmap_run> <wmap_shape_json> <out_dir>

Per frame the four film profiles h(beta) / h(s) from the measured 9 DOF and each run's shapes
(bench.pipeline.shapes.profiles), binned by crank angle (5 deg, median over the ~10 revolutions).
Writes gap_map.gif (2 x 2 films, one frame per bin), heatmap_<film>_<run>.png, gap_map_bins.dat.
"""
from __future__ import annotations
import csv, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "field_kit" / "lib"))
from bench.pipeline import shapes as SH  # noqa: E402

FAC = np.array([1e3, 1e3, 1e6, 1e3, 1e3, 1e6, 1e3, 1e3, 1e6])
FILMS = [("in_curved", r"suction curved film, $\beta$ (deg)"), ("in_flat", r"suction flat film, $s$ (mm)"),
         ("out_curved", r"discharge curved film, $\beta$ (deg)"), ("out_flat", r"discharge flat film, $s$ (mm)")]
BIN = 5.0


def load(run):
    rows = list(csv.reader(open(Path(run) / "dof_9.csv", encoding="utf-8-sig")))
    hdr_i = next(i for i, r in enumerate(rows) if r and r[0] == "frame")
    data = np.array([[float(x) for x in r] for r in rows[hdr_i + 1:] if r and not r[0].startswith("#")])
    return np.radians(data[:, 1]), data[:, 2:11] / FAC


def binned(theta, dof, sh):
    prof = [SH.profiles(float(t), d, sh) for t, d in zip(theta, dof)]
    grids = {}
    for f, _ in FILMS:
        xs = np.concatenate([p[f][0] for p in prof])
        grids[f] = np.linspace(np.percentile(xs, 0.5), np.percentile(xs, 99.5), 121)
    centres = np.arange(0, 360, BIN) + BIN / 2
    th = np.degrees(theta) % 360
    out = {f: np.full((len(centres), 121), np.nan) for f, _ in FILMS}
    for b, c in enumerate(centres):
        sel = np.where(np.abs(((th - c + 180) % 360) - 180) <= BIN / 2)[0]
        for f, _ in FILMS:
            stack = []
            for i in sel:
                x, h = prof[i][f]
                v = np.interp(grids[f], x, h, left=np.nan, right=np.nan)
                stack.append(v)
            if stack:
                out[f][b] = np.nanmedian(np.array(stack), axis=0)
    return centres, grids, out


def main(r1, r2, shape_w, od):
    import warnings; warnings.filterwarnings("ignore")
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from PIL import Image
    plt.rcParams.update({"font.family": "serif", "font.serif": ["Liberation Serif", "DejaVu Serif"], "mathtext.fontset": "stix"})
    od = Path(od); od.mkdir(parents=True, exist_ok=True)
    sh0 = SH.load(ROOT / "field_kit" / "shapes" / "r22_image_mean.json")
    sh1 = SH.load(Path(shape_w))
    t0, d0 = load(r1); t1, d1 = load(r2)
    c, g0, b0 = binned(t0, d0, sh0)
    _, g1, b1 = binned(t1, d1, sh1)
    # common y range per film
    lim = {}
    for f, _ in FILMS:
        v = np.concatenate([b0[f].ravel(), b1[f].ravel()]); v = v[np.isfinite(v)]
        lim[f] = (min(-10.0, np.percentile(v, 1) - 5), np.percentile(v, 99) + 5)
    frames = []
    for k, th in enumerate(c):
        fig, axs = plt.subplots(2, 2, figsize=(8.4, 5.6))
        for ax, (f, xl) in zip(axs.ravel(), FILMS):
            ax.axhline(0, color="k", lw=0.7)
            ax.plot(g0[f], b0[f][k], color="#888888", lw=1.3, ls="--", label="kit default C0.1 (all insets 0.10 mm)")
            ax.plot(g1[f], b1[f][k], color="#c0392b" if f.startswith("in") else "#1f6fb4", lw=1.8, label="microscope chamfer $w$")
            ax.set_ylim(*lim[f]); ax.set_xlabel(xl, fontsize=9); ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=9)
            ax.tick_params(labelsize=8)
        h, l = axs[0, 0].get_legend_handles_labels()
        fig.legend(h, l, loc="upper center", ncol=2, frameon=False, fontsize=9, bbox_to_anchor=(0.5, 0.995))
        fig.text(0.5, 0.925, rf"Pressure condition 2, 3600 rpm (60 Hz), stable pressure;   $\theta$ = {th:5.1f}$^\circ$ (5$^\circ$ bin, median of ~10 revolutions)",
                 ha="center", fontsize=9)
        fig.tight_layout(rect=(0, 0, 1, 0.91))
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]).convert("P", palette=Image.ADAPTIVE, colors=64))
        plt.close(fig)
    frames[0].save(od / "gap_map.gif", save_all=True, append_images=frames[1:], duration=120, loop=0)
    # heat maps: one plot per file
    for tag, g, b in (("c01", g0, b0), ("wmap", g1, b1)):
        for f, xl in FILMS:
            fig, ax = plt.subplots(figsize=(6.0, 3.4))
            v = b[f]; vmax = np.nanpercentile(np.abs(v), 98)
            im = ax.pcolormesh(c, g[f], v.T, cmap="RdBu", vmin=-vmax, vmax=vmax, shading="nearest")
            cs = ax.contour(c, g[f], v.T, levels=[0.0], colors="k", linewidths=0.8)
            cb = fig.colorbar(im, ax=ax); cb.set_label(r"$h$ ($\mu$m)", fontsize=9)
            ax.set_xlabel(r"crank angle $\theta$ (deg)", fontsize=9); ax.set_ylabel(xl, fontsize=9)
            ax.set_xlim(0, 360); ax.tick_params(labelsize=8)
            fig.tight_layout(); fig.savefig(od / f"heatmap_{f}_{tag}.png", dpi=150); plt.close(fig)
    with open(od / "gap_map_bins.dat", "w", encoding="utf-8") as fh:
        fh.write('TITLE = "binned film profiles, PC2 3600 rpm stable"\nVARIABLES = "theta_deg" "x" "h_c01_um" "h_wmap_um"\n')
        for f, _ in FILMS:
            fh.write(f'ZONE T="{f}" I={len(g1[f])} J={len(c)}\n')
            for k, th in enumerate(c):
                h0 = np.interp(g1[f], g0[f], b0[f][k], left=np.nan, right=np.nan)
                for x, a, bb in zip(g1[f], h0, b1[f][k]):
                    fh.write(f"{th:.1f} {x:.5f} {a:.3f} {bb:.3f}\n")
    # summary
    for f, _ in FILMS:
        m0 = np.nanmin(b0[f], axis=1); m1 = np.nanmin(b1[f], axis=1)
        print(f"{f:11s} min-h over bins: C0.1 median {np.nanmedian(m0):6.1f}  neg bins {np.mean(m0 < 0) * 100:4.0f}% | wmap median {np.nanmedian(m1):6.1f}  neg bins {np.mean(m1 < 0) * 100:4.0f}%")


if __name__ == "__main__":
    main(*sys.argv[1:5])
