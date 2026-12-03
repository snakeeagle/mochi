"""w(s) of the bushes from the flat-datum placement (flat_datum_place.py).

Each photo: rotation + x from its own straight flat (E_wall), y + scale from arc/fillet against the
drawing outline (R = 7.972 mm, d = 3.992 mm, corner fillet 0.5 mm). Here the per-photo points are mapped
into that frame and w = w_px * scale is collected along the arc (angle phi) and the flat (y).
Outputs -> results/chamfer_profile/flat_datum/
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import flat_datum_place as F  # noqa: E402
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OD = ROOT / "results/chamfer_profile/flat_datum"
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
                     "mathtext.fontset": "stix", "font.size": 9})


def tf(x, Q):
    c, s_ = np.cos(x[0]), np.sin(x[0])
    return x[1] * (Q @ np.array([[c, s_], [-s_, c]])) + x[2:4]


def binned(v, w, edges, nmin=5):
    cen = 0.5 * (edges[1:] + edges[:-1])
    med = np.array([np.median(w[(v >= a) & (v < b)]) if ((v >= a) & (v < b)).sum() >= nmin else np.nan
                    for a, b in zip(edges[:-1], edges[1:])])
    return cen, med


def main():
    pl = json.loads((ROOT / "results/chamfer_profile/merge/placement_flatdatum.json").read_text(encoding="utf-8"))
    man = json.loads((ROOT / "results/chamfer_profile/merge/placement_manual.json").read_text(encoding="utf-8"))
    summ = {}
    for part in ("Bush_suc", "Bush_dis"):
        sgn = 1.0 if part == "Bush_suc" else -1.0
        outline, _ = F.drawing_outline(sgn)
        mscale = {e["file"]: e["scale_um_px"] for e in man["parts"][part]}
        arc_rows, flat_rows, per = [], [], []
        fig, ax = plt.subplots(figsize=(4.0, 6.4))
        ax.plot(outline[:, 0], outline[:, 1], "k-", lw=0.8, label="drawing outline (true wall)")
        cmap = plt.get_cmap("tab10")
        for k, e in enumerate(pl["parts"][part]):
            if not e["use"]:
                continue
            z = np.load(OD / f"pts_{part}_{Path(e['file']).stem}.npz")
            x = z["x"]; lab = z["lab"]
            qw = tf(x, z["Wl"] * [1, -1]); qe = tf(x, z["E"] * [1, -1]); w = 1e3 * z["w_px"] * x[1]   # um
            ax.plot(qw[:, 0], qw[:, 1], ".", ms=1.2, color=cmap(k % 10))
            ax.plot(qe[:, 0], qe[:, 1], ".", ms=0.6, color=cmap(k % 10), alpha=0.35)
            a = lab == "arc_convex"; f = lab == "flat"
            phi = np.degrees(np.arctan2(qw[a, 1], sgn * qw[a, 0]))
            arc_rows += [(e["file"], p_, w_) for p_, w_ in zip(phi, w[a])]
            flat_rows += [(e["file"], y_, w_) for y_, w_ in zip(qw[f, 1], w[f])]
            per.append(dict(file=e["file"], scale_flat_datum=e["scale_um_px"], scale_manual=mscale.get(e["file"]),
                            rot_deg=float(np.degrees(e["theta_rad"])), rms_um=e["fit"]["rms_um"],
                            fillet_pts=e["fit"]["n"]["fillet"],
                            w_arc_med=float(np.median(w[a])) if a.sum() else None,
                            w_flat_med=float(np.median(w[f])) if f.sum() else None))
        ax.set_aspect("equal"); ax.set_xlabel(r"$x$ (mm)"); ax.set_ylabel(r"$y$ (mm)")
        ax.set_title(f"{part}: E_wall (dots) and E_edge (faint) on the drawing", fontsize=9)
        fig.tight_layout(); fig.savefig(OD / f"{part}_placement_on_drawing.png", dpi=200); plt.close(fig)

        res = {}
        for name, rows, edges, xl in (("arc", arc_rows, np.arange(-60, 60.1, 2.5), r"arc angle $\varphi$ (deg)"),
                                      ("flat", flat_rows, np.arange(-6.5, 6.51, 0.25), r"flat position $y$ (mm)")):
            v = np.array([r[1] for r in rows]); w = np.array([r[2] for r in rows])
            cen, med = binned(v, w, edges)
            fig, ax = plt.subplots(figsize=(6.4, 3.0))
            files = sorted({r[0] for r in rows})
            for k, fn in enumerate(files):
                m = np.array([r[0] == fn for r in rows])
                ax.plot(v[m], w[m], ".", ms=2, color=cmap(k % 10), alpha=0.6)
            ax.plot(cen, med, "k-", lw=1.4, label="median (bins)")
            ax.set_xlabel(xl); ax.set_ylabel(r"chamfer band width $w$ ($\mu$m)"); ax.set_ylim(0, None)
            ax.legend(loc="lower right", frameon=False, fontsize=8)
            fig.tight_layout(); fig.savefig(OD / f"{part}_w_{name}.png", dpi=200); plt.close(fig)
            with open(OD / f"{part}_w_{name}.dat", "w", encoding="utf-8") as fh:
                fh.write(f'TITLE = "{part} chamfer width on the {name}, flat-datum placement"\n'
                         f'VARIABLES = "{"phi_deg" if name == "arc" else "y_mm"}" "w_med_um"\nZONE T="bins" I={len(cen)}\n')
                for a_, b_ in zip(cen, med):
                    fh.write(f"{a_:.3f} {b_:.2f}\n")
            res[name] = dict(median_um=float(np.nanmedian(med)), bins=int(np.isfinite(med).sum()),
                             p10_um=float(np.nanpercentile(med, 10)), p90_um=float(np.nanpercentile(med, 90)))
        summ[part] = dict(w=res, photos=per)
        print(part, json.dumps(res))
        for p in per:
            print(f"  {p['file'][13:30]:17s} scale {p['scale_flat_datum']:6.3f} (manual {p['scale_manual'] or float('nan'):6.3f})"
                  f" rot {p['rot_deg']:6.2f}  fillet pts {p['fillet_pts']:3d}  w arc {p['w_arc_med'] or float('nan'):5.0f} flat {p['w_flat_med'] or float('nan'):5.0f}")
    (OD / "flat_datum_summary.json").write_text(json.dumps(summ, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
