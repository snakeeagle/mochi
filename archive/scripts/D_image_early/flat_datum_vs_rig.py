"""Microscope end-face edge (E_edge) vs the rig's visible bush contour, for the flat-datum placement and,
for reference, the earlier manual placement (2026-11-16).

Rig visible contour: bush_contour_merge.model(part) = field_kit/shapes/r22_image_mean.json - 0.1 mm (what the
rig tracker sees; rig scale from the vane width). Flat-datum microscope frame: drawing (flat x = +-3.992,
arc R 7.972 about the origin), scale from the drawing -> both are absolute, independent of each other.
The manual placement was aligned by eye to the rig contour, so its comparison is not independent.

Fits of microscope E_edge points to the rig contour (signed normal distance, + = microscope edge outside):
  direct    : no fit (frames assumed equal: arc centre at the origin, flat parallel to y)
  rigid     : rotation + translation, scale fixed 1 (both absolute)
  rigid+k   : + common scale k (k = microscope / rig size: the rig contour is scaled by k)
  tilt      : + a (y/x scale), c (shear), as in microscope_vs_rig_tilt.py
Frame-independent check: visible width = (arc apex x) - (flat x) of each contour.
Writes results/chamfer_profile/flat_datum/vs_rig.json, PNG of the offset along the contour, .dat
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parent))
import bush_contour_merge as M  # noqa: E402
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FD = ROOT / "results/chamfer_profile/flat_datum"; MG = ROOT / "results/chamfer_profile/merge"
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
                     "mathtext.fontset": "stix", "font.size": 9})


def edge_points(part, placement_file):
    d = json.loads((MG / placement_file).read_text(encoding="utf-8"))["parts"][part]
    P, L = [], []
    for e in d:
        if not e.get("use", True):
            continue
        z = np.load(FD / f"pts_{part}_{Path(e['file']).stem}.npz")
        f = -1.0 if e.get("flip", 1) == -1 else 1.0
        m = np.isin(z["lab"], ["arc_convex", "flat"])
        P.append(M.sim(z["E"][m] * [f, -1], e["scale_um_px"] / 1e3, e["theta_rad"], np.array(e["t"])))
        L.append(z["lab"][m])
    return np.vstack(P), np.concatenate(L)


def rig(part, n=6000):
    m = M.model(part)
    s = np.linspace(0, m["L"], n)
    V = np.c_[np.interp(s, m["s"], m["poly"][:, 0]), np.interp(s, m["s"], m["poly"][:, 1])]
    return V, s, m


def signed(P, V):
    tree = cKDTree(V); _, i = tree.query(P)
    i0 = np.clip(i, 1, len(V) - 2)
    tg = V[i0 + 1] - V[i0 - 1]; tg /= np.linalg.norm(tg, axis=1, keepdims=True)
    nrm = np.c_[tg[:, 1], -tg[:, 0]]
    cen = V.mean(0)
    sgn = np.sign(np.sum((V[i0] - cen) * nrm, axis=1)); nrm = nrm * sgn[:, None]   # outward
    return np.sum((P - V[i]) * nrm, axis=1), i


def fit(P, V, mode, mirror):
    # transform the RIG contour onto the microscope points: V' = k R(th) L V + t
    def T(x):
        th, tx, ty = x[:3]; k = x[3] if mode != "rigid" else 1.0
        a, c = (x[4], x[5]) if mode == "tilt" else (1.0, 0.0)
        Lm = np.array([[1.0, 0.0], [(-c if mirror else c), a]])
        A = k * np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]]) @ Lm
        return V @ A.T + [tx, ty]

    def res(x):
        return signed(P, T(x))[0]
    x0 = np.r_[0, 0, 0, 1.0, 1.0, 0.0][: 3 + (mode != "rigid") + 2 * (mode == "tilt")]
    lb = np.r_[-0.1, -1, -1, 0.9, 0.95, -0.05][: len(x0)]; ub = np.r_[0.1, 1, 1, 1.1, 1.05, 0.05][: len(x0)]
    for _ in range(3):
        r = least_squares(res, x0, bounds=(lb, ub), loss="soft_l1", f_scale=0.01); x0 = r.x
    return r.x, res(r.x), T(r.x)


def width(Q, sgn):
    """arc apex x minus flat x (in the body frame, sign-corrected)."""
    x = sgn * Q[:, 0]
    return float(np.percentile(x, 99.8)), float(np.percentile(x, 5))


def main():
    out = {}
    for part, mirror in (("Bush_suc", False), ("Bush_dis", True)):
        sg = 1.0 if part == "Bush_suc" else -1.0
        V, s, m = rig(part)
        out[part] = {}
        for meth, pf in (("flat_datum", "placement_flatdatum.json"), ("manual", "placement_manual.json")):
            P, L = edge_points(part, pf)
            arc = L == "arc_convex"; fl = L == "flat"
            r = {}
            d0, i0 = signed(P, V)
            r["direct"] = dict(arc_med_um=float(1e3 * np.median(d0[arc])), flat_med_um=float(1e3 * np.median(d0[fl])),
                               abs_med_um=float(1e3 * np.median(np.abs(d0))))
            for mode in ("rigid", "rigid+k", "tilt"):
                x, d, Vt = fit(P, V, mode, mirror)
                r[mode] = dict(x=[float(v) for v in x], arc_med_um=float(1e3 * np.median(d[arc])), flat_med_um=float(1e3 * np.median(d[fl])),
                               abs_med_um=float(1e3 * np.median(np.abs(d))), rms_um=float(1e3 * np.sqrt(np.mean(np.minimum(np.abs(d), 0.05) ** 2))))
            # visible width (frame independent): microscope edge from arc fit + flat line, rig from the model
            xa = sg * P[arc][:, 0]; ya = P[arc][:, 1]
            near = np.abs(ya) < 0.3
            apex = float(np.median(xa[near])) if near.sum() >= 3 else float("nan")
            flat_x = float(np.median(sg * P[fl][:, 0]))
            r["width_mm"] = dict(microscope_edge=float(apex - flat_x), apex_x=apex, flat_x=flat_x, n_apex=int(near.sum()))
            out[part][meth] = r
            # offset along the rig contour (direct), for the flat-datum case
            if meth == "flat_datum":
                sp = s[i0]; edges = np.arange(0, m["L"] + 0.25, 0.25); cen = 0.5 * (edges[1:] + edges[:-1])
                med = np.array([np.median(d0[(sp >= a) & (sp < b)]) if ((sp >= a) & (sp < b)).sum() >= 5 else np.nan
                                for a, b in zip(edges[:-1], edges[1:])])
                _, dr, _ = fit(P, V, "rigid", mirror)
                med_r = np.array([np.median(dr[(sp >= a) & (sp < b)]) if ((sp >= a) & (sp < b)).sum() >= 5 else np.nan
                                  for a, b in zip(edges[:-1], edges[1:])])
                fig, ax = plt.subplots(figsize=(7.2, 3.0))
                ax.axhline(0, color="#999999", lw=0.7)
                ax.plot(cen, 1e3 * med, "k-", lw=1.3, label="direct (drawing frame = rig frame)")
                ax.plot(cen, 1e3 * med_r, "-", color="#1f77b4", lw=1.1, label="after rigid alignment (scale fixed)")
                ax.axvline(m["s_arc_end"], color="#999999", lw=0.7, ls="--")
                ax.text(m["s_arc_end"] / 2, 1.02, "arc", transform=ax.get_xaxis_transform(), ha="center", fontsize=8)
                ax.text((m["s_arc_end"] + m["L"]) / 2, 1.02, "flat", transform=ax.get_xaxis_transform(), ha="center", fontsize=8)
                ax.set_xlim(0, m["L"]); ax.set_xlabel(r"rig contour coordinate $s$ (mm)")
                ax.set_ylabel(r"microscope $E_{edge}$ $-$ rig visible ($\mu$m)")
                ax.legend(loc="lower left", frameon=False, fontsize=8)
                fig.tight_layout(); fig.savefig(FD / f"{part}_vs_rig_offset.png", dpi=200); plt.close(fig)
                with open(FD / f"{part}_vs_rig_offset.dat", "w", encoding="utf-8") as fh:
                    fh.write(f'TITLE = "{part}: microscope E_edge minus rig visible contour"\nVARIABLES = "s_mm" "direct_um" "rigid_um"\nZONE T="0.25 mm" I={len(cen)}\n')
                    for a_, b_, c_ in zip(cen, med, med_r):
                        fh.write(f"{a_:.3f} {1e3 * b_:.2f} {1e3 * c_:.2f}\n")
        vm = np.c_[sg * V[:, 0], V[:, 1]]
        va = vm[s < m["s_arc_end"]]; ap = float(np.median(va[np.abs(va[:, 1]) < 0.3, 0]))
        out[part]["rig_visible_width_mm"] = float(ap - np.median(vm[s > m["s_arc_end"], 0]))
        out[part]["rig_visible"] = dict(apex_x=ap, flat_x=float(np.median(vm[s > m["s_arc_end"], 0])), R=float(m["R"]))
        print(f"=== {part}: rig visible width {out[part]['rig_visible_width_mm']:.4f} mm  (apex {out[part]['rig_visible']['apex_x']:.4f}, flat {out[part]['rig_visible']['flat_x']:.4f})")
        for meth in ("flat_datum", "manual"):
            r = out[part][meth]; w = r["width_mm"]
            print(f"  {meth:10s} microscope edge width {w['microscope_edge']:.4f} mm (apex {w['apex_x']:.4f}, flat {w['flat_x']:.4f}, apex pts {w['n_apex']})")
            for mode in ("direct", "rigid", "rigid+k", "tilt"):
                q = r[mode]; extra = ""
                if mode == "rigid+k":
                    extra = f"  k(microscope/rig size) = {q['x'][3]:.4f}"
                if mode == "tilt":
                    extra = f"  k {q['x'][3]:.4f} a {q['x'][4]:.4f} c {q['x'][5]:+.4f}"
                print(f"     {mode:8s} offset arc {q['arc_med_um']:+6.1f}  flat {q['flat_med_um']:+6.1f} um   |d| median {q['abs_med_um']:5.1f} um{extra}")
    # label check: microscope bush A against rig bush B (A != B: x mirrored), flat-datum points
    out["assignment_test"] = []
    print("=== assignment test (flat datum): microscope -> rig")
    for mic in ("Bush_suc", "Bush_dis"):
        P, L = edge_points(mic, "placement_flatdatum.json")
        for rigp, mirror in (("Bush_suc", False), ("Bush_dis", True)):
            Q = P * [(-1.0 if mic != rigp else 1.0), 1.0]
            Vr, _, _ = rig(rigp); arc = L == "arc_convex"; fl = L == "flat"
            row = dict(microscope=mic, rig=rigp)
            for mode in ("rigid", "rigid+k"):
                x, d, _ = fit(Q, Vr, mode, mirror)
                row[mode] = dict(arc_med_um=float(1e3 * np.median(d[arc])), flat_med_um=float(1e3 * np.median(d[fl])),
                                 abs_med_um=float(1e3 * np.median(np.abs(d))), k=float(x[3]) if mode != "rigid" else 1.0)
            out["assignment_test"].append(row)
            print(f"  {mic} -> {rigp}: rigid arc {row['rigid']['arc_med_um']:+6.1f} flat {row['rigid']['flat_med_um']:+6.1f} |d| {row['rigid']['abs_med_um']:5.1f} um"
                  f" | rigid+k k {row['rigid+k']['k']:.4f} |d| {row['rigid+k']['abs_med_um']:5.1f} um")
    (FD / "vs_rig.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
