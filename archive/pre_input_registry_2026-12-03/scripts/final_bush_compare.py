"""Final bush comparison: rig visible contour vs microscope (flat-datum) contours, one PNG per bush.

Common frame = drawing frame of the flat-datum placement (flat x = +-3.992, arc R 7.972, fillets 0.5; scale from the drawing).
Everything is drawn as the inward distance from the drawing outline (true wall) along the outline coordinate s:
  microscope E_wall (rebuilt from all photos, median), microscope E_edge (median; band = photo-to-photo spread),
  rig visible contour, 2700 RPM template (field_kit/shapes/r22_image_mean.json - 0.1 mm) placed by a rigid fit to the
  microscope E_edge (rotation + translation, scale fixed: both frames absolute),
  rig visible edge of the PC2 60 Hz 3600 RPM record = template + median offset over its 331 frames
  (rig_shape_consistency/offsets_raw_w4.npz), same placement, where seen in >= 30 % of the frames.
Outputs -> results/chamfer_profile/flat_datum/Bush_<suc|dis>_final_compare.png / .dat
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parent))
import flat_datum_rebuild as RB  # noqa: E402
import flat_datum_vs_rig as VR  # noqa: E402
import rig_shape_consistency as RC  # noqa: E402
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FD = ROOT / "results/chamfer_profile/flat_datum"
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
                     "mathtext.fontset": "stix", "font.size": 9})


def depth(Q, P, s, nrm, tree):
    _, i = tree.query(Q)
    return s[i], -1e3 * np.sum((Q - P[i]) * nrm[i], axis=1)   # um, + = inward from the true wall


def main():
    z = np.load(ROOT / "results/chamfer_profile/rig_shape_consistency/offsets_raw_w4.npz")
    for part, key, mirror, title in (("Bush_suc", "BS", False, "Suction bush"), ("Bush_dis", "BD", True, "Discharge bush")):
        sgn = 1.0 if part == "Bush_suc" else -1.0
        P, s, nrm, mk = RB.outline_s(sgn); tree = cKDTree(P)
        ph = RB.photos(part, "placement_flatdatum.json")
        R = RB.consensus(ph, P, s, nrm, mk["L"])
        # rigid placement of the rig contour onto the microscope E_edge (scale fixed)
        E, L = VR.edge_points(part, "placement_flatdatum.json")
        V, _, _ = VR.rig(part)
        x, dres, _ = VR.fit(E, V, "rigid", mirror)
        Rot = np.array([[np.cos(x[0]), -np.sin(x[0])], [np.sin(x[0]), np.cos(x[0])]])
        place = lambda Q: Q @ Rot.T + x[1:3]
        # rig template points (kit body frame, same construction as the tracker) and the 3600 RPM median offsets
        Pt, nt, st, seg = RC.template(key)
        O = 1e3 * z[key]                                   # um, + = image edge inward of the template
        Rr = np.array([RC.rigid_resid(O[f], Pt, nt, Pt.mean(0))[0] for f in range(len(O))])
        Rr[np.abs(Rr) > 40] = np.nan
        seen = np.isfinite(Rr).mean(0); med = np.nanmedian(Rr, axis=0)
        s_t, d_t = depth(place(Pt), P, s, nrm, tree)
        Q36 = Pt + nt * (np.nan_to_num(med)[:, None] / 1e3)
        s_36, d_36 = depth(place(Q36), P, s, nrm, tree)
        ok36 = seen >= 0.3
        # the rig template has sharp corners (no fillets): do not draw it across the fillet zones
        fil = lambda ss: (ss < mk["fillet_lo_end"]) | ((ss > mk["arc_end"]) & (ss < mk["fillet_hi_end"]))
        d_t = np.where(fil(s_t), np.nan, d_t); d_36 = np.where(fil(s_36), np.nan, d_36)
        def broken(ss, dd, gap=0.3):
            """sorted by s, NaN inserted where consecutive points are more than ``gap`` mm apart (no line across)."""
            o = np.argsort(ss); ss, dd = ss[o], dd[o]
            m = np.isfinite(dd); ss, dd = ss[m], dd[m]
            cut = np.flatnonzero(np.diff(ss) > gap) + 1
            return np.insert(ss, cut, np.nan), np.insert(dd, cut, np.nan)
        o1 = np.argsort(s_t)
        fig, ax = plt.subplots(figsize=(7.4, 3.6))
        ax.fill_between(R["s"], -R["edge"] - R["w_spread"] / 2, -R["edge"] + R["w_spread"] / 2, color="#c6dbef", lw=0,
                        label="microscope $E_{edge}$: photo-to-photo spread")
        ax.plot(R["s"], -R["wall"], "-", color="#555555", lw=1.0, label="microscope $E_{wall}$ (true side wall), median of photos")
        ax.plot(R["s"], -R["edge"], "-", color="#1f77b4", lw=1.4, label="microscope $E_{edge}$ (end-face edge), median of photos")
        ax.plot(*broken(s_t, d_t), "-", color="#ff7f0e", lw=1.2, label="rig visible, 2700 RPM template (rigid fit, scale fixed)")
        d36 = np.where(ok36, d_36, np.nan); o2 = np.argsort(s_36)
        ax.plot(*broken(s_36, d36), "-", color="#d62728", lw=1.0, label=r"rig visible, 3600 RPM record (median of 331 frames, seen $\geq$ 30 %)")
        ax.axhline(100, color="#999999", lw=0.7, ls=":", label="kit default chamfer C0.1")
        for xv in (mk["fillet_lo_end"], mk["arc_end"], mk["fillet_hi_end"]):
            ax.axvline(xv, color="#999999", lw=0.6, ls="--")
        for a_, b_, t_ in ((0, mk["fillet_lo_end"], "F"), (mk["fillet_lo_end"], mk["arc_end"], "arc"),
                           (mk["arc_end"], mk["fillet_hi_end"], "F"), (mk["fillet_hi_end"], mk["L"], "flat")):
            ax.text((a_ + b_) / 2, 1.01, t_, transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=8)
        ax.set_xlim(0, mk["L"]); ax.set_ylim(400, -40)   # inward downward, wall at top
        ax.set_xlabel(r"contour coordinate $s$ along the drawing outline (mm): lower corner $\rightarrow$ arc $\rightarrow$ upper corner $\rightarrow$ flat")
        ax.set_ylabel(r"inward distance from the true wall ($\mu$m)")
        ax.set_title(f"{title}: rig visible contour vs microscope", fontsize=10, pad=14)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False, fontsize=7.5)
        fig.tight_layout(); fig.savefig(FD / f"{part}_final_compare.png", dpi=220); plt.close(fig)
        # numbers: rig - microscope edge (um, + = rig edge further inward), on arc and flat
        e_at = lambda ss: np.interp(ss, R["s"], np.where(np.isfinite(R["edge"]), -R["edge"], np.nan))
        seg_of = lambda ss: np.where((ss >= mk["fillet_lo_end"]) & (ss < mk["arc_end"]), 0, np.where(ss >= mk["fillet_hi_end"], 1, -1))
        out = {}
        for nm, ss, dd, m in (("2700 template", s_t, d_t, np.ones_like(s_t, bool)), ("3600 record", s_36, d_36, ok36)):
            diff = dd - e_at(ss); sg = seg_of(ss)
            out[nm] = [float(np.nanmedian(diff[m & (sg == k)])) for k in (0, 1)]
        print(f"{part}: rigid fit rot {np.degrees(x[0]):+.3f} deg, t ({1e3 * x[1]:+.1f}, {1e3 * x[2]:+.1f}) um | rig - microscope E_edge "
              f"(+ = rig further inward): 2700 arc {out['2700 template'][0]:+.1f} flat {out['2700 template'][1]:+.1f} um; "
              f"3600 arc {out['3600 record'][0]:+.1f} flat {out['3600 record'][1]:+.1f} um")
        with open(FD / f"{part}_final_compare.dat", "w", encoding="utf-8") as fh:
            fh.write(f'TITLE = "{title}: inward distance from the true wall (um)"\n')
            fh.write('VARIABLES = "s_mm" "d_um"\n')
            for nm, ss, dd in (("microscope E_wall", R["s"], -R["wall"]), ("microscope E_edge", R["s"], -R["edge"]),
                               ("rig 2700 template", s_t[o1], d_t[o1]), ("rig 3600 record", s_36[o2], d36[o2])):
                m = np.isfinite(dd)
                fh.write(f'ZONE T="{nm}" I={int(m.sum())}\n')
                for a_, b_ in zip(np.asarray(ss)[m], np.asarray(dd)[m]):
                    fh.write(f"{a_:.4f} {b_:.2f}\n")


if __name__ == "__main__":
    main()
