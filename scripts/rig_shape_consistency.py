"""How constant is the bush shape seen by the rig over the crank cycle? (PC2 60 Hz stable, 331 frames)

The bush is rigid, so its visible contour must be the same in every frame. Per frame:
  1. the tracker pose (wmap run, er_wmap.pkl) puts the visible template (r22_image_mean - 0.1 mm, as tracked)
     on the levelled frame (ck_wmap/lev_k.npy);
  2. along each template point's inward normal the image edge is located independently
     (field_kit edges.boundary: steepest dark -> bright step within +-8 px, NaN if weaker than 1 grey/px
     -> hidden or not seen);
  3. a per-frame rigid correction (tx, ty, rotation) is fitted to these offsets (least squares, 2 trims),
     the remainder = shape deviation of that frame.
Statistics over frames at each contour position s (only where seen) and per frame.
Outputs -> results/chamfer_profile/rig_shape_consistency/
"""
from __future__ import annotations
import json, pickle, sys, time
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "field_kit" / "lib")); sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "src"))  # the repo's bench imports mochi.common (src split 2026-11-27); boundary() is the kit's, same code
from bench.pipeline import edges as E  # noqa: E402
from bench.truth import Pose  # noqa: E402

import os
CASE = os.environ.get("RIG_CASE", "60")   # "60": PC2 60 Hz stable (default), "45": PC2 45 Hz stable, "seer60": SEER A 60 Hz
_SUFFIX = {"60": "", "45": "_45Hz", "seer60": "_seer_a_60Hz"}[CASE]
OUT = ROOT / ("results/chamfer_profile/rig_shape_consistency" + _SUFFIX); OUT.mkdir(parents=True, exist_ok=True)
SRC = json.loads((ROOT / "field_kit/shapes/r22_image_mean.json").read_text(encoding="utf-8"))
ER = pickle.load(open(Path.home() / "ws_tmp" / {"60": "er_wmap.pkl", "45": "er45_wmap.pkl", "seer60": "er_seer60_wmap.pkl"}[CASE], "rb"))
LEV = Path.home() / {"60": "ck_wmap", "45": "ck45_wmap", "seer60": "ck_seer60_wmap"}[CASE]
STEP = 0.03  # mm


def template(key):
    """visible contour (body frame), ordered arc (lower -> upper) then flat (upper -> lower); inward normals; s; segment."""
    b = SRC[key]; sgn = 1.0 if key == "BS" else -1.0
    p = np.radians(np.linspace(*b["arc_phi_deg"], 2000)); Rv = b["R"] - 0.1
    arc = np.c_[sgn * Rv * np.cos(p), Rv * np.sin(p)]
    if arc[-1, 1] < arc[0, 1]:
        arc = arc[::-1]
    fy = np.array(b["flat_y"]); o = np.argsort(-fy)
    flat = np.c_[sgn * (np.array(b["flat_x"])[o] + 0.1), fy[o]]
    out, seg = [], []
    for k, c in enumerate((arc, flat)):
        L = np.r_[0, np.cumsum(np.linalg.norm(np.diff(c, axis=0), axis=1))]
        ss = np.arange(0, L[-1], STEP)
        out.append(np.c_[np.interp(ss, L, c[:, 0]), np.interp(ss, L, c[:, 1])]); seg.append(np.full(len(ss), k))
    P = np.vstack(out); seg = np.concatenate(seg)
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    t = np.gradient(P, axis=0); n = np.c_[t[:, 1], -t[:, 0]]; n /= np.linalg.norm(n, axis=1, keepdims=True)
    cen = np.r_[sgn * 0.5 * (Rv + np.median(np.abs(flat[:, 0]))), 0.0]
    n *= np.sign(np.sum((cen - P) * n, axis=1))[:, None]  # inward
    return P, n, s, seg


def main(half=8.0, minr=1.0, tag="w8"):
    T = {k: template(k) for k in ("BS", "BD")}
    raw_p = OUT / f"offsets_raw_{tag}.npz"
    have = dict(np.load(raw_p)) if raw_p.exists() else {}
    nF = len(ER["dof"])
    off = {k: have.get(k, np.full((nF, len(T[k][0])), np.nan)) for k in ("BS", "BD")}
    done = have.get("done", np.zeros(nF, bool))
    t0 = time.time()
    for f in range(nF):
        if done[f]:
            continue
        img = np.load(LEV / f"lev_{f:04d}.npy"); e = E.EdgeImage(img, ER["cams"][f]); d = ER["dof"][f]
        poses = {"BS": Pose(d[5], d[3], d[4]), "BD": Pose(d[8], d[6], d[7])}
        for k in ("BS", "BD"):
            P, n, _, _ = T[k]
            pw = poses[k].to_world(P); nw = n @ np.array([[np.cos(poses[k].angle), -np.sin(poses[k].angle)],
                                                        [np.sin(poses[k].angle), np.cos(poses[k].angle)]]).T
            off[k][f] = E.boundary(e, pw, nw, half_px=half, min_resp=minr)
        done[f] = True
        if time.time() - t0 > 150:
            break
    np.savez(raw_p, BS=off["BS"], BD=off["BD"], done=done)
    print("frames done", int(done.sum()), "/", nF)


def rigid_resid(o, P, n, c):
    """fit o_i ~ n_i . (t + w x (P_i - c)) on the seen points, 2 trims at 3 sigma; return remainder and params."""
    m = np.isfinite(o)
    if m.sum() < 30:
        return np.full_like(o, np.nan), None
    r = P - c; A = np.c_[n[:, 0], n[:, 1], n[:, 1] * r[:, 0] - n[:, 0] * r[:, 1]]
    keep = m.copy()
    for _ in range(3):
        # ridge: a small prior (0.02 mm, 0.02 mm, 0.002 rad) keeps poorly seen frames from running away
        Ak = np.vstack([A[keep], np.diag([1 / 0.02, 1 / 0.02, 1 / 0.002]) * 1e-3])
        x = np.linalg.lstsq(Ak, np.r_[o[keep], 0, 0, 0], rcond=None)[0]
        res = o - A @ x
        sd = 1.4826 * np.median(np.abs(res[keep])) + 1e-6
        keep = m & (np.abs(res) < 3 * sd + 0.005)
    res[~m] = np.nan
    return res, x


def analyse(tag="w8"):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
                         "mathtext.fontset": "stix", "font.size": 9})
    z = np.load(OUT / f"offsets_raw_{tag}.npz"); od = OUT / tag; od.mkdir(exist_ok=True); th = np.degrees(np.asarray(ER["theta"])) % 360
    summ = {}
    for k, name in (("BS", "suction bush"), ("BD", "discharge bush")):
        P, n, s, seg = template(k); O = 1e3 * z[k]  # um, + = image edge inward of the template
        c = P.mean(0)
        R = np.full_like(O, np.nan); X = []
        for f in range(len(O)):
            r_, x_ = rigid_resid(O[f], P, n, c); R[f] = r_; X.append(x_)
        seen = np.isfinite(O)
        # outliers (another edge picked): |remainder| > 40 um counted separately
        bad = np.abs(R) > 40
        Rc = np.where(bad, np.nan, R)
        mean_s = np.nanmedian(Rc, axis=0); sd_s = 1.4826 * np.nanmedian(np.abs(Rc - mean_s), axis=0)
        frac_s = seen.mean(0)
        dev = Rc - mean_s                         # frame-to-frame part (template systematic removed)
        rms_f = np.sqrt(np.nanmean(dev ** 2, axis=1)); raw_rms_f = np.sqrt(np.nanmean(np.where(bad, np.nan, O) ** 2, axis=1))
        frac_f = seen.mean(1)
        res = dict(points=int(len(s)), contour_mm=float(s[-1]),
                   seen_fraction_median=float(np.median(frac_f)), seen_fraction_range=[float(frac_f.min()), float(frac_f.max())],
                   outlier_fraction=float(np.nansum(bad) / max(seen.sum(), 1)),
                   frame_to_frame_sigma_um=dict(all=float(np.nanmedian(sd_s)), arc=float(np.nanmedian(sd_s[seg == 0])),
                                                flat=float(np.nanmedian(sd_s[seg == 1])), p90=float(np.nanpercentile(sd_s, 90))),
                   per_frame_rms_um=dict(median=float(np.nanmedian(rms_f)), p90=float(np.nanpercentile(rms_f, 90)), max=float(np.nanmax(rms_f))),
                   per_frame_raw_rms_um=dict(median=float(np.nanmedian(raw_rms_f)), p90=float(np.nanpercentile(raw_rms_f, 90))),
                   template_minus_image_um=dict(arc_med=float(np.nanmedian(mean_s[seg == 0])), flat_med=float(np.nanmedian(mean_s[seg == 1])),
                                                abs_p90=float(np.nanpercentile(np.abs(mean_s), 90))),
                   rigid_correction_um=dict(tx_abs_med=float(np.nanmedian([abs(x[0]) for x in X if x is not None])),
                                            ty_abs_med=float(np.nanmedian([abs(x[1]) for x in X if x is not None])),
                                            rot_urad_abs_med=float(1e3 * np.nanmedian([abs(x[2]) for x in X if x is not None]))))
        summ[k] = res
        print(k, json.dumps(res))
        # figure 1: per-position systematic and frame-to-frame scatter
        fig, ax = plt.subplots(figsize=(7.2, 3.0))
        ax.axhline(0, color="#999999", lw=0.6)
        ax.fill_between(s, mean_s - sd_s, mean_s + sd_s, color="#bbbbbb", lw=0, label=r"frame-to-frame scatter ($\pm\sigma$)")
        ax.plot(s, mean_s, "k-", lw=1.0, label="median over frames (template vs image)")
        sa = s[seg == 0][-1]
        ax.axvline(sa, color="#999999", lw=0.7, ls="--")
        ax.text(sa / 2, 1.02, "arc", transform=ax.get_xaxis_transform(), ha="center", fontsize=8)
        ax.text((sa + s[-1]) / 2, 1.02, "flat", transform=ax.get_xaxis_transform(), ha="center", fontsize=8)
        ax2 = ax.twinx(); ax2.plot(s, 100 * frac_s, "-", color="#1f77b4", lw=0.8, alpha=0.7); ax2.set_ylim(0, 300)
        ax2.set_ylabel("frames where seen (%)", color="#1f77b4"); ax2.set_yticks([0, 50, 100])
        ax.set_xlim(0, s[-1]); ax.set_ylim(-25, 25)
        ax.set_xlabel(r"contour coordinate $s$ (mm): arc (lower $\rightarrow$ upper), then flat")
        ax.set_ylabel(r"edge offset after rigid fit ($\mu$m)")
        ax.legend(loc="lower left", frameon=False, fontsize=7)
        fig.tight_layout(); fig.savefig(od / f"{k}_offset_along_contour.png", dpi=200); plt.close(fig)
        # figure 2: map over crank angle
        o = np.argsort(th)
        fig, ax = plt.subplots(figsize=(7.2, 3.6))
        im = ax.imshow(dev[o].T, aspect="auto", origin="lower", cmap="RdBu_r", vmin=-15, vmax=15,
                       extent=(0, len(o), 0, s[-1]), interpolation="nearest")
        ax.set_xticks(np.searchsorted(th[o], np.arange(0, 361, 60)).clip(0, len(o) - 1)); ax.set_xticklabels([f"{v}" for v in range(0, 361, 60)])
        ax.set_xlabel(r"crank angle $\theta$ (deg), frames sorted by angle")
        ax.set_ylabel(r"$s$ (mm)"); ax.axhline(sa, color="k", lw=0.6, ls="--")
        cb = fig.colorbar(im, ax=ax); cb.set_label(r"frame deviation ($\mu$m); white = hidden")
        fig.tight_layout(); fig.savefig(od / f"{k}_deviation_map.png", dpi=200); plt.close(fig)
        # figure 3: per-frame RMS and seen fraction vs crank angle
        fig, ax = plt.subplots(figsize=(7.2, 2.8))
        ax.plot(th, rms_f, "k.", ms=3, label="per-frame RMS deviation")
        ax.set_xlim(0, 360); ax.set_xlabel(r"crank angle $\theta$ (deg)"); ax.set_ylabel(r"RMS ($\mu$m)"); ax.set_ylim(0, None)
        ax2 = ax.twinx(); ax2.plot(th, 100 * frac_f, ".", color="#1f77b4", ms=3); ax2.set_ylabel("contour seen (%)", color="#1f77b4"); ax2.set_ylim(0, 105)
        fig.tight_layout(); fig.savefig(od / f"{k}_per_frame_vs_theta.png", dpi=200); plt.close(fig)
        with open(od / f"{k}_offset_along_contour.dat", "w", encoding="utf-8") as fh:
            fh.write(f'TITLE = "{name}: rig edge offset over 331 frames"\nVARIABLES = "s_mm" "segment" "median_um" "sigma_um" "seen_frac"\nZONE T="template points" I={len(s)}\n')
            for i in range(len(s)):
                fh.write(f"{s[i]:.4f} {seg[i]} {mean_s[i]:.3f} {sd_s[i]:.3f} {frac_s[i]:.3f}\n")
        with open(od / f"{k}_per_frame.dat", "w", encoding="utf-8") as fh:
            fh.write(f'TITLE = "{name}: per frame"\nVARIABLES = "frame" "theta_deg" "rms_um" "seen_frac"\nZONE T="frames" I={len(th)}\n')
            for f in range(len(th)):
                fh.write(f"{f} {th[f]:.2f} {rms_f[f]:.3f} {frac_f[f]:.4f}\n")
    (od / "summary.json").write_text(json.dumps(summ, indent=1), encoding="utf-8")


if __name__ == "__main__":
    # python rig_shape_consistency.py [run|analyse] tag half_px min_resp
    cmd, tag = sys.argv[1], sys.argv[2]
    if cmd == "run":
        main(float(sys.argv[3]), float(sys.argv[4]), tag)
    else:
        analyse(tag)
