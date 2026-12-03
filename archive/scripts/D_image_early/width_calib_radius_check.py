"""Held-out check: calibrate each photo with the bush WIDTH only, then measure the arc RADIUS and compare.

Per photo (E_wall points, image px, from flat_datum/pts_*.npz):
  flat line (RANSAC) -> normal n towards the arc, tangent t
  arc points in (t, h) with h = distance from the flat line:
      h(t) = W - R + sqrt(R^2 - (t - t0)^2)        (circle whose centre lies behind the flat)
  fit W (width at the apex), R, t0 in px (soft-L1). Width-only calibration: scale = 3.980 mm / W_px
  -> R_mm = R_px * scale, compared with the drawing R = 7.972 mm. Only photos whose apex (t0) lies inside the
  observed arc are a real width measurement; the others extrapolate W and are reported separately.
Writes results/chamfer_profile/flat_datum/width_calib_radius_check.json (+ .dat, one PNG)
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, str(Path(__file__).resolve().parent))
import flat_datum_place as F  # noqa: E402
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FD = ROOT / "results/chamfer_profile/flat_datum"
W_DRAW = 3.980; R_DRAW = 0.5 * 15.944
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
                     "mathtext.fontset": "stix", "font.size": 9})


# dot-grid calibration, Cali/WIN_20261113_20_04_51 (63 dots, rms 0.25 px): radial distortion about the image centre
# p_u = c + (p - c)(1 + k1 r^2 + k2 r^4), r = |p - c| / 320, and the lattice metric (pixel anisotropy / skew)
CAL = None


def calib():
    global CAL
    if CAL is None:
        import microscope_grid_calib as C
        from scipy.spatial import cKDTree
        f = ROOT / "Component_profile/Cali/WIN_20261113_20_04_51_Pro.jpg"
        p, _ = C.dots(f); c0 = np.array([319.5, 239.5])
        t = cKDTree(p); d, i = t.query(p, k=5); v = (p[i[:, 1:]] - p[:, None, :]).reshape(-1, 2)
        v = v[np.linalg.norm(v, axis=1) < 1.3 * np.median(d[:, 1])]; ang = np.arctan2(v[:, 1], v[:, 0]) % np.pi
        a1 = np.median(ang[ang < np.pi / 2]) if (ang < np.pi / 2).sum() > (ang >= np.pi / 2).sum() else np.median(ang)
        e1 = np.array([np.cos(a1), np.sin(a1)]) * np.median(d[:, 1]); e2 = np.array([-e1[1], e1[0]])
        o = p[np.argmin(np.linalg.norm(p - c0, axis=1))]; ij = np.round(np.linalg.solve(np.c_[e1, e2], (p - o).T).T)

        def res(q):
            A = q[:4].reshape(2, 2); r2 = ((p - c0) ** 2).sum(1) / 320 ** 2
            pu = c0 + (p - c0) * (1 + q[6] * r2 + q[7] * r2 ** 2)[:, None]
            return (pu - (ij @ A.T + q[4:6])).ravel()
        q = least_squares(res, np.r_[np.c_[e1, e2].ravel(), o, 0, 0]).x
        M = np.linalg.inv(q[:4].reshape(2, 2)); M = M / np.sqrt(abs(np.linalg.det(M)))   # shape-only (area-preserving)
        if np.linalg.det(M) < 0:
            M = M @ np.diag([1, -1])
        # remove the rotation part (keep the symmetric stretch) so that only anisotropy/skew is corrected
        U, S, Vt = np.linalg.svd(M); M = Vt.T @ np.diag(S) @ Vt
        CAL = dict(c0=c0, k1=float(q[6]), k2=float(q[7]), M=M)
    return CAL


def correct(uv, mode):
    if mode == "raw":
        return uv
    c = calib(); r2 = ((uv - c["c0"]) ** 2).sum(1) / 320 ** 2
    pu = c["c0"] + (uv - c["c0"]) * (1 + c["k1"] * r2 + c["k2"] * r2 ** 2)[:, None]
    if mode == "dist":
        return pu
    return c["c0"] + (pu - c["c0"]) @ c["M"].T


def one(part, f, mode="raw"):
    z = np.load(FD / f"pts_{part}_{f.stem}.npz")
    P = correct(z["Wl"], mode) * [1, -1]; lab = z["lab"]
    fl = np.where(lab == "flat")[0]; inl = F.ransac_line(P[fl]); Fp = P[fl][inl]
    mu = Fp.mean(0); _, _, vt = np.linalg.svd(Fp - mu); tdir = vt[0]; n = np.array([-tdir[1], tdir[0]])
    A = P[lab == "arc_convex"]
    if np.median((A - mu) @ n) < 0:
        n = -n
    t = (A - mu) @ tdir; h = (A - mu) @ n
    far = h > 0.3 * h.max()   # stay away from the corner fillets (arc meets fillet at h ~ 0.2 W)
    t, h = t[far], h[far]
    flat_rms = float(np.sqrt(np.mean(((Fp - mu) @ n) ** 2)))

    def res(x):
        W, R, t0 = x
        return W - R + np.sqrt(np.maximum(R ** 2 - (t - t0) ** 2, 1e-9)) - h
    # init from a free circle in (t, h); centre lies behind the flat (h_c < 0): W = R + h_c
    M = np.c_[2 * t, 2 * h, np.ones_like(t)]; sol = np.linalg.lstsq(M, t ** 2 + h ** 2, rcond=None)[0]
    tc, hc = sol[0], sol[1]; Rc = np.sqrt(sol[2] + tc ** 2 + hc ** 2)
    x0 = [Rc + hc, Rc, tc]
    keep = np.ones(len(t), bool)
    for _ in range(3):  # trim outliers (> 3 px) and refit
        tt, hh = t[keep], h[keep]
        rr = lambda x: x[0] - x[1] + np.sqrt(np.maximum(x[1] ** 2 - (tt - x[2]) ** 2, 1e-9)) - hh
        r = least_squares(rr, x0, loss="soft_l1", f_scale=0.5); x0 = r.x
        keep = np.abs(res(r.x)) < 3.0
    t, h = t[keep], h[keep]
    J = r.jac; dof = max(len(h) - 3, 1); s2 = np.sum(r.fun ** 2) / dof
    try:
        cov = np.linalg.inv(J.T @ J) * s2; sd = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        sd = np.full(3, np.nan)
    W, R, t0 = r.x
    apex_in = bool(t.min() + 20 < t0 < t.max() - 20)
    sc = W_DRAW / W  # mm/px from the width only
    span = np.degrees(np.arcsin(np.clip((t.max() - t0) / R, -1, 1)) - np.arcsin(np.clip((t.min() - t0) / R, -1, 1)))
    R_mm = R * sc
    R_sd = R_mm * np.hypot(sd[1] / R, sd[0] / W)
    return dict(part=part, file=f.name, W_px=float(W), R_px=float(R), t0_px=float(t0), sd_px=[float(v) for v in sd],
                apex_in_view=apex_in, arc_span_deg=float(span), n_arc=int(len(h)), n_trimmed=int((~keep).sum()), fit_rms_px=float(np.sqrt(s2)),
                flat_rms_px=flat_rms, scale_width_um_px=float(1e3 * sc), R_mm=float(R_mm), R_sd_mm=float(R_sd),
                dR_um=float(1e3 * (R_mm - R_DRAW)), dR_pct=float(100 * (R_mm / R_DRAW - 1)), R_over_W=float(R / W))


def main():
    fd = json.loads((ROOT / "results/chamfer_profile/merge/placement_flatdatum.json").read_text(encoding="utf-8"))
    fds = {(p, e["file"]): e["scale_um_px"] for p in fd["parts"] for e in fd["parts"][p]}
    allmodes = {}
    for mode in ("raw", "dist", "dist_aniso"):
      print(f"--- mode {mode}")
      rows = []
      for part in ("Bush_suc", "Bush_dis"):
        for f in sorted((ROOT / "Component_profile" / part).glob("*.jpg")):
            r = one(part, f, mode); r["scale_flatdatum_um_px"] = fds.get((part, f.name)); rows.append(r)
            print(f"{part} {f.name[13:30]:17s} apex {'IN ' if r['apex_in_view'] else 'out'} span {r['arc_span_deg']:5.1f} deg "
                  f"W {r['W_px']:6.1f}±{r['sd_px'][0]:4.1f} px  R {r['R_px']:6.1f}±{r['sd_px'][1]:5.1f} px  "
                  f"scale(W) {r['scale_width_um_px']:6.3f} (flat-datum {r['scale_flatdatum_um_px']:6.3f})  "
                  f"R {r['R_mm']:6.3f}±{r['R_sd_mm']:.3f} mm  dR {r['dR_um']:+6.0f} um ({r['dR_pct']:+5.2f} %)  fit rms {r['fit_rms_px']:.2f} px")
      allmodes[mode] = rows
      dR = np.array([r["dR_um"] for r in rows])
      print(f"  ALL {len(rows)}: dR median {np.median(dR):+.0f} um, mean {np.mean(dR):+.0f}, sd {np.std(dR, ddof=1):.0f}, "
            f"MAD*1.48 {1.4826 * np.median(np.abs(dR - np.median(dR))):.0f} um")
      g = [r["dR_um"] for r in rows if r["apex_in_view"]]
      print(f"  apex in view {len(g)}: " + " ".join(f"{v:+.0f}" for v in g))
    rows = allmodes["raw"]
    good = [r for r in rows if r["apex_in_view"]]
    dR = np.array([r["dR_um"] for r in good]); w = 1 / np.array([r["R_sd_mm"] for r in good]) ** 2
    summ = dict(n_apex_in_view=len(good), dR_um_median=float(np.median(dR)) if len(dR) else None,
                dR_um_mean=float(np.mean(dR)) if len(dR) else None, dR_um_sd=float(np.std(dR, ddof=1)) if len(dR) > 1 else None,
                dR_um_weighted_mean=float(np.sum(w * dR) / np.sum(w)) if len(dR) else None,
                R_over_W_drawing=R_DRAW / W_DRAW, calib=dict(k1=calib()["k1"], k2=calib()["k2"], M=calib()["M"].tolist()),
                modes={m: dict(dR_um=[r["dR_um"] for r in rr], R_mm=[r["R_mm"] for r in rr], files=[r["file"] for r in rr],
                               apex=[r["apex_in_view"] for r in rr]) for m, rr in allmodes.items()}, rows=rows)
    print(json.dumps({k: v for k, v in summ.items() if k != "rows"}))
    (FD / "width_calib_radius_check.json").write_text(json.dumps(summ, indent=1), encoding="utf-8")
    with open(FD / "width_calib_radius_check.dat", "w", encoding="utf-8") as fh:
        fh.write('TITLE = "arc radius measured with width-only calibration"\nVARIABLES = "photo_idx" "apex_in_view" "arc_span_deg" "R_mm" "R_sd_mm" "dR_um"\n'
                 f'ZONE T="photos" I={len(rows)}\n')
        for k, r in enumerate(rows):
            fh.write(f"{k} {int(r['apex_in_view'])} {r['arc_span_deg']:.2f} {r['R_mm']:.5f} {r['R_sd_mm']:.5f} {r['dR_um']:.2f}\n")
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    for k, r in enumerate(rows):
        c = "k" if r["apex_in_view"] else "#aaaaaa"; mk = "o" if r["part"] == "Bush_suc" else "s"
        ax.errorbar(k, r["R_mm"], yerr=r["R_sd_mm"], fmt=mk, color=c, ms=4, capsize=2, lw=0.8)
    ax.axhline(R_DRAW, color="#d62728", lw=1.0, ls="--")
    ax.text(len(rows) - 0.5, R_DRAW, r" drawing $R$ = 7.972 mm", color="#d62728", va="bottom", ha="right", fontsize=8)
    ax.set_xticks(range(len(rows))); ax.set_xticklabels([("S " if r["part"] == "Bush_suc" else "D ") + r["file"][16:21] for r in rows], rotation=60, fontsize=7)
    ax.set_ylabel(r"arc radius $R$ (mm), scale from width 3.980 mm")
    ax.set_title("black: apex in view (real width), grey: apex extrapolated; circle = suction, square = discharge", fontsize=8)
    fig.tight_layout(); fig.savefig(FD / "width_calib_radius_check.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    main()
