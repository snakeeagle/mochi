"""Place each microscope photo on the bush by its own flat and arc (no rig model), 2026-11-16.

Datum (drawing, true side wall = outer edge of the dark chamfer band, E_wall):
  flat:  straight line x = d = R - 3.980 mm (piece thickness from the drawing)
  arc:   circle about the origin, R = 15.944 / 2 mm
  suction bush convex to +x; discharge bush mirrored (convex to -x), as the rig code.
Per photo: the flat = the straight E_wall line with the most inliers (RANSAC 1.5 px) among the
'flat' points, the arc = 'arc_convex' E_wall points (fillets excluded). Rotation and x follow the
flat (made vertical, put on x = d), y (position along the flat) and the scale follow the arc:
least squares of [x_flat - d, |p_arc| - R] over theta, scale, t (soft-L1). Shape check without
any scale: d/R from the photo's own line and free circle against the drawing's 0.5007.
Writes results/chamfer_profile/merge/placement_flatdatum.json (alignment-tool format) and a summary.
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import chamfer_band as B  # noqa: E402
import chamfer_w_map as W  # noqa: E402
import bush_contour_merge as M  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
R_DRAW = 0.5 * 15.944
D_DRAW = R_DRAW - 3.980


def ransac_line(P, tol=1.5, it=3000, rng=np.random.default_rng(0)):
    best = None
    for _ in range(it):
        i, j = rng.choice(len(P), 2, replace=False)
        t = P[j] - P[i]; L = np.linalg.norm(t)
        if L < 30:
            continue
        n = np.array([-t[1], t[0]]) / L
        inl = np.abs((P - P[i]) @ n) < tol
        if best is None or inl.sum() > best.sum():
            best = inl
    return best


R_FIL = 0.5  # corner fillet radius (drawing, field_kit SwingBush.fillet_radius_m)


def drawing_outline(sgn, n=4000):
    """True side-wall outline of the drawing (flat x = d, arc R about the origin, both corners rounded
    by R_FIL), dense polyline with outward... returned as points; sgn = -1 mirrors to -x."""
    yf = np.sqrt((R_DRAW - R_FIL) ** 2 - (D_DRAW + R_FIL) ** 2)      # fillet centre y
    a = np.arctan2(yf, D_DRAW + R_FIL)                               # arc tangency angle
    arc = R_DRAW * np.c_[np.cos(np.linspace(-a, a, 2000)), np.sin(np.linspace(-a, a, 2000))]
    fc = np.array([D_DRAW + R_FIL, yf])
    f_top = fc + R_FIL * np.c_[np.cos(np.linspace(a, np.pi, 300)), np.sin(np.linspace(a, np.pi, 300))]
    flat = np.c_[np.full(1200, D_DRAW), np.linspace(yf, -yf, 1200)]
    fb = fc * [1, -1]
    f_bot = fb + R_FIL * np.c_[np.cos(np.linspace(np.pi, 2 * np.pi - a, 300)), np.sin(np.linspace(np.pi, 2 * np.pi - a, 300))]
    P = np.vstack([arc, f_top, flat, f_bot])
    return P * [sgn, 1.0], dict(y_fillet=float(yf), arc_tangent_deg=float(np.degrees(a)))


def photo(part, f):
    from scipy.spatial import cKDTree
    pts = B.analyse(f); rows = []
    for c in B.chain(pts):
        lab, _, _ = W.label_chain(c)
        for p, l in zip(c, lab):
            rows.append((p["ex"], p["ey"], p["wx"], p["wy"], p["w_px"], l))
    lab = np.array([r[5] for r in rows]); A = np.array([r[:5] for r in rows], float)
    Pw = A[:, 2:4] * [1, -1]  # image (u, v) -> (u, -v): y up
    use = np.isin(lab, ["flat", "arc_convex", "fillet"])
    fl = np.where(lab == "flat")[0]
    inl = ransac_line(Pw[fl]); flat = Pw[fl][inl]
    P = Pw[use]; L = lab[use]
    sgn = 1.0 if part == "Bush_suc" else -1.0
    out_poly, geo = drawing_outline(sgn)
    tree = cKDTree(out_poly)
    nrm = np.gradient(out_poly, axis=0); nrm = np.c_[nrm[:, 1], -nrm[:, 0]]; nrm /= np.linalg.norm(nrm, axis=1, keepdims=True)
    mu = flat.mean(0); _, _, vt = np.linalg.svd(flat - mu); tdir = vt[0]
    c0, Rpx, _ = B.circfit(P[L == "arc_convex"])

    def tf(x, Q):
        c, s_ = np.cos(x[0]), np.sin(x[0])
        return x[1] * (Q @ np.array([[c, s_], [-s_, c]])) + x[2:4]

    def res(x):
        q = tf(x, P); d, i = tree.query(q)
        return np.sum((q - out_poly[i]) * nrm[i], axis=1)

    best = None
    # rotate so the flat is vertical; of the two choices keep the one that puts the arc on the piece side
    # (x > d for the suction bush, x < -d for the mirrored discharge bush)
    ths = []
    for th in (np.pi / 2 - np.arctan2(tdir[1], tdir[0]), -np.pi / 2 - np.arctan2(tdir[1], tdir[0])):
        qa = tf(np.r_[th, 1.0, 0, 0], P[L == "arc_convex"]); qf = tf(np.r_[th, 1.0, 0, 0], mu[None])[0]
        ths.append((np.median(sgn * (qa[:, 0] - qf[0])), th))
    for th in [max(ths)[1]]:
        for sc in np.arange(0.0102, 0.01245, 0.0004):   # fixed scale grid (free-circle scale unreliable on short arcs)
            # flat onto x = sgn d, then slide along the flat (y) on a grid
            q0 = tf(np.r_[th, sc, 0, 0], mu[None])[0]
            for y in np.arange(-7, 7.01, 0.5):
                x0 = np.r_[th, sc, sgn * D_DRAW - q0[0], y - q0[1]]
                r0 = np.median(np.abs(res(x0)))
                if best is None or r0 < best[0]:
                    best = (r0, x0)
    x0 = best[1]
    lb = [x0[0] - 0.2, 0.0100, -50, -50]; ub = [x0[0] + 0.2, 0.0126, 50, 50]   # scale bounded 10.0-12.6 um/px
    x0[1] = np.clip(x0[1], 0.01005, 0.01255)
    r = least_squares(res, x0, loss="soft_l1", f_scale=0.005, bounds=(lb, ub))
    for _ in range(2):
        r = least_squares(res, r.x, loss="soft_l1", f_scale=0.005, bounds=(lb, ub))
    x = r.x; e = res(x)
    seg = {k: float(1e3 * np.sqrt(np.mean(np.minimum(np.abs(e[L == k]), 0.05) ** 2))) if (L == k).sum() else None
           for k in ("flat", "arc_convex", "fillet")}
    q = tf(x, P)
    ang = np.degrees(np.arctan2(q[L == "arc_convex"][:, 1], sgn * q[L == "arc_convex"][:, 0]))
    np.savez(ROOT / "results/chamfer_profile/flat_datum" / f"pts_{part}_{f.stem}.npz", E=A[:, 0:2], Wl=A[:, 2:4], w_px=A[:, 4],
             lab=lab, x=x)
    return dict(file=f.name, theta_rad=float(x[0]), scale_um_px=float(1e3 * x[1]), t=[float(x[2]), float(x[3])],
                rms_um=seg, flat_y_mm=[float(q[L == "flat"][:, 1].min()), float(q[L == "flat"][:, 1].max())],
                arc_deg=[float(ang.min()), float(ang.max())], n=dict(flat=int((L == "flat").sum()), arc=int((L == "arc_convex").sum()),
                fillet=int((L == "fillet").sum())), flat_len_mm=float(np.ptp(q[L == "flat"][:, 1])),
                flat_inlier_px=int(len(flat)), flat_line_len_px=float(np.ptp((flat - mu) @ tdir)),
                arc_span_deg=float(ang.max() - ang.min()), scale_at_bound=bool(min(abs(x[1] - 0.0100), abs(x[1] - 0.0126)) < 2e-5),
                scale_free_circle_um_px=float(1e3 * R_DRAW / Rpx), geo=geo)


def main():
    out = {"tool": "tools/bush_align", "saved": "flat_datum_place.py", "flip_note": "photos as shot (flip 1)",
           "convention": "[x, y]_mm = (scale_um_px/1000) * Rot(theta_rad) [flip*u, -v] + t;  u, v = image column, row (px)",
           "datum": {"R_mm": R_DRAW, "d_mm": D_DRAW, "d_over_R": D_DRAW / R_DRAW}, "parts": {}}
    for part in ("Bush_suc", "Bush_dis"):
        out["parts"][part] = []
        for f in sorted((ROOT / "Component_profile" / part).glob("*.jpg")):
            p = photo(part, f)
            good = (p["flat_line_len_px"] > 150 and p["arc_span_deg"] > 10 and not p["scale_at_bound"]
                    and p["rms_um"]["flat"] < 5 and p["rms_um"]["arc_convex"] < 10)
            p["datum_ok"] = bool(good)
            out["parts"][part].append(dict(file=p["file"], use=bool(good), flip=1, scale_um_px=p["scale_um_px"],
                                           theta_rad=p["theta_rad"], t=p["t"], fit=p))
            print(f"{part:8s} {f.name[13:30]:17s} rot {np.degrees(p['theta_rad']):7.2f} deg  scale {p['scale_um_px']:6.3f} um/px "
                  f"rms flat/arc/fillet {p['rms_um']['flat']:4.1f}/{p['rms_um']['arc_convex']:4.1f}/{(p['rms_um']['fillet'] or 0):4.1f} um  "
                  f"L_flat {p['flat_line_len_px']:5.0f}px ok {int(good)}  flat y {p['flat_y_mm'][0]:6.2f}..{p['flat_y_mm'][1]:6.2f}  arc {p['arc_deg'][0]:6.1f}..{p['arc_deg'][1]:6.1f} deg", flush=True)
    (ROOT / "results/chamfer_profile/merge/placement_flatdatum.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
