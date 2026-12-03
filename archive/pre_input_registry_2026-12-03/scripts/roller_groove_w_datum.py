"""Roller groove chamfer width with the measured groove diameter as the datum (2026-11-17).

Photos: Component_profile/Roller (2026-11-13, USB microscope, no reticle). Per photo:
 1. the dark chamfer line (black top-hat 25 px) -> largest component -> robust circle (centre c, radius of the line);
 2. along the visible arc every 0.5 deg, the radial brightness profile (+-30 px, 0.25 px steps, averaged over 5 px of arc):
    E_edge = steepest bright face -> dark band step (outer side: the rotor face is outside the hole),
    E_wall = steepest dark band -> grey hole interior step (inner side);
 3. circle through E_wall -> R_wall (px); scale = 8.0005 mm / R_wall (measured diameter 16.001 mm);
 4. w = (r_edge - r_wall) * scale along the arc.
Photos whose line is not the groove arc (S-curves, corners) are dropped (radius outside 600-800 px or RMS > 2 px).
Output: results/chamfer_profile/roller_groove_w/roller_groove_w.json
"""
from __future__ import annotations
import json, glob
from pathlib import Path
import numpy as np, cv2
from scipy.ndimage import map_coordinates, gaussian_filter1d

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/chamfer_profile/roller_groove_w"; OUT.mkdir(parents=True, exist_ok=True)
R_TRUE = 16.001 / 2


def circ(p):
    A = np.c_[2 * p, np.ones(len(p))]; s = np.linalg.lstsq(A, (p ** 2).sum(1), rcond=None)[0]; c = s[:2]
    return c, float(np.sqrt(s[2] + c @ c))


def robust(p, tol=2.0):
    keep = np.ones(len(p), bool)
    for _ in range(5):
        c, R = circ(p[keep]); r = np.linalg.norm(p - c, axis=1) - R
        sd = 1.4826 * np.median(np.abs(r[keep])) + 1e-6; keep = np.abs(r) < max(3 * sd, tol)
    c, R = circ(p[keep]); r = np.linalg.norm(p[keep] - c, axis=1) - R
    return c, R, float(np.sqrt(np.mean(r ** 2))), keep


def main():
    res = []
    for f in sorted(glob.glob(str(ROOT / "Component_profile/Roller/*.jpg"))):
        g = cv2.imread(f, 0).astype(np.float32)
        bh = cv2.morphologyEx(g, cv2.MORPH_BLACKHAT, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (25, 25)))
        m = (bh > max(25, np.percentile(bh, 97))).astype(np.uint8)
        m = cv2.morphologyEx(m, cv2.MORPH_OPEN, np.ones((2, 2), np.uint8))
        n, lab, st, _ = cv2.connectedComponentsWithStats(m)
        if n < 2:
            continue
        i = 1 + np.argmax(st[1:, cv2.CC_STAT_AREA]); y, x = np.nonzero(lab == i)
        c, R, rms, keep = robust(np.c_[x, y].astype(float))
        if not (600 < R < 800 and rms < 2.0):
            res.append(dict(file=Path(f).name, used=False, R_line_px=R, rms=rms)); continue
        a = np.arctan2(y[keep] - c[1], x[keep] - c[0]); a0 = np.angle(np.mean(np.exp(1j * a)))
        da = np.angle(np.exp(1j * (a - a0))); lo, hi = np.percentile(da, [1, 99])
        t = np.arange(-30, 30.01, 0.25); rows = []
        gs = cv2.GaussianBlur(g, (0, 0), 0.8)
        for ang in a0 + np.arange(lo + 0.01, hi - 0.01, np.radians(0.5)):
            u = np.array([np.cos(ang), np.sin(ang)]); v = np.array([-u[1], u[0]])
            prof = []
            for o in np.linspace(-2.5, 2.5, 6):
                pts = c + (R + t)[:, None] * u + o * v
                if pts.min() < 2 or pts[:, 0].max() > g.shape[1] - 3 or pts[:, 1].max() > g.shape[0] - 3:
                    prof = []; break
                prof.append(map_coordinates(gs, [pts[:, 1], pts[:, 0]], order=1))
            if not prof:
                continue
            p = np.median(prof, axis=0); d = np.gradient(gaussian_filter1d(p, 3), 0.25)
            jm = np.argmin(p[np.abs(t) < 12]) + np.where(np.abs(t) < 12)[0][0]
            # outer side (r > band): bright face -> going inward the brightness DROPS into the band: d > 0 outward
            so = np.where(t >= t[jm])[0]; ji = np.where(t <= t[jm])[0]
            je = so[np.argmax(d[so])]; jw = ji[np.argmin(d[ji])]
            face = np.percentile(p[(t > t[je] + 2) & (t < t[je] + 10)], 70) if (t > t[je] + 10).any() else np.nan
            hole = np.median(p[(t < t[jw] - 2) & (t > t[jw] - 10)]) if (t < t[jw] - 10).any() else np.nan
            if not (np.isfinite(face) and np.isfinite(hole)) or face - p[jm] < 40 or hole - p[jm] < 10:
                continue
            def pk(j):
                if 0 < j < len(d) - 1:
                    a_, b_, c_ = d[j - 1], d[j], d[j + 1]; den = a_ - 2 * b_ + c_
                    return t[j] + 0.25 * (0.5 * (a_ - c_) / den if den != 0 else 0)
                return t[j]
            re, rw = R + pk(je), R + pk(jw)
            rows.append([ang, re, rw, c[0] + rw * u[0], c[1] + rw * u[1]])
        if len(rows) < 15:
            res.append(dict(file=Path(f).name, used=False, R_line_px=R, n=len(rows))); continue
        A = np.array(rows)
        cw, Rw, rmsw, kw = robust(A[:, 3:5], tol=1.0)
        # w measured from the circle centre (radial), scale from R_wall
        sc = R_TRUE / Rw   # mm/px
        w = (A[:, 1] - A[:, 2]) * sc * 1e3
        span = np.degrees(np.ptp(A[:, 0]))
        res.append(dict(file=Path(f).name, used=True, R_wall_px=Rw, rms_wall_px=rmsw, scale_um_px=1e3 * sc, arc_span_deg=span,
                        n=len(rows), w_med_um=float(np.median(w)), w_p10_um=float(np.percentile(w, 10)), w_p90_um=float(np.percentile(w, 90)),
                        w_along=[[float(np.degrees(x)), float(y)] for x, y in zip(A[:, 0] - a0, w)]))
        print(f"{Path(f).name[13:30]:17s} R_wall {Rw:6.1f} px (rms {rmsw:.2f}) span {span:4.1f} deg -> {1e3 * sc:6.3f} um/px | "
              f"w med {np.median(w):5.1f} um [p10 {np.percentile(w, 10):5.1f}, p90 {np.percentile(w, 90):5.1f}] n {len(rows)}")
    used = [r for r in res if r.get("used")]
    allw = np.concatenate([[q[1] for q in r["w_along"]] for r in used]) if used else np.array([])
    meds = np.array([r["w_med_um"] for r in used])
    summ = dict(R_true_mm=R_TRUE, photos_used=len(used), w_all_median_um=float(np.median(allw)) if len(allw) else None,
                w_all_p10_p90_um=[float(np.percentile(allw, 10)), float(np.percentile(allw, 90))] if len(allw) else None,
                photo_median_spread_um=[float(meds.min()), float(meds.max())] if len(meds) else None,
                scale_range_um_px=[float(min(r["scale_um_px"] for r in used)), float(max(r["scale_um_px"] for r in used))] if used else None)
    print(json.dumps(summ))
    (OUT / "roller_groove_w.json").write_text(json.dumps(dict(summary=summ, photos=res), indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
