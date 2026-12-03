"""Chamfer band width re-measured from the part/background boundary only (2026-11-25).

chamfer_band.py starts from any dark line, so it can lock on machining marks inside the face. Here the smooth
out-of-focus background is segmented first (low local variation, largest regions); profiles are taken only along
the inward normal of that region's border, so face marks cannot be picked. Per profile:
  wall = steepest background -> dark band step, edge = steepest band -> face step,
  edge30 = first point where the brightness passes I_min + 0.3 (I_face - I_min) (the rig's q = 0.3 rule).
Output: results/chamfer_profile/recheck_boundary/{points.csv, points.dat, summary.json, overlay/}.  Widths in px;
um with the part scale below (um/px, +-4 %).  Run: python scripts/chamfer_boundary_recheck.py
"""
from __future__ import annotations
import csv, json
from pathlib import Path
import numpy as np, cv2
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates, uniform_filter

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/chamfer_profile/recheck_boundary"
SCALE = {"Roller": 11.19, "Vane": 11.19, "Bush_suc": 11.28, "Bush_dis": 11.10}
T = np.arange(-14, 45.01, 0.25)            # + into the part


def background(g):
    gs = gaussian_filter(g, 1.5)
    sd = np.sqrt(np.maximum(uniform_filter(gs**2, 9) - uniform_filter(gs, 9) ** 2, 0))
    m = ((sd < 4.0) & (gs > 45) & (gs < 185)).astype(np.uint8)
    m = cv2.morphologyEx(m, cv2.MORPH_OPEN, np.ones((7, 7), np.uint8))
    n, lab, st, _ = cv2.connectedComponentsWithStats(m)
    keep = np.zeros_like(m)
    for i in range(1, n):
        if st[i, cv2.CC_STAT_AREA] > 0.04 * g.size:
            keep[lab == i] = 1
    return cv2.morphologyEx(keep, cv2.MORPH_CLOSE, np.ones((9, 9), np.uint8))


def measure(f):
    g = cv2.imread(str(f), 0).astype(np.float32); h, w = g.shape
    gs = gaussian_filter(g, 0.8); m = background(g)
    out = []
    for c in cv2.findContours(m, cv2.RETR_LIST, cv2.CHAIN_APPROX_NONE)[0]:
        p = c[:, 0, :].astype(float)
        if len(p) < 120:
            continue
        q = np.c_[gaussian_filter1d(p[:, 0], 6, mode="wrap"), gaussian_filter1d(p[:, 1], 6, mode="wrap")]
        t = np.gradient(q, axis=0); t /= np.linalg.norm(t, axis=1, keepdims=True) + 1e-9
        nrm = np.c_[-t[:, 1], t[:, 0]]
        for i in range(0, len(q), 4):
            x, y = q[i]
            if not (25 < x < w - 25 and 25 < y < h - 25):
                continue
            n = nrm[i]; a = q[i] + 6 * n
            if m[int(a[1]), int(a[0])]:
                n = -n
            tt = np.array([-n[1], n[0]]); prof = []
            for o in np.linspace(-3, 3, 5):
                xy = q[i] + T[:, None] * n + o * tt
                prof.append(map_coordinates(gs, [xy[:, 1], xy[:, 0]], order=1, mode="constant", cval=np.nan))
            pr = np.median(prof, axis=0)
            if not np.isfinite(pr).all():
                continue
            bg = np.median(pr[T < -4]); d = np.gradient(gaussian_filter1d(pr, 2), 0.25)
            z = (T > -6) & (T < 20)                       # wall = first strong fall from the background
            jw0 = np.where(z & (pr < bg - 12))[0]
            if not len(jw0):
                continue
            s = np.where((T > T[jw0[0]] - 4) & (T < T[jw0[0]] + 4))[0]; jw = s[np.argmin(d[s])]
            s = np.where((T > T[jw]) & (T < T[jw] + 28))[0]
            rise = [k for k in s if pr[k] > bg + 25]      # first point clearly brighter than the background = face
            if not rise:
                continue
            s2 = np.where((T > T[jw]) & (T <= T[rise[0]] + 3))[0]; je = s2[np.argmax(d[s2])]
            jm = jw + np.argmin(pr[jw:je + 1]); Imin = pr[jm]
            fs = (T > T[je] + 2) & (T < T[je] + 10); face = np.percentile(pr[fs], 60) if fs.sum() > 8 else np.nan
            if not np.isfinite(face) or face - Imin < 60 or bg - Imin < 12:
                continue
            cr = np.where(pr[jm:] > Imin + 0.3 * (face - Imin))[0]; e30 = T[jm + cr[0]]
            out.append([x, y, n[0], n[1], T[jw], T[je], e30, T[je] - T[jw], e30 - T[jw], bg, Imin, face])
    return g, np.array(out) if out else np.empty((0, 12))


def main():
    rows, summ = [], {}
    for part, sc in SCALE.items():
        for f in sorted((ROOT / "Component_profile" / part).glob("*.jpg")):
            g, A = measure(f)
            im = cv2.cvtColor(g.astype(np.uint8), cv2.COLOR_GRAY2BGR); im = cv2.resize(im, None, fx=2, fy=2, interpolation=cv2.INTER_CUBIC)
            for r in A:
                for off, col in ((r[4], (0, 0, 255)), (r[5], (0, 255, 0))):
                    cv2.circle(im, tuple(int(round(2 * v)) for v in (r[0] + off * r[2], r[1] + off * r[3])), 2, col, -1)
                rows.append([part, f.name] + [float(v) for v in r])
            cv2.imencode(".png", im)[1].tofile(str(OUT / "overlay" / f"{part}_{f.stem.replace(' ', '_')}.png"))
            if len(A) >= 10:
                summ.setdefault(part, {})[f.stem[13:21] + ("b" if "(2)" in f.stem else "")] = dict(
                    n=len(A), w_px=round(float(np.median(A[:, 7])), 2), w_um=round(float(np.median(A[:, 7]) * sc), 1), w30_um=round(float(np.median(A[:, 8]) * sc), 1),
                    p10_um=round(float(np.percentile(A[:, 7], 10) * sc), 1), p90_um=round(float(np.percentile(A[:, 7], 90) * sc), 1),
                    side="face right" if np.median(A[:, 2]) > 0.3 else "face left" if np.median(A[:, 2]) < -0.3 else "mixed")
    cols = "part file x y nx ny wall edge edge30 w_px w30_px I_bg I_min I_face".split()
    with open(OUT / "points.csv", "w", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh); wr.writerow(cols); wr.writerows(rows)
    with open(OUT / "points.dat", "w", encoding="utf-8") as fh:
        fh.write('TITLE = "chamfer width from the background boundary"\nVARIABLES = ' + " ".join(f'"{c}"' for c in cols[2:]) + "\n")
        for part in SCALE:
            rr = [r for r in rows if r[0] == part]
            fh.write(f'ZONE T="{part}" I={len(rr)}\n'); fh.writelines(" ".join(f"{v:.5g}" for v in r[2:]) + "\n" for r in rr)
    (OUT / "summary.json").write_text(json.dumps(summ, indent=1), encoding="utf-8")
    for p in summ:
        print(p)
        for k, v in summ[p].items(): print("  ", k, v)


if __name__ == "__main__":
    main()
