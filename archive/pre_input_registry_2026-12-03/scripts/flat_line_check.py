"""Is the bush flat usable as a datum? Per microscope photo (2026-11-16): fit straight lines to the
flat segment's E_wall (outer edge of the dark band = side wall) and E_edge (inner edge = end face
boundary); report length, angle, RMS about the line and the bow (quadratic sagitta over the length),
and whether the photo also shows the arc and the corners."""
import sys, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import chamfer_band as B  # noqa: E402
import chamfer_w_map as W  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


def line_fit(P):
    c = P.mean(0); U, S, Vt = np.linalg.svd(P - c)
    t = Vt[0]; n = np.array([-t[1], t[0]])
    u = (P - c) @ t; d = (P - c) @ n
    q = np.polyfit(u, d, 2)
    L = u.max() - u.min()
    sag = abs(q[0]) * (L / 2) ** 2
    return dict(c=c, t=t, n=n, L=L, rms=float(np.sqrt(np.mean((d - np.polyval(np.polyfit(u, d, 1), u)) ** 2))), sag=float(np.sign(q[0]) * sag),
                ang=float(np.degrees(np.arctan2(t[1], t[0])) % 180), u=u, d=d)


out = {}
for part in ("Bush_suc", "Bush_dis"):
    for f in sorted((ROOT / "Component_profile" / part).glob("*.jpg")):
        pts = B.analyse(f); rows = []
        for c in B.chain(pts):
            lab, _, _ = W.label_chain(c)
            for p, l in zip(c, lab):
                rows.append((p["ex"], p["ey"], p["wx"], p["wy"], p["w_px"], l))
        lab = np.array([r[5] for r in rows]); A = np.array([r[:5] for r in rows], float)
        fl = lab == "flat"
        info = dict(n_flat=int(fl.sum()), n_arc=int((lab == "arc_convex").sum()), n_fillet=int((lab == "fillet").sum()))
        if fl.sum() >= 30:
            # the flat side = the straight line with the most E_wall inliers (RANSAC, 1.5 px), longest run
            Pw_all = A[fl, 2:4]; rng = np.random.default_rng(0); best = None
            for _ in range(2000):
                i, j = rng.choice(len(Pw_all), 2, replace=False)
                t = Pw_all[j] - Pw_all[i]; L = np.linalg.norm(t)
                if L < 30: continue
                t /= L; n = np.array([-t[1], t[0]])
                inl = np.abs((Pw_all - Pw_all[i]) @ n) < 1.5
                if best is None or inl.sum() > best.sum(): best = inl
            Pw = Pw_all[best]; Pe = A[fl, 0:2][best]; wpx = A[fl, 4][best]
            lw = line_fit(Pw); le = line_fit(Pe); u = lw["u"]
            q = np.percentile(u, [15, 85]); mid = np.abs(u - np.median(u)) < 0.15 * np.ptp(u)
            ends = (wpx[u < q[0]].mean(), wpx[mid].mean(), wpx[u > q[1]].mean())
            info.update(n_line=int(best.sum()), len_px=round(lw["L"], 1), ang_deg=round(lw["ang"], 2), wall_rms_px=round(lw["rms"], 2), wall_bow_px=round(lw["sag"], 2),
                        edge_rms_px=round(le["rms"], 2), edge_bow_px=round(le["sag"], 2), angle_wall_vs_edge_deg=round(((lw["ang"] - le["ang"] + 90) % 180) - 90, 3),
                        w_px_end_mid_end=[round(v, 1) for v in ends])
        out[f"{part}/{f.name}"] = info
        print(f"{part:8s} {f.name[13:24]:11s}", {k: (float(v) if isinstance(v, np.floating) else v) for k, v in info.items()})
Path(ROOT / "results/chamfer_profile/flat_line_check.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
