"""Evaluate photo placements of the bush microscope photos: auto (merge/placement.json), manual
(merge/placement_manual.json) and flat-datum (merge/placement_flatdatum.json).

Metrics (none of them is the quantity the flat-datum fit minimises, except M1 which is shown for reference):
 M1 contour agreement between overlapping photos: normal distance of photo i's E_wall to photo j's E_wall (um)
 M2 chamfer width agreement between overlapping photos: |w_i - w_j| at the same place (um) -> tests relative scale
 M3 scale ratio implied by M2: median(w_i / w_j) - 1 (%) per pair
 M4 sensitivity of the flat-datum fit: refit without fillet points / without flat points / half of the arc
Writes results/chamfer_profile/flat_datum/eval.json
"""
from __future__ import annotations
import json, sys, itertools
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import least_squares
sys.path.insert(0, str(Path(__file__).resolve().parent))
import flat_datum_place as F  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OD = ROOT / "results/chamfer_profile/flat_datum"
MG = ROOT / "results/chamfer_profile/merge"


def sim(p, sc, th, t):
    c, s = np.cos(th), np.sin(th)
    return sc * (p @ np.array([[c, s], [-s, c]])) + t


def load(part):
    pts = {}
    for f in sorted((ROOT / "Component_profile" / part).glob("*.jpg")):
        z = np.load(OD / f"pts_{part}_{f.stem}.npz")
        pts[f.name] = dict(E=z["E"], Wl=z["Wl"], w_px=z["w_px"], lab=z["lab"])
    return pts


def placements(part):
    auto = {e["file"]: e for e in json.loads((MG / "placement.json").read_text(encoding="utf-8"))[part] if e.get("placed")}
    man = {e["file"]: e for e in json.loads((MG / "placement_manual.json").read_text(encoding="utf-8"))["parts"][part] if e.get("use", True)}
    fd = {e["file"]: e for e in json.loads((MG / "placement_flatdatum.json").read_text(encoding="utf-8"))["parts"][part] if e.get("use", True)}
    return dict(auto=auto, manual=man, flat_datum=fd)


def mapped(pts, e):
    f = -1.0 if e.get("flip", 1) == -1 else 1.0
    sc = e["scale_um_px"] / 1e3
    keep = np.isin(pts["lab"], ["flat", "arc_convex"])
    Q = sim(pts["Wl"][keep] * [f, -1], sc, e["theta_rad"], np.array(e["t"]))
    return Q, 1e3 * pts["w_px"][keep] * sc


def pair_metrics(A, B):
    """A, B: (Q, w). For points of A inside B's coverage: normal distance to B's curve, w difference, w ratio."""
    (Qa, wa), (Qb, wb) = A, B
    tr = cKDTree(Qb)
    d, i = tr.query(Qa, k=2)
    ok = d[:, 0] < 0.08  # within 80 um of B's points (B spacing ~35 um)
    if ok.sum() < 30:
        return None
    p0, p1 = Qb[i[ok, 0]], Qb[i[ok, 1]]
    tvec = p1 - p0; tvec /= np.maximum(np.linalg.norm(tvec, axis=1, keepdims=True), 1e-9)
    r = Qa[ok] - p0
    dn = np.abs(r[:, 0] * tvec[:, 1] - r[:, 1] * tvec[:, 0])
    dw = wa[ok] - wb[i[ok, 0]]
    rat = wa[ok] / wb[i[ok, 0]]
    return dict(n=int(ok.sum()), dn_med=float(1e3 * np.median(dn)), dw_med_abs=float(np.median(np.abs(dw))),
                ratio_pct=float(100 * (np.median(rat) - 1)))


def refit(pts, part, x0, mask):
    sgn = 1.0 if part == "Bush_suc" else -1.0
    out, _ = F.drawing_outline(sgn); tree = cKDTree(out)
    nrm = np.gradient(out, axis=0); nrm = np.c_[nrm[:, 1], -nrm[:, 0]]; nrm /= np.linalg.norm(nrm, axis=1, keepdims=True)
    P = pts["Wl"][mask] * [1, -1]

    def res(x):
        c, s_ = np.cos(x[0]), np.sin(x[0])
        q = x[1] * (P @ np.array([[c, s_], [-s_, c]])) + x[2:4]
        _, i = tree.query(q)
        return np.sum((q - out[i]) * nrm[i], axis=1)
    lb = [x0[0] - 0.2, 0.0100, -50, -50]; ub = [x0[0] + 0.2, 0.0126, 50, 50]
    r = least_squares(res, x0, loss="soft_l1", f_scale=0.005, bounds=(lb, ub))
    return r.x


def main():
    rep = {}
    for part in ("Bush_suc", "Bush_dis"):
        pts = load(part); PL = placements(part); rep[part] = {}
        print(f"=== {part}")
        for meth, pl in PL.items():
            M = {f: mapped(pts[f], e) for f, e in pl.items() if f in pts}
            rows = []
            for a, b in itertools.permutations(sorted(M), 2):
                m = pair_metrics(M[a], M[b])
                if m and a < b:
                    rows.append(dict(a=a[13:24], b=b[13:24], **m))
            if not rows:
                continue
            dn = np.array([r["dn_med"] for r in rows]); dw = np.array([r["dw_med_abs"] for r in rows]); rt = np.abs([r["ratio_pct"] for r in rows])
            rep[part][meth] = dict(photos=len(M), pairs=len(rows), contour_dn_um_median=float(np.median(dn)), contour_dn_um_max=float(dn.max()),
                                   w_diff_um_median=float(np.median(dw)), w_diff_um_max=float(dw.max()),
                                   scale_ratio_pct_median=float(np.median(rt)), scale_ratio_pct_max=float(rt.max()), pair_rows=rows)
            print(f"  {meth:10s} photos {len(M):2d} pairs {len(rows):2d} | M1 contour dn med {np.median(dn):5.1f} max {dn.max():5.1f} um"
                  f" | M2 |dw| med {np.median(dw):5.1f} max {dw.max():5.1f} um | M3 |w ratio-1| med {np.median(rt):4.1f} max {rt.max():4.1f} %")
        # common photo set: photos placed by all three methods
        common = sorted(set.intersection(*[set(pl) for pl in PL.values()]) & set(pts))
        rep[part]["common_photos"] = common
        for meth, pl in PL.items():
            M = {f: mapped(pts[f], pl[f]) for f in common}
            rows = [pair_metrics(M[a], M[b]) for a, b in itertools.combinations(common, 2)]
            rows = [r for r in rows if r]
            if rows:
                dn = np.median([r["dn_med"] for r in rows]); dw = np.median([r["dw_med_abs"] for r in rows]); rt = np.median(np.abs([r["ratio_pct"] for r in rows]))
                rep[part][meth + "_common"] = dict(photos=len(common), pairs=len(rows), contour_dn_um_median=float(dn), w_diff_um_median=float(dw), scale_ratio_pct_median=float(rt))
                print(f"  common({len(common)}) {meth:10s} pairs {len(rows):2d} | M1 {dn:5.1f} um | M2 {dw:5.1f} um | M3 {rt:4.1f} %")
        # M4 sensitivity of the flat-datum fit
        sens = []
        for f, e in PL["flat_datum"].items():
            p = pts[f]; lab = p["lab"]; x0 = np.r_[e["theta_rad"], e["scale_um_px"] / 1e3, e["t"]]
            base = np.isin(lab, ["flat", "arc_convex", "fillet"])
            arc = np.where(lab == "arc_convex")[0]
            half1 = base.copy(); half1[arc[len(arc) // 2:]] = False
            half2 = base.copy(); half2[arc[:len(arc) // 2]] = False
            var = dict(no_fillet=base & (lab != "fillet"), no_flat=base & (lab != "flat"), arc_half1=half1, arc_half2=half2)
            d = {}
            for k, m in var.items():
                x = refit(p, part, x0.copy(), m)
                d[k] = dict(dscale_pct=float(100 * (x[1] / x0[1] - 1)), dtheta_deg=float(np.degrees(x[0] - x0[0])),
                            dy_um=float(1e3 * (x[3] - x0[3])), dx_um=float(1e3 * (x[2] - x0[2])))
            mx = {q: float(max(abs(v[q]) for k, v in d.items() if not (k == "no_fillet" and (lab == "fillet").sum() == 0)))
                  for q in ("dscale_pct", "dtheta_deg", "dy_um", "dx_um")}
            sens.append(dict(file=f, fillet_pts=int((lab == "fillet").sum()), variants=d, max=mx))
            print(f"  M4 {f[13:30]:17s} fillet {int((lab == 'fillet').sum()):3d}  max |dscale| {mx['dscale_pct']:4.1f} %  |dtheta| {mx['dtheta_deg']:4.2f} deg"
                  f"  |dy| {mx['dy_um']:5.0f} um  |dx| {mx['dx_um']:4.0f} um")
        rep[part]["sensitivity_flat_datum"] = sens
    (OD / "eval.json").write_text(json.dumps(rep, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
