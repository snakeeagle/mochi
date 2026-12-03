"""Rig camera tilt from the manually placed microscope photos (2026-11-16).

The microscope composite (tools/bush_align placements) is taken as the true end-face shape; the
rig's visible bush contour (field_kit/shapes/r22_image_mean.json - 0.1 mm, bush_contour_merge.model)
is assumed to be that shape seen through a tilted camera. In the rig's levelled frame (vane
vertical, x scale from the vane width) the distortion that keeps the vane vertical and the x scale
is L = [[1, 0], [c, a]]: a = vertical / horizontal scale ratio (camera tilt about a horizontal axis,
a = 1/cos(alpha)), c = shear (tilt axis not horizontal). Fit per bush:
    composite E_edge points  ~=  R(theta) k L_b V_rig + t,
k = overall size (free: the microscope scale is not independently calibrated), L_b = L for the
suction bush and M L M (M = diag(-1, 1), c -> -c) for the discharge bush, whose body frame the rig
code mirrors. Both bushes separately and jointly (shared a, c).

Inputs: results/chamfer_profile/merge/placement_manual.json (both bushes).
Output: results/chamfer_profile/tilt/tilt_fit.json, residual plots, printed summary.
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import chamfer_band as B  # noqa: E402
import chamfer_w_map as W  # noqa: E402
import bush_contour_merge as M  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "chamfer_profile" / "tilt"


def composite(part, ent_list):
    pts = []
    for e in ent_list:
        if not e.get("use", True):
            continue
        f = ROOT / "Component_profile" / part / e["file"]
        P = B.analyse(f)
        for c in B.chain(P):
            lab, _, _ = W.label_chain(c)
            for p, l in zip(c, lab):
                if l in ("arc_convex", "flat"):
                    fl = -1.0 if e.get("flip", 1) == -1 else 1.0
                    sc, th, t = e["scale_um_px"] / 1e3, e["theta_rad"], np.array(e["t"])
                    q = M.sim(np.array([[fl * p["ex"], -p["ey"]]]), sc, th, t)[0]
                    qw = M.sim(np.array([[fl * p["wx"], -p["wy"]]]), sc, th, t)[0]
                    pts.append([q[0], q[1], qw[0], qw[1], 0 if l == "flat" else 1, e["file"]])
    return pts


def dense(part, n=6000):
    m = M.model(part)
    s = np.linspace(0, m["L"], n)
    x = np.interp(s, m["s"], m["poly"][:, 0]); y = np.interp(s, m["s"], m["poly"][:, 1])
    return np.c_[x, y], s, m


def Lmat(a, c, mirror):
    return np.array([[1.0, 0.0], [(-c if mirror else c), a]])


def residual_fn(parts_data, shared):
    def res(x):
        out = []
        for j, (P, V, mirror) in enumerate(parts_data):
            th, tx, ty, k = x[4 * j: 4 * j + 4]
            a, c = (x[-2], x[-1]) if shared else (x[4 * len(parts_data) + 2 * j], x[4 * len(parts_data) + 2 * j + 1])
            A = k * np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]]) @ Lmat(a, c, mirror)
            Vt = V @ A.T + [tx, ty]
            tree = cKDTree(Vt)
            d, i = tree.query(P)
            # signed point-to-line distance using the local tangent
            i0 = np.clip(i, 1, len(Vt) - 2)
            tg = Vt[i0 + 1] - Vt[i0 - 1]; tg /= np.linalg.norm(tg, axis=1, keepdims=True)
            nrm = np.c_[-tg[:, 1], tg[:, 0]]
            out.append(np.sum((P - Vt[i]) * nrm, axis=1))
        return np.concatenate(out)
    return res


def fit(parts_data, shared, free_shape=True):
    n = len(parts_data)
    x0 = np.r_[np.tile([0.0, 0.0, 0.0, 1.0], n), ([1.0, 0.0] if shared else np.tile([1.0, 0.0], n))]
    lb = np.r_[np.tile([-0.2, -2, -2, 0.9], n), ([0.95, -0.05] if shared else np.tile([0.95, -0.05], n))]
    ub = np.r_[np.tile([0.2, 2, 2, 1.1], n), ([1.05, 0.05] if shared else np.tile([1.05, 0.05], n))]
    if not free_shape:
        lb[-2 * (1 if shared else n):] = [1.0 - 1e-9, -1e-9] * (1 if shared else n)
        ub[-2 * (1 if shared else n):] = [1.0 + 1e-9, 1e-9] * (1 if shared else n)
        x0 = np.clip(x0, lb, ub)
    f = residual_fn(parts_data, shared)
    for _ in range(3):  # robust: refit on inliers (|r| < 3 x MAD-sigma)
        r = least_squares(f, x0, bounds=(lb, ub), loss="soft_l1", f_scale=0.01)
        x0 = r.x
    return r.x, f(r.x)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    man = json.loads((ROOT / "results" / "chamfer_profile" / "merge" / "placement_manual.json").read_text(encoding="utf-8"))
    data, comp = {}, {}
    for part, mirror in (("Bush_suc", False), ("Bush_dis", True)):
        pts = composite(part, man["parts"][part])
        P = np.array([p[:2] for p in pts], float)
        V, s, m = dense(part)
        data[part] = (P, V, mirror); comp[part] = pts
        print(part, "composite points", len(P), "photos", sorted({p[5][13:21] for p in pts}))
    res = {}
    for name, parts, shared in (("suction", ["Bush_suc"], True), ("discharge", ["Bush_dis"], True), ("joint", ["Bush_suc", "Bush_dis"], True)):
        pdata = [data[p] for p in parts]
        x_r, r_r = fit(pdata, shared, free_shape=False)
        x_f, r_f = fit(pdata, shared, free_shape=True)
        a, c = x_f[-2], x_f[-1]
        k = [x_f[4 * j + 3] for j in range(len(parts))]
        rms = lambda r: float(1e3 * np.sqrt(np.mean(np.minimum(np.abs(r), 0.05) ** 2)))
        med = lambda r: float(1e3 * np.median(np.abs(r)))
        res[name] = dict(parts=parts, a=float(a), c=float(c), k=[float(v) for v in k],
                         tilt_deg=float(np.degrees(np.arccos(min(1.0, 1 / a))) if a >= 1 else -np.degrees(np.arccos(a))),
                         shear_deg=float(np.degrees(np.arctan(c))),
                         rms_rigid_um=rms(r_r), rms_tilt_um=rms(r_f), med_rigid_um=med(r_r), med_tilt_um=med(r_f))
        print(f"{name:9s} a = {a:.5f} (y/x scale), c = {c:+.5f} (shear {np.degrees(np.arctan(c)):+.3f} deg), size k = {np.round(k, 4)}"
              f" | |r| median rigid {med(r_r):.1f} -> tilt {med(r_f):.1f} um, RMS {rms(r_r):.1f} -> {rms(r_f):.1f} um")
    (OUT / "tilt_fit.json").write_text(json.dumps(res, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
