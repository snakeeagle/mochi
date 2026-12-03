"""Rig groove edge vs microscope (PC2 60 Hz stable, 331 frames, wmap run poses and cameras).

Per frame: around the tracked groove centre, along the +radial normal of the template side arcs
(r22_image_mean groove, visible = R + 0.1 mm, side-arc centres dx, dy), the image edge (dark band ->
bright rotor face) is searched with field_kit edges.boundary (+-6 px, >= 2 grey/px); points behind the
vane (|x| < vane/2 + 0.15 mm) are dropped. Fits per frame: one circle through both sides (physically the
groove is one hole, R 8.0005 mm), and one circle per side (as the kit's shape file does).
Microscope groove edge: R_edge = 8.0005 + w_groove (0.066 mm, roller photos) = 8.0665 mm.
Writes results/chamfer_profile/rig_edge_bias/groove.json and offsets npz.
"""
from __future__ import annotations
import json, pickle, sys, time
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "field_kit" / "lib")); sys.path.insert(0, str(ROOT))
from bench.pipeline import edges as E  # noqa: E402
from bench.truth import groove_centre_mm, GEOMETRY, MM  # noqa: E402

OUT = ROOT / "results/chamfer_profile/rig_edge_bias"; OUT.mkdir(parents=True, exist_ok=True)
SRC = json.loads((ROOT / "field_kit/shapes/r22_image_mean.json").read_text(encoding="utf-8"))
ER = pickle.load(open(Path.home() / "ws_tmp" / "er_wmap.pkl", "rb"))
LEV = Path.home() / "ck_wmap"
R_G = GEOMETRY.cutout_radius_m * MM; W_G = 0.066; VANE = GEOMETRY.vane_width_m * MM


def template(step=0.03):
    P, N, side = [], [], []
    for k, (key, (lo, hi)) in enumerate((("BS", (-0.5 * np.pi, 0.5 * np.pi)), ("BD", (0.5 * np.pi, 1.5 * np.pi)))):
        g = SRC["groove"][key]; r = g["R"] + 0.1
        a = np.arange(lo, hi, step / r); u = np.c_[np.cos(a), np.sin(a)]
        P.append(np.array([g["dx"], g["dy"]]) + r * u); N.append(u); side.append(np.full(len(a), k))
    return np.vstack(P), np.vstack(N), np.concatenate(side)


def circ(p):
    A = np.c_[2 * p, np.ones(len(p))]; s = np.linalg.lstsq(A, (p ** 2).sum(1), rcond=None)[0]
    c = s[:2]; return c, float(np.sqrt(s[2] + c @ c))


def robust_circ(p, n_it=3, tol=0.02):
    keep = np.ones(len(p), bool)
    for _ in range(n_it):
        c, R = circ(p[keep]); r = np.linalg.norm(p - c, axis=1) - R
        sd = 1.4826 * np.median(np.abs(r[keep])); keep = np.abs(r) < max(3 * sd, tol / 4)
    c, R = circ(p[keep]); r = np.linalg.norm(p[keep] - c, axis=1) - R
    return c, R, float(np.sqrt(np.mean(r ** 2))), int(keep.sum())


def main():
    P, N, side = template()
    raw = OUT / "groove_offsets.npz"
    nF = len(ER["dof"])
    if raw.exists():
        z = np.load(raw); off = z["off"]; og_all = z["og"]
    else:
        off = np.full((nF, len(P)), np.nan); og_all = np.zeros((nF, 2)); t0 = time.time()
        for f in range(nF):
            og = groove_centre_mm(float(ER["theta"][f]), ER["dof"][f]); og_all[f] = og
            e = E.EdgeImage(np.load(LEV / f"lev_{f:04d}.npy"), ER["cams"][f])
            pw = P + og
            o = E.boundary(e, pw, N, half_px=6.0, min_resp=2.0)
            o[np.abs(pw[:, 0]) < VANE / 2 + 0.15] = np.nan
            off[f] = o
        np.savez(raw, off=off, og=og_all); print("edge search", round(time.time() - t0), "s")
    rows = []
    for f in range(nF):
        m = np.isfinite(off[f])
        if m.sum() < 60:
            continue
        Q = P[m] + off[f][m, None] * N[m]   # detected edge, groove-centre frame (mm)
        sd = side[m]
        c1, R1, rms1, n1 = robust_circ(Q)
        row = dict(frame=f, theta=float(np.degrees(ER["theta"][f]) % 360), R_one=R1, c_one=c1.tolist(), rms_one=rms1, n=int(m.sum()))
        for k, key in enumerate(("BS", "BD")):
            q = Q[sd == k]
            if len(q) >= 40:
                c, R, rms, nn = robust_circ(q)
                # apex position along x (centre of that side's arc range) measured from the one-circle centre
                row[f"R_{key}"] = R; row[f"c_{key}"] = c.tolist(); row[f"rms_{key}"] = rms; row[f"n_{key}"] = nn
                row[f"xext_{key}"] = float(np.median(np.abs(q[np.abs(q[:, 1] - c1[1]) < 1.0][:, 0] - c1[0]))) if (np.abs(q[:, 1] - c1[1]) < 1.0).sum() > 5 else float("nan")
        rows.append(row)
    med = lambda k: float(np.nanmedian([r.get(k, np.nan) for r in rows]))
    sdv = lambda k: float(1.4826 * np.nanmedian(np.abs(np.array([r.get(k, np.nan) for r in rows]) - med(k))))
    R_edge = R_G + W_G
    res = dict(frames=len(rows), scale_um_px=float(ER["cams"][0].scale_mm * 1e3), R_edge_microscope=R_edge, R_true_drawing=R_G,
               R_one=med("R_one"), R_one_sd=sdv("R_one"), rms_one=med("rms_one"),
               R_BS=med("R_BS"), R_BS_sd=sdv("R_BS"), R_BD=med("R_BD"), R_BD_sd=sdv("R_BD"),
               c_BS_x=float(np.nanmedian([r["c_BS"][0] - r["c_one"][0] for r in rows if "c_BS" in r])),
               c_BD_x=float(np.nanmedian([r["c_BD"][0] - r["c_one"][0] for r in rows if "c_BD" in r])),
               xext_BS=med("xext_BS"), xext_BD=med("xext_BD"),
               template_visible=dict(R_BS=SRC["groove"]["BS"]["R"] + 0.1, R_BD=SRC["groove"]["BD"]["R"] + 0.1,
                                     dx_BS=SRC["groove"]["BS"]["dx"], dx_BD=SRC["groove"]["BD"]["dx"]))
    res["bias_one_um"] = 1e3 * (res["R_edge_microscope"] - res["R_one"])          # + = rig edge closer to the true wall
    res["bias_xext_BS_um"] = 1e3 * (R_edge - res["xext_BS"]); res["bias_xext_BD_um"] = 1e3 * (R_edge - res["xext_BD"])
    (OUT / "groove.json").write_text(json.dumps(dict(summary=res, frames=rows), indent=1), encoding="utf-8")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
