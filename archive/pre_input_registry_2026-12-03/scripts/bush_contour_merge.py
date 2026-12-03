"""Merge the bush photos onto one contour by shape, not by image overlap (2026-11-13).

The photos barely overlap (SIFT finds only re-shots of the same spot) and each has its own
magnification (USB microscope: focus changes it, 1-2.5 % between shots), so each photo is placed
on the bush's visible contour model by a similarity transform (scale, rotation, translation):
1. from the photo's own chamfer-edge points (scripts/chamfer_band.py): arc circle (centre, R_px)
   and flat line; scale = R_visible / R_px, rotation = centre->flat normal onto the model's +x,
   translation = arc centre onto the model origin;
2. ICP refinement of all E_edge points (arc + flat, corners excluded) to the model polyline,
   scale free;
3. every point gets the contour coordinate s (mm): 0 at the arc's lower corner, along the arc,
   then back down the flat; w = w_px x the photo's own scale.
Model (body frame of field_kit/shapes, origin = arc centre, flat vertical; suction bush convex
to +x, discharge bush mirrored to -x as the rig code does (2026-11-16)): visible arc
R_vis = R_true - 0.1 and visible flat x = flat_x + 0.1 of r22_image_mean.json (the rig footage's
visible contour). Photos without an arc of >= 150 px chord cannot be placed and are skipped.

Writes results/chamfer_profile/merge/: <part>_mosaic.png (photos warped into one image),
<part>_contour_w.png, <part>_w_of_s.png, <part>_w_of_s.csv/.dat, placement.json.
"""
from __future__ import annotations
import csv, json, sys
from pathlib import Path
import numpy as np, cv2
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import chamfer_band as B  # noqa: E402
import chamfer_w_map as W  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "chamfer_profile" / "merge"
SHAPE = json.loads((ROOT / "field_kit" / "shapes" / "r22_image_mean.json").read_text(encoding="utf-8"))
KEY = {"Bush_suc": "BS", "Bush_dis": "BD"}


def model(part):
    b = SHAPE[KEY[part]]; ins = SHAPE.get("visible_to_true_mm", 0.1)
    R = b["R"] - ins
    fy = np.array(b["flat_y"]); fx = np.array(b["flat_x"]) + ins
    o = np.argsort(fy); fy, fx = fy[o], fx[o]
    # arc between the two flat ends (visible), lower corner first
    lo = np.arctan2(fy[0], np.sqrt(max(R * R - fy[0] ** 2, 0))) if False else None
    p_lo = np.arctan2(fy[0], fx[0]); p_hi = np.arctan2(fy[-1], fx[-1])
    # arc endpoints where the arc meets the flat's extension: x = sqrt(R^2 - y^2) at the flat ends
    a_lo = np.arcsin(fy[0] / R); a_hi = np.arcsin(fy[-1] / R)
    ph = np.linspace(a_lo, a_hi, 900)
    arc = np.c_[R * np.cos(ph), R * np.sin(ph)]
    yy = np.linspace(fy[-1], fy[0], 600)
    flat = np.c_[np.interp(yy, fy, fx), yy]
    poly = np.vstack([arc, flat])
    seg = np.r_[np.zeros(len(arc)), np.ones(len(flat))]
    if part == "Bush_dis":  # the rig's body frame mirrors the discharge bush (shapes.SIDE = -1): convex to -x
        poly = poly * [-1.0, 1.0]
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(poly, axis=0).T))]
    return dict(R=R, poly=poly, seg=seg, s=s, s_arc_end=float(s[len(arc) - 1]), L=float(s[-1]))


def sim(p, sc, th, t):
    c, s_ = np.cos(th), np.sin(th)
    return sc * (p @ np.array([[c, s_], [-s_, c]])) + t


def ransac_circle(P, rmin, rmax, it=3000, tol=1.5, rng=np.random.default_rng(0)):
    best = (0, None)
    for _ in range(it):
        i = rng.choice(len(P), 3, replace=False)
        try:
            c, R, _ = B.circfit(P[i])
        except Exception:
            continue
        if not (rmin < R < rmax):
            continue
        inl = np.abs(np.hypot(*(P - c).T) - R) < tol
        if inl.sum() > best[0]:
            best = (inl.sum(), inl)
    if best[1] is None:
        return None
    c, R, _ = B.circfit(P[best[1]])
    inl = np.abs(np.hypot(*(P - c).T) - R) < tol
    c, R, _ = B.circfit(P[inl])
    return c, R, inl


def place(part, photo):
    """Arc circle by RANSAC (R constrained to the part at 10 - 12.6 um/px) anchors the arc centre and
    the scale; the rotation about it is a 1-D search (0.25 deg) of the median point-model distance,
    then rigid ICP (scale fixed)."""
    pts = B.analyse(photo); chains = B.chain(pts)
    E, Wp, Wpx, lab = [], [], [], []
    for c in chains:
        l, _, _ = W.label_chain(c)
        for p, li in zip(c, l):
            E.append([p["ex"], p["ey"]]); Wp.append([p["wx"], p["wy"]]); Wpx.append(p["w_px"]); lab.append(li)
    if len(E) < 50:
        return dict(file=photo.name, placed=False, reason="too few edge points")
    E = np.array(E); Wp = np.array(Wp); Wpx = np.array(Wpx); lab = np.array(lab)
    Ef = E * [1, -1]
    m = model(part)
    use = lab != "fillet"
    rc = ransac_circle(Ef[use], 1e3 * m["R"] / 12.6, 1e3 * m["R"] / 10.0)
    if rc is None or rc[2].sum() < 60:
        return dict(file=photo.name, placed=False, reason="no arc circle")
    cen, Rpx, inl = rc
    chord = np.hypot(*(Ef[use][inl].max(0) - Ef[use][inl].min(0)))
    sc = m["R"] / Rpx
    tree = cKDTree(m["poly"])
    best = (np.inf, 0)
    for th in np.radians(np.arange(-90, 90, 0.25)):  # photos taken upright: no 180 deg (top-bottom) swap
        q = sim(Ef[use] - cen, sc, th, np.zeros(2))
        d, _ = tree.query(q)
        sc_ = np.median(np.minimum(d, 0.2))
        if sc_ < best[0]:
            best = (sc_, th)
    th = best[1]; t = -sim(cen[None], sc, th, np.zeros(2))[0]
    for _ in range(30):  # rigid ICP, scale fixed
        q = sim(Ef[use], sc, th, t); d, idx = tree.query(q)
        keep = d < max(3 * np.median(d), 0.01)
        P, Q = sc * Ef[use][keep], m["poly"][idx[keep]]
        mp, mq = P.mean(0), Q.mean(0); U, S, Vt = np.linalg.svd((P - mp).T @ (Q - mq))
        D = np.diag([1, np.sign(np.linalg.det(U @ Vt))]); Rm = U @ D @ Vt
        th = np.arctan2(Rm[0, 1], Rm[0, 0]); t = mq - mp @ Rm
    q = sim(Ef, sc, th, t); d, idx = tree.query(q)
    rms_um = float(1e3 * np.sqrt(np.mean(np.minimum(d[use], 0.1) ** 2)))
    med_um = float(1e3 * np.median(d[use]))
    return dict(file=photo.name, placed=True, how=f"arc circle R {Rpx:.0f} px (chord {chord:.0f} px), rotation search",
                scale_um_px=float(1e3 * sc), theta_rad=float(th), t=t.tolist(), rms_um=rms_um, med_um=med_um, n=int(len(E)),
                s_mm=m["s"][idx].tolist(), w_mm=(Wpx * sc).tolist(), lab=lab.tolist(), dist_um=(1e3 * d).tolist(),
                q=q.tolist(), qw=sim(Wp * [1, -1], sc, th, t).tolist())


def manual_place(part, photo, manual):
    """Placement from the alignment tool (tools/bush_align, placement_manual.json): the same point
    outputs as place(), with the user's scale, rotation, translation and flip."""
    ent = {e["file"]: e for e in manual["parts"].get(part, [])}.get(photo.name)
    if ent is None:
        return place(part, photo)
    if not ent.get("use", True):
        return dict(file=photo.name, placed=False, reason="excluded in the alignment tool")
    pts = B.analyse(photo); chains = B.chain(pts)
    E, Wp, Wpx, lab = [], [], [], []
    for c in chains:
        l, _, _ = W.label_chain(c)
        for p, li in zip(c, l):
            E.append([p["ex"], p["ey"]]); Wp.append([p["wx"], p["wy"]]); Wpx.append(p["w_px"]); lab.append(li)
    E = np.array(E); Wp = np.array(Wp); Wpx = np.array(Wpx); lab = np.array(lab)
    f = -1.0 if ent.get("flip", 1) == -1 else 1.0
    sc = float(ent["scale_um_px"]) / 1e3; th = float(ent["theta_rad"]); t = np.array(ent["t"], float)
    m = model(part); tree = cKDTree(m["poly"])
    q = sim(E * [f, -1], sc, th, t); d, idx = tree.query(q)
    use = np.isin(lab, ["arc_convex", "flat"])
    return dict(file=photo.name, placed=True, how="manual (alignment tool)", flip=f, scale_um_px=1e3 * sc,
                theta_rad=th, t=t.tolist(), rms_um=float(1e3 * np.sqrt(np.mean(np.minimum(d[use], 0.1) ** 2))),
                med_um=float(1e3 * np.median(d[use])), n=int(len(E)), s_mm=m["s"][idx].tolist(),
                w_mm=(Wpx * sc).tolist(), lab=lab.tolist(), dist_um=(1e3 * d).tolist(), q=q.tolist(),
                qw=sim(Wp * [f, -1], sc, th, t).tolist())


def mosaic(part, places, m, px_mm=0.010):
    q = m["poly"]; lo = q.min(0) - 0.6; hi = q.max(0) + 0.6
    Wd, Ht = int((hi[0] - lo[0]) / px_mm), int((hi[1] - lo[1]) / px_mm)
    acc = np.zeros((Ht, Wd), np.float32); cnt = np.zeros((Ht, Wd), np.float32)
    for p in places:
        if not p.get("placed"):
            continue
        g = cv2.imread(str(ROOT / "Component_profile" / part / p["file"]), 0).astype(np.float32)
        sc, th, t = p["scale_um_px"] / 1e3, p["theta_rad"], np.array(p["t"])
        c, s_ = np.cos(th), np.sin(th)
        # pixel (u,v) -> model (x,y): [u, -v] -> sim; model -> mosaic col=(x-lo)/px, row=(hi_y - y)/px
        Mx = np.array([[sc * c, sc * s_, t[0]], [-sc * s_ * -1 * -1, sc * c * -1 * -1, 0]])
        # build explicitly
        A = np.array([[sc * c / px_mm, sc * s_ / px_mm, (t[0] - lo[0]) / px_mm],
                      [-(-sc * s_) / px_mm * -1, -(sc * c) * -1 / px_mm * -1, 0.0]])
        # x = sc*(u*c - (-v)*s_) ... use point mapping to derive the affine robustly
        src = np.float32([[0, 0], [639, 0], [0, 479]])
        dst = sim(src * [p.get("flip", 1.0), -1], sc, th, t)
        dst = np.float32(np.c_[(dst[:, 0] - lo[0]) / px_mm, (hi[1] - dst[:, 1]) / px_mm])
        Aff = cv2.getAffineTransform(src, dst)
        wimg = cv2.warpAffine(g, Aff, (Wd, Ht), flags=cv2.INTER_LINEAR, borderValue=-1)
        mk = cv2.warpAffine(np.ones_like(g), Aff, (Wd, Ht), flags=cv2.INTER_NEAREST, borderValue=0)
        acc = np.where(mk > 0, wimg, acc); cnt = np.maximum(cnt, mk)
    img = np.where(cnt > 0, acc / np.maximum(cnt, 1), 40).astype(np.uint8)
    rgb = cv2.cvtColor(img, cv2.COLOR_GRAY2BGR)
    poly = np.int32(np.c_[(q[:, 0] - lo[0]) / px_mm, (hi[1] - q[:, 1]) / px_mm])
    cv2.polylines(rgb, [poly], False, (0, 220, 255), 1)
    return rgb, lo, hi


def main(manual=None, od=OUT):
    od.mkdir(parents=True, exist_ok=True)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "serif", "font.serif": ["Liberation Serif", "DejaVu Serif"], "mathtext.fontset": "stix"})
    allp = {}
    for part in KEY:
        m = model(part)
        places = [(manual_place(part, f, manual) if manual is not None else place(part, f)) for f in sorted((ROOT / "Component_profile" / part).glob("*.jpg"))]
        places = [p for p in places if p]
        allp[part] = [{k: v for k, v in p.items() if k not in ("s_mm", "w_mm", "lab", "dist_um", "q", "qw")} for p in places]
        rgb, lo, hi = mosaic(part, places, m)
        cv2.imwrite(str(od / f"{part}_mosaic.png"), rgb)
        # rows: accepted points close to the model (< 60 um), not 'short'
        rows = []
        for p in places:
            if not p.get("placed"): continue
            for s, w, l, d in zip(p["s_mm"], p["w_mm"], p["lab"], p["dist_um"]):
                if d < 60 and l != "short":
                    rows.append([p["file"], s, w, l, d])
        with open(od / f"{part}_w_of_s.csv", "w", newline="", encoding="utf-8") as fh:
            wr = csv.writer(fh); wr.writerow(["photo", "s_mm", "w_mm", "segment", "dist_to_model_um"]); wr.writerows(rows)
        S = np.array([r[1] for r in rows]); Wv = np.array([r[2] for r in rows])
        # binned w(s), 0.25 mm
        edges = np.arange(0, m["L"] + 0.25, 0.25); cen = 0.5 * (edges[1:] + edges[:-1])
        med = np.array([np.median(Wv[(S >= a) & (S < b)]) if ((S >= a) & (S < b)).sum() >= 5 else np.nan for a, b in zip(edges[:-1], edges[1:])])
        nphot = np.array([len({r[0] for r in rows if a <= r[1] < b}) for a, b in zip(edges[:-1], edges[1:])])
        with open(od / f"{part}_w_of_s.dat", "w", encoding="utf-8") as fh:
            fh.write(f'TITLE = "{part} chamfer band width along the contour"\nVARIABLES = "s_mm" "w_med_mm" "n_photos"\nZONE T="0.25 mm bins" I={len(cen)}\n')
            for a, b, c in zip(cen, med, nphot):
                fh.write(f"{a:.3f} {b:.5f} {c}\n")
        fig, ax = plt.subplots(figsize=(7.2, 3.2))
        files = sorted({r[0] for r in rows}); cmap = plt.get_cmap("tab10")
        for k, fn in enumerate(files):
            q = [r for r in rows if r[0] == fn]
            ax.plot([r[1] for r in q], [1e3 * r[2] for r in q], ".", ms=2, color=cmap(k % 10), alpha=0.6)
        ax.plot(cen, 1e3 * med, "k-", lw=1.4, label="median (0.25 mm bins)")
        ax.axvline(m["s_arc_end"], color="#999999", lw=0.8, ls="--")
        ax.text(m["s_arc_end"] / 2, 1.02, "arc", transform=ax.get_xaxis_transform(), ha="center", fontsize=9)
        ax.text((m["s_arc_end"] + m["L"]) / 2, 1.02, "flat", transform=ax.get_xaxis_transform(), ha="center", fontsize=9)
        ax.set_xlim(0, m["L"]); ax.set_ylim(0, None)
        ax.set_xlabel(r"contour coordinate $s$ (mm): arc from the lower corner, then the flat", fontsize=9)
        ax.set_ylabel(r"chamfer band width $w$ ($\mu$m)", fontsize=9)
        ax.legend(loc="upper right", frameon=False, fontsize=8)
        fig.tight_layout(); fig.savefig(od / f"{part}_w_of_s.png", dpi=160); plt.close(fig)
        # contour map: model outline coloured by w
        fig, ax = plt.subplots(figsize=(4.4, 6.0))
        ax.plot(m["poly"][:, 0], m["poly"][:, 1], color="#bbbbbb", lw=0.8)
        Q = np.array([pp for p in places if p.get("placed") for pp, d in zip(p["q"], p["dist_um"]) if d < 60])
        Wq = np.array([w for p in places if p.get("placed") for w, d in zip(p["w_mm"], p["dist_um"]) if d < 60])
        sc_ = ax.scatter(Q[:, 0], Q[:, 1], c=1e3 * Wq, s=3, cmap="viridis", vmin=np.percentile(1e3 * Wq, 2), vmax=np.percentile(1e3 * Wq, 98))
        cb = fig.colorbar(sc_, ax=ax, shrink=0.8); cb.set_label(r"$w$ ($\mu$m)", fontsize=9)
        ax.set_aspect("equal"); ax.set_xlabel("x (mm)", fontsize=9); ax.set_ylabel("y (mm)", fontsize=9)
        fig.tight_layout(); fig.savefig(od / f"{part}_contour_w.png", dpi=160); plt.close(fig)
        cov = np.isfinite(med)
        print(f"== {part}: contour length {m['L']:.2f} mm (arc {m['s_arc_end']:.2f}); covered bins {cov.mean() * 100:.0f}%")
        for p in allp[part]:
            print("  ", p["file"][13:24], p.get("how", p.get("reason")), *(f"scale {p['scale_um_px']:.2f} med {p['med_um']:.1f}um rms {p['rms_um']:.1f}um".split() if p.get("placed") else []))
        arcm = (cen < m["s_arc_end"]) & cov; flm = (cen >= m["s_arc_end"]) & cov
        print(f"   arc w median {1e3 * np.nanmedian(med[arcm]):.0f} um (bins {arcm.sum()}), flat {1e3 * np.nanmedian(med[flm]):.0f} um (bins {flm.sum()})")
        print("   w(s) bins (s mm: um, photos):", " ".join(f"{a:.1f}:{1e3*b:.0f}/{c}" for a, b, c in zip(cen[::2], med[::2], nphot[::2]) if np.isfinite(b)))
    (od / "placement.json").write_text(json.dumps(allp, indent=1), encoding="utf-8")


if __name__ == "__main__":
    # python scripts/bush_contour_merge.py [placement_manual.json]  -> merge/ (auto) or merge_manual/
    if len(sys.argv) > 1:
        main(json.loads(Path(sys.argv[1]).read_text(encoding="utf-8")), OUT.parent / "merge_manual")
    else:
        main()
