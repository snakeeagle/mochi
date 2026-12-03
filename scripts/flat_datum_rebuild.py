"""Rebuild a bush from ALL microscope photos with the flat-datum placement.

For each photo (placement_flatdatum.json): image -> drawing frame (flat at x = +-d, arc R about the origin).
 1. mosaic: all photos warped into the drawing frame at 5 um/px, feather-weighted average (no overwrite)
 2. consensus contour: every E_wall / E_edge point is projected onto the drawing outline -> (s, normal offset);
    0.1 mm bins in s, median over all points of all photos -> rebuilt true wall, rebuilt end-face edge, w(s), photo count
 3. mosaic figures with the traced outlines (drawing, rebuilt E_wall / E_edge, photo footprints) + zoomed crops
Usage: python scripts/flat_datum_rebuild.py [Bush_suc|Bush_dis ...]   (default: Bush_suc)
Outputs -> results/chamfer_profile/flat_datum/rebuild_<part>/
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np, cv2
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parent))
import flat_datum_place as F  # noqa: E402
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FD = ROOT / "results/chamfer_profile/flat_datum"; MG = ROOT / "results/chamfer_profile/merge"
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
                     "mathtext.fontset": "stix", "font.size": 9})
PX = 0.005  # mm per mosaic pixel


def sim(p, sc, th, t):
    c, s = np.cos(th), np.sin(th)
    return sc * (p @ np.array([[c, s], [-s, c]])) + t


def outline_s(sgn):
    """Drawing outline ordered from the lower flat/fillet corner: lower fillet -> arc (bottom to top) -> upper fillet -> flat (top to bottom)."""
    P, geo = F.drawing_outline(sgn)  # arc(-a..a), top fillet, flat (top->bottom), bottom fillet
    # rotate the order so it starts at the end of the flat (bottom) -> bottom fillet -> arc -> top fillet -> flat
    n_arc, n_f, n_flat = 2000, 300, 1200
    P = np.vstack([P[n_arc + n_f + n_flat:], P[:n_arc + n_f + n_flat]])
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    nrm = np.gradient(P, axis=0); nrm = np.c_[nrm[:, 1], -nrm[:, 0]]; nrm /= np.linalg.norm(nrm, axis=1, keepdims=True)
    # outward normal: away from the piece centroid
    cen = P.mean(0)
    if np.median(np.sum((P - cen) * nrm, axis=1)) < 0:
        nrm = -nrm
    marks = dict(fillet_lo_end=float(s[n_f]), arc_end=float(s[n_f + n_arc]), fillet_hi_end=float(s[n_f + n_arc + n_f]), L=float(s[-1]))
    return P, s, nrm, marks


def project(Q, P, s, nrm, tree):
    _, i = tree.query(Q)
    return s[i], np.sum((Q - P[i]) * nrm[i], axis=1)


def photos(part, placement_file, only_use=True):
    d = json.loads((MG / placement_file).read_text(encoding="utf-8"))["parts"][part]
    out = []
    for e in d:
        if only_use and not e.get("use", True):
            continue
        z = np.load(FD / f"pts_{part}_{Path(e['file']).stem}.npz")
        f = -1.0 if e.get("flip", 1) == -1 else 1.0
        sc = e["scale_um_px"] / 1e3; th = e["theta_rad"]; t = np.array(e["t"])
        out.append(dict(file=e["file"], sc=sc, th=th, t=t, f=f, lab=z["lab"],
                        Qw=sim(z["Wl"] * [f, -1], sc, th, t), Qe=sim(z["E"] * [f, -1], sc, th, t), w=1e3 * z["w_px"] * sc))
    return out


def mosaic(part, ph, P):
    lo = P.min(0) - 0.5; hi = P.max(0) + 0.5
    Wd, Ht = int((hi[0] - lo[0]) / PX), int((hi[1] - lo[1]) / PX)
    acc = np.zeros((Ht, Wd), np.float32); wsum = np.zeros((Ht, Wd), np.float32); cnt = np.zeros((Ht, Wd), np.uint8)
    src = np.float32([[0, 0], [639, 0], [0, 479]])
    yy, xx = np.mgrid[0:480, 0:640]
    feather = np.minimum.reduce([xx, 639 - xx, yy, 479 - yy]).astype(np.float32)
    feather = np.clip(feather / 60.0, 0, 1) ** 2 + 1e-3
    for p in ph:
        g = cv2.imread(str(ROOT / "Component_profile" / part / p["file"]), 0).astype(np.float32)
        g = g * (128.0 / np.median(g))  # crude exposure normalisation
        dst = sim(src * [p["f"], -1], p["sc"], p["th"], p["t"])
        dst = np.float32(np.c_[(dst[:, 0] - lo[0]) / PX, (hi[1] - dst[:, 1]) / PX])
        A = cv2.getAffineTransform(src, dst)
        wi = cv2.warpAffine(g * feather, A, (Wd, Ht), flags=cv2.INTER_LINEAR, borderValue=0)
        wf = cv2.warpAffine(feather, A, (Wd, Ht), flags=cv2.INTER_LINEAR, borderValue=0)
        acc += wi; wsum += wf; cnt += (wf > 1e-3).astype(np.uint8)
    img = np.where(wsum > 1e-3, acc / np.maximum(wsum, 1e-6), 40)
    return np.clip(img, 0, 255).astype(np.uint8), cnt, lo, hi


def consensus(ph, P, s, nrm, L, ds=0.1, tol=0.06):
    tree = cKDTree(P)
    edges = np.arange(0, L + ds, ds); cen = 0.5 * (edges[1:] + edges[:-1])
    S_w, O_w, S_e, O_e, W_, ID = [], [], [], [], [], []
    for k, p in enumerate(ph):
        m = np.isin(p["lab"], ["flat", "arc_convex", "fillet"])
        sw, ow = project(p["Qw"][m], P, s, nrm, tree); se, oe = project(p["Qe"][m], P, s, nrm, tree)
        keep = np.abs(ow) < tol
        S_w += list(sw[keep]); O_w += list(ow[keep]); S_e += list(sw[keep]); O_e += list(oe[keep]); W_ += list(p["w"][m][keep]); ID += [k] * int(keep.sum())
    S_w, O_w, O_e, W_, ID = map(np.array, (S_w, O_w, O_e, W_, ID))
    res = dict(s=cen, wall=np.full(len(cen), np.nan), edge=np.full(len(cen), np.nan), w=np.full(len(cen), np.nan),
               w_spread=np.full(len(cen), np.nan), nph=np.zeros(len(cen), int))
    for i, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        m = (S_w >= a) & (S_w < b)
        if m.sum() < 2:  # points are ~35 um apart: ~3 per 0.1 mm bin and photo
            continue
        res["wall"][i] = 1e3 * np.median(O_w[m]); res["edge"][i] = 1e3 * np.median(O_e[m]); res["w"][i] = np.median(W_[m])
        ids = np.unique(ID[m]); res["nph"][i] = len(ids)
        if len(ids) > 1:
            meds = [np.median(W_[m & (ID == j)]) for j in ids]
            res["w_spread"][i] = float(np.max(meds) - np.min(meds))
    return res


COL = dict(draw="#ffd400", wall="#ff3b30", edge="#00c8ff")


def mosaic_figs(part, od, img, lo, hi, ph, P, wall_xy, edge_xy, mk, s):
    """Mosaic with traced outlines: full view (+ photo footprints) and zoomed crops (+ per-photo points)."""
    ext = (lo[0], lo[0] + img.shape[1] * PX, hi[1] - img.shape[0] * PX, hi[1])
    cmap = plt.get_cmap("tab10")

    def base(ax, lw):
        ax.imshow(img, cmap="gray", extent=ext, vmin=0, vmax=255, interpolation="bilinear")
        ax.plot(P[:, 0], P[:, 1], "--", color=COL["draw"], lw=lw, dashes=(4, 3), label="drawing outline (R 7.972, d 3.992, fillet 0.5)")
        ax.plot(wall_xy[:, 0], wall_xy[:, 1], "-", color=COL["wall"], lw=lw, label=r"rebuilt true wall $E_{wall}$ (median of photos)")
        ax.plot(edge_xy[:, 0], edge_xy[:, 1], "-", color=COL["edge"], lw=lw, label=r"rebuilt end-face edge $E_{edge}$ (median of photos)")
        ax.set_aspect("equal"); ax.set_xlabel(r"$x$ (mm)"); ax.set_ylabel(r"$y$ (mm)")

    # full view
    fig, ax = plt.subplots(figsize=(4.6, 10.2))
    base(ax, 0.8)
    src = np.array([[0, 0], [639, 0], [639, 479], [0, 479], [0, 0]], float)
    for k, p in enumerate(ph):
        q = sim(src * [p["f"], -1], p["sc"], p["th"], p["t"])
        ax.plot(q[:, 0], q[:, 1], "-", color=cmap(k % 10), lw=0.6, alpha=0.9)
        c = q[:4].mean(0)
        ax.text(np.clip(c[0], ext[0] + 0.3, ext[1] - 0.3), c[1], p["file"][16:21].replace("_", ":"), color=cmap(k % 10), fontsize=6,
                ha="center", va="center")
    ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3])
    ax.set_title(f"{part}: {len(ph)} photos, flat datum", fontsize=9)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.05), frameon=False, fontsize=7)
    fig.tight_layout(); fig.savefig(od / f"{part}_mosaic_outline.png", dpi=250); plt.close(fig)

    # zoomed crops: points of every photo + consensus curves
    sg = 1.0 if part == "Bush_suc" else -1.0
    tree = cKDTree(s[:, None])
    crops = dict(upper_corner=0.5 * (mk["arc_end"] + mk["fillet_hi_end"]), lower_corner=0.5 * mk["fillet_lo_end"],
                 arc_mid=0.5 * (mk["fillet_lo_end"] + mk["arc_end"]), flat_mid=0.5 * (mk["fillet_hi_end"] + mk["L"]))
    for name, sc_ in crops.items():
        _, i = tree.query([[sc_]]); c = P[int(np.ravel(i)[0])]
        fig, ax = plt.subplots(figsize=(5.0, 5.0))
        base(ax, 1.2)
        for k, p in enumerate(ph):
            m = np.isin(p["lab"], ["flat", "arc_convex", "fillet"])
            ax.plot(p["Qw"][m, 0], p["Qw"][m, 1], ".", ms=2.0, color=cmap(k % 10), alpha=0.8)
            ax.plot(p["Qe"][m, 0], p["Qe"][m, 1], ".", ms=2.0, color=cmap(k % 10), alpha=0.8)
        ax.set_xlim(c[0] - 0.6, c[0] + 0.6); ax.set_ylim(c[1] - 0.6, c[1] + 0.6)
        ax.set_title(f"{part}, {name.replace('_', ' ')} (dots: each photo, coloured by photo)", fontsize=8)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.11), frameon=False, fontsize=7)
        fig.tight_layout(); fig.savefig(od / f"{part}_mosaic_zoom_{name}.png", dpi=220); plt.close(fig)


def main(parts):
    for part in parts:
        od = FD / f"rebuild_{part}"; od.mkdir(parents=True, exist_ok=True)
        sgn = 1.0 if part == "Bush_suc" else -1.0
        P, s, nrm, mk = outline_s(sgn)
        ph = photos(part, "placement_flatdatum.json")
        img, cnt, lo, hi = mosaic(part, ph, P)
        rgb = cv2.cvtColor(img, cv2.COLOR_GRAY2BGR)
        poly = np.int32(np.c_[(P[:, 0] - lo[0]) / PX, (hi[1] - P[:, 1]) / PX])
        cv2.polylines(rgb, [poly], False, (0, 220, 255), 1)
        cv2.imwrite(str(od / f"{part}_mosaic_all_photos.png"), rgb)
        cv2.imwrite(str(od / f"{part}_photo_count.png"), cv2.applyColorMap((np.minimum(cnt, 6) * 42).astype(np.uint8), cv2.COLORMAP_VIRIDIS))
        R = consensus(ph, P, s, nrm, mk["L"])
        print("  bins per photo count:", np.bincount(R["nph"]).tolist(), " uncovered s ranges:",
              [round(float(x_), 1) for x_ in R["s"][np.diff(np.r_[0, (R["nph"] == 0).astype(int)]) != 0]])
        cov1 = np.isfinite(R["w"]).mean(); cov2 = (R["nph"] >= 2).mean()
        # rebuilt curves in xy
        tree = cKDTree(s[:, None]); _, i = tree.query(R["s"][:, None])
        wall_xy = P[i] + nrm[i] * (R["wall"][:, None] / 1e3); edge_xy = P[i] + nrm[i] * (R["edge"][:, None] / 1e3)
        with open(od / f"{part}_rebuilt_contour.dat", "w", encoding="utf-8") as fh:
            fh.write(f'TITLE = "{part} rebuilt from all photos (flat datum)"\n'
                     'VARIABLES = "s_mm" "x_wall_mm" "y_wall_mm" "x_edge_mm" "y_edge_mm" "wall_off_um" "w_um" "w_spread_um" "n_photos"\n'
                     f'ZONE T="0.1 mm bins" I={len(R["s"])}\n')
            for k in range(len(R["s"])):
                fh.write(f'{R["s"][k]:.3f} {wall_xy[k,0]:.5f} {wall_xy[k,1]:.5f} {edge_xy[k,0]:.5f} {edge_xy[k,1]:.5f} '
                         f'{R["wall"][k]:.2f} {R["w"][k]:.2f} {R["w_spread"][k]:.2f} {R["nph"][k]}\n')
        # figure 1: w(s) with the photo-to-photo spread
        fig, ax = plt.subplots(figsize=(7.2, 3.0))
        ax.fill_between(R["s"], R["w"] - R["w_spread"] / 2, R["w"] + R["w_spread"] / 2, color="#bbbbbb", lw=0,
                        label="photo-to-photo spread (max - min)")
        ax.plot(R["s"], R["w"], "k-", lw=1.4, label=f"median, {len(ph)} photos")
        for x_ in (mk["fillet_lo_end"], mk["arc_end"], mk["fillet_hi_end"]):
            ax.axvline(x_, color="#999999", lw=0.7, ls="--")
        for a_, b_, t_ in ((0, mk["fillet_lo_end"], "F"), (mk["fillet_lo_end"], mk["arc_end"], "arc"),
                           (mk["arc_end"], mk["fillet_hi_end"], "F"), (mk["fillet_hi_end"], mk["L"], "flat")):
            ax.text((a_ + b_) / 2, 1.02, t_, transform=ax.get_xaxis_transform(), ha="center", fontsize=8)
        ax.set_xlim(0, mk["L"]); ax.set_ylim(0, None)
        ax.set_xlabel(r"contour coordinate $s$ (mm): lower corner $\rightarrow$ arc $\rightarrow$ upper corner $\rightarrow$ flat")
        ax.set_ylabel(r"chamfer band width $w$ ($\mu$m)")
        ax.legend(loc="lower right", frameon=False, fontsize=8)
        fig.tight_layout(); fig.savefig(od / f"{part}_w_of_s.png", dpi=200); plt.close(fig)
        # figure 2: photos per bin
        fig, ax = plt.subplots(figsize=(7.2, 2.2))
        ax.step(R["s"], R["nph"], "k-", where="mid", lw=1.0)
        ax.set_ylim(0, R["nph"].max() + 1)
        ax.set_xlim(0, mk["L"]); ax.set_xlabel(r"$s$ (mm)"); ax.set_ylabel("photos per bin")
        fig.tight_layout(); fig.savefig(od / f"{part}_coverage.png", dpi=200); plt.close(fig)
        mosaic_figs(part, od, img, lo, hi, ph, P, wall_xy, edge_xy, mk, s)
        # figure 3: rebuilt outline (true wall and end-face edge)
        fig, ax = plt.subplots(figsize=(4.0, 6.4))
        ax.plot(P[:, 0], P[:, 1], color="#bbbbbb", lw=2.0, label="drawing")
        ax.plot(wall_xy[:, 0], wall_xy[:, 1], "k-", lw=0.9, label=r"rebuilt true wall ($E_{wall}$)")
        ax.plot(edge_xy[:, 0], edge_xy[:, 1], "-", color="#1f77b4", lw=0.9, label=r"rebuilt end-face edge ($E_{edge}$)")
        ax.set_aspect("equal"); ax.set_xlabel(r"$x$ (mm)"); ax.set_ylabel(r"$y$ (mm)")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.09), frameon=False, fontsize=8, ncol=1)
        fig.tight_layout(); fig.savefig(od / f"{part}_rebuilt_outline.png", dpi=200); plt.close(fig)
        seg = lambda a_, b_: (R["s"] >= a_) & (R["s"] < b_)
        summ = dict(photos=[p["file"] for p in ph], coverage_any=float(cov1), coverage_2plus=float(cov2),
                    w_med_arc=float(np.nanmedian(R["w"][seg(mk["fillet_lo_end"], mk["arc_end"])])),
                    w_med_flat=float(np.nanmedian(R["w"][seg(mk["fillet_hi_end"], mk["L"])])),
                    w_spread_med=float(np.nanmedian(R["w_spread"])), w_spread_p90=float(np.nanpercentile(R["w_spread"], 90)),
                    wall_offset_med_abs_um=float(np.nanmedian(np.abs(R["wall"]))), marks=mk)
        (od / f"{part}_rebuild_summary.json").write_text(json.dumps(summ, indent=1), encoding="utf-8")
        print(part, json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in summ.items() if k not in ("photos",)}))


if __name__ == "__main__":
    main(sys.argv[1:] or ["Bush_suc"])
