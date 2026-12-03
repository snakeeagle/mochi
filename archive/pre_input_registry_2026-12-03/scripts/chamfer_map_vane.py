"""Chamfer map of the vane flanks from the USB-microscope photos, by merging photos.

    python scripts/chamfer_map_vane.py

Photos: Component_profile/Vane/ (2026-11-13). User (2026-11-26): every photo has the cylinder
side UP; 19_53_44 .. 19_54_15 walk DOWN the discharge flank (19_53_44 shows the vane-cylinder
fillet, 19_54_15 the tip round); 19_54_19 .. 19_54_33 walk UP the suction flank from the tip.
Fillet tangent (vane-cylinder) to tip = 23.043 mm (user). Drawing: tip round R1.5, vane-cylinder
fillet R2.1.

Steps
 1. flank edge per photo: straight line through the gradient points of the band, then
    perpendicular intensity profiles every 2 px along it: E_edge = face->band step (visible
    boundary), E_wall = band->background step (true flank), w = |E_wall - E_edge|;
 2. scale per photo from a fillet seen in it (circle through the E_wall points of the corner:
    R2.1 at the top, R1.5 at the tip); photos without a corner take the median of those;
 3. placement: texture NCC between photos of one flank (high-pass, bright face only) chains
    them; the chain that holds the top fillet is placed from the fillet tangent (d = 23.043 mm
    from the tip), the photo that holds the tip from the tip flat (d = 0); a chain with neither
    is reported with its allowed range only.
Outputs -> results/chamfer_profile/chamfer_map/vane/
"""
from __future__ import annotations

import json
from pathlib import Path

import cv2
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "Component_profile" / "Vane"
OUT = ROOT / "results" / "chamfer_profile" / "chamfer_map" / "vane"
DIS = ["19_53_44", "19_53_46", "19_53_47", "19_53_54", "19_53_57", "19_53_59", "19_54_15"]
SUC = ["19_54_19", "19_54_21", "19_54_22", "19_54_23", "19_54_33"]
TOP_TO_TIP_MM = 23.043
TIP_R_MM, TOP_R_MM = 1.5, 2.1
NOMINAL_UM_PX = 11.19


def load(name):
    return cv2.imread(str(SRC / f"WIN_20261113_{name}_Pro.jpg"), cv2.IMREAD_GRAYSCALE).astype(float)


def flank_line(img, face_right: bool):
    """x(y) = a + b y of the band (dark line) between the face and the background."""
    g = gaussian_filter(img, 1.5)
    H, W = img.shape
    pts = []
    for y in range(10, H - 10, 4):
        row = g[y]
        # band = darkest point next to the bright face: search columns where face is bright
        c = np.arange(20, W - 20)
        if face_right:
            score = row[c] - 0.5 * (row[np.minimum(c + 12, W - 1)])
        else:
            score = row[c] - 0.5 * (row[np.maximum(c - 12, 0)])
        j = c[int(np.argmin(score))]
        pts.append((y, j))
    pts = np.array(pts, float)
    keep = np.ones(len(pts), bool)
    for _ in range(6):
        b, a = np.polyfit(pts[keep, 0], pts[keep, 1], 1)
        r = pts[:, 1] - (a + b * pts[:, 0])
        keep = np.abs(r) < max(3.0, 2.5 * np.std(r[keep]))
    return a, b, pts[keep]


def profiles(img, a, b, face_right: bool, y_range=None, half=30.0, step=2):
    g = gaussian_filter(img, 1.0)
    H, W = img.shape
    t = np.arange(-half, half + 1e-9, 0.25)
    n = np.array([1.0, -b]) / np.hypot(1.0, b)  # +x-ish normal
    if not face_right:
        n = -n  # n points from the background toward the face
    out = []
    ys = np.arange(5, H - 5, step) if y_range is None else np.arange(*y_range, step)
    for y in ys:
        p0 = np.array([a + b * y, y])
        xy = p0[:, None] + n[:, None] * t
        if (xy[0] < 2).any() or (xy[0] > W - 3).any() or (xy[1] < 2).any() or (xy[1] > H - 3).any():
            continue
        p = map_coordinates(g, [xy[1], xy[0]], order=1)
        jm = int(np.argmin(np.where(np.abs(t) < 12, p, np.inf)))
        bg, face = p[t < t[jm] - 6], p[t > t[jm] + 6]
        if len(bg) < 8 or len(face) < 8:
            continue
        Iface, Ibg, Imin = np.percentile(face, 70), np.median(bg), p[jm]
        if Iface < 110 or Iface - Imin < 50 or Ibg - Imin < 8:
            continue
        d = np.gradient(gaussian_filter(p, 2.0), 0.25)
        s1 = (t < t[jm]) & (t > t[jm] - 20)  # background -> band: falling (wall)
        s2 = (t > t[jm]) & (t < t[jm] + 20)  # band -> face: rising (visible edge)
        j1 = np.where(s1)[0][np.argmin(d[s1])]
        j2 = np.where(s2)[0][np.argmax(d[s2])]

        def peak(j):
            if 0 < j < len(d) - 1:
                aa, bb, cc = d[j - 1], d[j], d[j + 1]
                den = aa - 2 * bb + cc
                if den != 0:
                    return t[j] + 0.125 * (aa - cc) / den
            return t[j]

        tw, te = peak(j1), peak(j2)
        if te - tw < 1.5:
            continue
        out.append((y, tw, te, Iface, Ibg, Imin))
    return np.array(out)


def corner_scale(img, face_right: bool, kind: str):
    """Circle through the band->background (wall) points of the corner; returns R in px."""
    g = gaussian_filter(img, 1.5)
    gy, gx = np.gradient(g)
    mag = np.hypot(gx, gy)
    ys, xs = np.nonzero(mag > np.percentile(mag, 96))
    P = np.c_[xs, ys].astype(float)
    if kind == "top":
        P = P[P[:, 1] < 140]
    else:
        P = P[(P[:, 1] > 120)]
    if len(P) < 50:
        return np.nan
    rng = np.random.default_rng(0)
    best = (0, None)
    for _ in range(4000):
        a, b, c = P[rng.choice(len(P), 3, replace=False)]
        A = np.array([2 * (b - a), 2 * (c - a)])
        y = np.array([b @ b - a @ a, c @ c - a @ a])
        try:
            cen = np.linalg.solve(A, y)
        except np.linalg.LinAlgError:
            continue
        R = np.linalg.norm(a - cen)
        if not 60 < R < 260:
            continue
        nn = np.sum(np.abs(np.linalg.norm(P - cen, axis=1) - R) < 1.5)
        if nn > best[0]:
            best = (nn, (cen, R))
    if best[1] is None:
        return np.nan, None, 0
    return best[1][1], best[1][0], best[0]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rec = {}
    for side, names, face_right in (("discharge", DIS, True), ("suction", SUC, False)):
        for nm in names:
            img = load(nm)
            a, b, kp = flank_line(img, face_right)
            pr = profiles(img, a, b, face_right)
            rec[nm] = dict(side=side, a=a, b=b, prof=pr, angle_deg=float(np.degrees(np.arctan(b))))
            w = (pr[:, 2] - pr[:, 1]) if len(pr) else np.array([])
            print(f"{side:9s} {nm}: line x = {a:.1f} + {b:.4f} y ({np.degrees(np.arctan(b)):.2f} deg), "
                  f"{len(pr)} profiles, w {np.median(w) if len(w) else np.nan:.1f} px")
    # corner scales
    for nm, kind in (("19_53_44", "top"), ("19_54_15", "tip"), ("19_54_19", "tip")):
        R, cen, n = corner_scale(load(nm), nm in DIS, kind)
        want = TOP_R_MM if kind == "top" else TIP_R_MM
        rec[nm]["corner"] = dict(kind=kind, R_px=float(R), inliers=int(n),
                                 um_px=float(want * 1e3 / R) if np.isfinite(R) else np.nan)
        print(f"corner {nm} ({kind}, R{want}): R = {R:.1f} px, {n} inliers -> {want * 1e3 / R:.2f} um/px")
    np.save(OUT / "vane_profiles.npy", rec, allow_pickle=True)



# --------------------------------------------------------------------------------------------
# Map: place the per-photo profiles along the flank, d = distance from the tip flat (mm)
# --------------------------------------------------------------------------------------------
# Rows of the photo frames (one chain = one frame). Offsets from the texture NCC (2026-11-26):
CHAIN_A = {"19_53_44": 0, "19_53_46": 156, "19_53_47": 322}  # holds the vane-cylinder fillet
CHAIN_B = {"19_53_54": 0, "19_53_57": 269, "19_53_59": 307}  # no anchor
TOP_TANGENT_ROW_A = 103.0  # 19_53_44: concave fillet ends / straight flank starts (w_points labels)
TIP_ROW = {"19_54_15": 292.0, "19_54_19": 305.0}  # tip flat (visible edge) in the tip photos
FLANK_ROWS_TIP = {"19_54_15": (5, 165), "19_54_19": (5, 175)}  # straight flank above the round


def tip_profiles(nm, face_right):
    img = load(nm)
    lo, hi = FLANK_ROWS_TIP[nm]
    sub = img[lo:hi]
    a, b, _ = flank_line(sub, face_right)
    pr = profiles(img, a - b * lo, b, face_right, y_range=(lo, hi))
    return pr


def build(um_px=NOMINAL_UM_PX):
    rec = np.load(OUT / "vane_profiles.npy", allow_pickle=True).item()
    s = um_px * 1e-3  # mm per px
    zones = {}
    # discharge chain A
    d, w, src = [], [], []
    for nm, off in CHAIN_A.items():
        pr = rec[nm]["prof"]
        d += list(TOP_TO_TIP_MM - (pr[:, 0] + off - TOP_TANGENT_ROW_A) * s)
        w += list((pr[:, 2] - pr[:, 1]) * um_px)
        src += [nm] * len(pr)
    d, w = np.array(d), np.array(w)
    keep = d <= TOP_TO_TIP_MM  # below the fillet tangent
    zones["dis_A"] = (d[keep], w[keep], np.array(src)[keep])
    a_bottom = float(d[keep].min())
    # tip photo
    prt = tip_profiles("19_54_15", True)
    dt = (TIP_ROW["19_54_15"] - prt[:, 0]) * s
    zones["dis_tip"] = (dt, (prt[:, 2] - prt[:, 1]) * um_px, np.array(["19_54_15"] * len(prt)))
    tip_top = float(dt.max())
    # chain B: allowed range between A and the tip photo
    rows_b, w_b, src_b = [], [], []
    for nm, off in CHAIN_B.items():
        pr = rec[nm]["prof"]
        rows_b += list(pr[:, 0] + off)
        w_b += list((pr[:, 2] - pr[:, 1]) * um_px)
        src_b += [nm] * len(pr)
    rows_b = np.array(rows_b)
    span_b = (rows_b.max() - rows_b.min()) * s
    d0_max = a_bottom  # B top no higher than A bottom
    d0_min = tip_top + span_b  # B bottom no lower than the tip photo top
    d0 = 0.5 * (d0_max + d0_min)
    zones["dis_B"] = (d0 - (rows_b - rows_b.min()) * s, np.array(w_b), np.array(src_b))
    # suction: tip photo placed, others order only
    prs = tip_profiles("19_54_19", False)
    ds = (TIP_ROW["19_54_19"] - prs[:, 0]) * s
    zones["suc_tip"] = (ds, (prs[:, 2] - prs[:, 1]) * um_px, np.array(["19_54_19"] * len(prs)))
    for nm in SUC[1:]:
        pr = rec[nm]["prof"]
        zones[f"suc_{nm}"] = ((pr[:, 0]) * s, (pr[:, 2] - pr[:, 1]) * um_px, np.array([nm] * len(pr)))
    meta = dict(
        um_px=um_px,
        chain_A_bottom_d_mm=a_bottom,
        tip_photo_top_d_mm=tip_top,
        chain_B_span_mm=float(span_b),
        chain_B_top_d_range_mm=[float(d0_min), float(d0_max)],
        chain_B_top_d_used_mm=float(d0),
    )
    return zones, meta


def write_outputs():
    import matplotlib

    matplotlib.use("Agg")
    import sys as _s

    import matplotlib.pyplot as plt

    _s.path.insert(0, str(ROOT / "src"))
    from mochi.film9.io import point_zone, write_dat

    zones, meta = build()
    kr = "Malgun Gothic"
    plt.rcParams.update({"font.family": ["Times New Roman", kr], "mathtext.fontset": "stix",
                         "axes.unicode_minus": False, "font.size": 11, "axes.grid": True,
                         "grid.color": "#dddddd", "grid.linewidth": 0.6})
    # discharge flank, placed
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    lo, hi = meta["chain_B_top_d_range_mm"]
    span = meta["chain_B_span_mm"]
    ax.axvspan(lo - span, hi, color="#eeeeee", zorder=0)
    for key, col, lab in (("dis_A", "#257de0", "구간 A (19_53_44·46·47), 필렛 기준 위치"),
                          ("dis_B", "#f47230", "구간 B (19_53_54·57·59), 위치 ±%.1f mm" % (0.5 * (hi - lo))),
                          ("dis_tip", "#00b894", "19_54_15, 팁 기준 위치")):
        d, w, _ = zones[key]
        o = np.argsort(d)
        ax.plot(d[o], w[o], ".", ms=2.5, color=col, label=lab)
    ax.set_xlim(0, 24)
    ax.set_xlabel("팁에서의 거리 $d$ (mm)", fontfamily=kr)
    ax.set_ylabel("모따기 폭 $w$ (µm)", fontfamily=kr)
    ax.set_title("베인 토출 측면 모따기 지도 (회색: 구간 B가 놓일 수 있는 범위)", fontsize=11, fontfamily=kr)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1, frameon=False, prop={"family": kr, "size": 9.5})
    fig.savefig(OUT / "vane_discharge_w_of_d.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    # suction: per photo (order only)
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    keys = ["suc_tip"] + [f"suc_{nm}" for nm in SUC[1:]]
    data = [zones[k][1] for k in keys]
    ax.boxplot(data, whis=(10, 90), showfliers=False)
    ax.set_xticks(range(1, len(keys) + 1), ["19_54_19\n(팁 위)"] + [nm for nm in SUC[1:]], fontfamily=kr)
    ax.set_ylabel("모따기 폭 $w$ (µm)", fontfamily=kr)
    ax.set_title("베인 흡입 측면: 사진별 모따기 폭 (팁에서 위로 찍은 순서, 위치 미정)", fontsize=11, fontfamily=kr)
    fig.savefig(OUT / "vane_suction_w_by_photo.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    zl = []
    for k, (d, w, src) in zones.items():
        o = np.argsort(d)
        zl.append(point_zone(k, [d[o], w[o]]))
    write_dat(OUT / "vane_chamfer_map.dat", ["d_mm", "w_um"], zl,
              title="Vane chamfer width along the flank (d from the tip; suc_<photo> zones: d is the local row distance)")
    summ = {}
    for k, (d, w, src) in zones.items():
        summ[k] = dict(n=int(len(w)), w_med_um=float(np.median(w)), w_p10_um=float(np.percentile(w, 10)),
                       w_p90_um=float(np.percentile(w, 90)), d_min_mm=float(d.min()), d_max_mm=float(d.max()))
    (OUT / "vane_summary.json").write_text(json.dumps(dict(meta=meta, zones=summ), indent=1), encoding="utf-8")
    for k, v in summ.items():
        print(k, v)
    print(meta)


if __name__ == "__main__":
    import sys as _sys
    if "--map" not in _sys.argv:
        main()
    write_outputs()
