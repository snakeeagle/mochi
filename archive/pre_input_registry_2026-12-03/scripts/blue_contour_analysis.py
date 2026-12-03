"""The manual ("blue") contours of a case measured on their own, without the CAD outlines.

    python scripts/blue_contour_analysis.py ["field_kit/results/Pressure condition 2/2700 RPM"]

Four steps, each a work folder (bench/runs.py naming) with one plot per file, PNG + Tecplot .dat,
and a two-slide deck in the case folder (scripts/make_blue_contour_decks.py):

1. calibration: scale from the visible vane width (drawing 7.998 mm - 2 x C0.1 = 7.798 mm) between
   the two straight vane flanks; checks against the groove-centre stroke (model 8.997 mm) and a
   radial lens-distortion model fitted to the flank straightness.
2. repeatability: every frame's bush contour (flat + arc) brought onto the pooled mean shape by a
   rigid motion found from the points alone; what remains (normal deviation, the area between the
   frame contour and the mean) is marking scatter plus any change of the visible edge with the
   bush position. The vane (fixed, no alignment) and the groove circle give the floor.
3. bush shape: on the pooled aligned points -- flat straightness (also against the adjacent vane
   flank over the same rows, which shares the imaging errors), arc radius (free circle fit),
   centre-to-flat distance, upper / lower halves, suction vs discharge.
4. clearance from the contours: each blue contour moved 0.1 mm along its own normal (C0.1, out of
   the body), the gaps measured point to polyline -- flat face to the vane flank, arc to the
   groove -- with no CAD dimension and no 9-DOF fit.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "src")]

from bench import manual as M  # noqa: E402

VANE_VISIBLE_MM = 7.798  # drawing 7.998 - 2 x C0.1
CHAMFER_MM = 0.1
STROKE_MM = 8.997  # groove-centre stroke of the model
CAD = {"R_arc": 7.972, "flat_offset": 3.992, "fillet": 0.5, "groove_R": 8.0005}
DRAWING = {"flat_len": 11.937, "arc_diameter": 15.944}  # bush drawing = code CAD (user, 10-28)
SIDES = {"BS": ("B_S", "Vane_S", "흡입 부시"), "BD": ("B_D", "Vane_D", "토출 부시")}


# --- 1. calibration ---------------------------------------------------------------------------


@dataclass
class Calib:
    s: float  # mm/px
    tilt: float  # rad, vane direction col = a + b row, b = tan(tilt)
    a: dict  # flank line offsets (px, image col at row 0)
    width_px: float
    width_frame_px: np.ndarray
    flank: dict  # name -> straight points (px)

    def level(self, p: np.ndarray) -> np.ndarray:
        """px (col, row) -> mm, rotated so the vane is vertical, y up."""

        c, sn = np.cos(self.tilt), np.sin(self.tilt)
        col = c * p[:, 0] - sn * p[:, 1]
        row = sn * p[:, 0] + c * p[:, 1]
        return np.c_[col, -row] * self.s


def _parallel(pts: dict) -> tuple[dict, float, np.ndarray]:
    rows, y = [], []
    names = list(pts)
    for i, v in enumerate(names):
        p = pts[v]
        one = np.zeros((len(p), len(names)))
        one[:, i] = 1
        rows.append(np.c_[one, p[:, 1]])
        y.append(p[:, 0])
    a = np.vstack(rows)
    y = np.concatenate(y)
    keep = np.ones(len(y), bool)
    for _ in range(4):
        sol = np.linalg.lstsq(a[keep], y[keep], rcond=None)[0]
        e = y - a @ sol
        keep = np.abs(e) < 3 * np.std(e[keep])
    return dict(zip(names, sol[:-1], strict=True)), float(sol[-1]), e


def calibrate(rois: dict, frames: list[int]) -> Calib:
    flank = {
        v: M._straight(np.vstack([rois[v][f] for f in frames if f in rois[v]]))
        for v in ("Vane_D", "Vane_S")
    }
    a, b, _ = _parallel(flank)
    width = (a["Vane_S"] - a["Vane_D"]) / np.hypot(1, b)
    per = []
    for f in frames:
        q = [M._straight(rois[v][f]) for v in ("Vane_D", "Vane_S")]
        per.append((np.mean(q[1][:, 0] - b * q[1][:, 1]) - np.mean(q[0][:, 0] - b * q[0][:, 1])))
    return Calib(
        s=VANE_VISIBLE_MM / width,
        tilt=float(np.arctan(b)),
        a=a,
        width_px=float(width),
        width_frame_px=np.array(per) / np.hypot(1, b),
        flank=flank,
    )


def _undistort(p, cx, cy, k):
    d = p - (cx, cy)
    return (cx, cy) + d * (1 + k * 1e-8 * (d**2).sum(1, keepdims=True))


def distortion_check(rois: dict, frames: list[int], cal: Calib, centre_free: bool) -> dict:
    """Radial model fitted so the two flanks are straight and parallel; what it does to the
    vane-width scale, the groove stroke and the groove radius."""

    def resid(q):
        cx, cy, k = (q[0], q[1], q[2]) if centre_free else (640.0, 512.0, q[0])
        rest = q[3:] if centre_free else q[1:]
        out = []
        for v, a in zip(("Vane_D", "Vane_S"), rest[:2], strict=True):
            u = _undistort(cal.flank[v], cx, cy, k)
            out.append(u[:, 0] - (a + rest[2] * u[:, 1]))
        return np.concatenate(out)

    q0 = [640.0, 512.0, 0.0] if centre_free else [0.0]
    q0 += [cal.a["Vane_D"], cal.a["Vane_S"], np.tan(cal.tilt)]
    q = least_squares(resid, q0, loss="soft_l1", f_scale=2.0).x
    cx, cy, k = (q[0], q[1], q[2]) if centre_free else (640.0, 512.0, q[0])
    a_d, a_s, b = q[-3:]
    width = (a_s - a_d) / np.hypot(1, b)
    s = VANE_VISIBLE_MM / width
    gc, rad = zip(
        *(M._circle(_undistort(rois["R_curve"][f], cx, cy, k)) for f in frames), strict=True
    )
    t = np.array([b, 1.0]) / np.hypot(b, 1.0)
    stroke = float(np.ptp(np.array(gc) @ t)) * s
    return {
        "centre": (float(cx), float(cy)),
        "k": float(k),
        "rms_px": float(np.std(resid(q))),
        "scale_um": s * 1e3,
        "stroke_mm": stroke,
        "groove_R_mm": float(np.median(rad)) * s,
    }


def stroke_check(rois: dict, frames: list[int], cal: Calib) -> dict:
    gc, rad = zip(*(M._circle(rois["R_curve"][f]) for f in frames), strict=True)
    t = np.array([np.tan(cal.tilt), 1.0]) / np.hypot(np.tan(cal.tilt), 1.0)
    stroke_px = float(np.ptp(np.array(gc) @ t))
    return {
        "stroke_px": stroke_px,
        "stroke_mm": stroke_px * cal.s,
        "scale_stroke_um": STROKE_MM / stroke_px * 1e3,
        "groove_R_mm": float(np.median(rad)) * cal.s,
        "groove_R_frame_mm": np.array(rad) * cal.s,
    }


# --- bush-local frames and the pooled mean shape ----------------------------------------------


def _rot(p, ang):
    c, s = np.cos(ang), np.sin(ang)
    return p @ np.array([[c, s], [-s, c]])


@dataclass
class Bush:
    key: str
    flat: list  # per frame, local (u, v) mm: u normal to the flat (to the arc side), v along
    arc: list
    centre: np.ndarray  # pooled arc centre (local)
    radius: float
    flat_mean: tuple  # (v grid, u mean)
    arc_mean: tuple  # (phi grid, r mean)
    pose: np.ndarray  # per frame (angle, du, dv) applied after the initial frame
    world_centre: np.ndarray  # per frame, arc centre in levelled mm (for position effects)


def _initial(flat_w, arc_w, arc_side_sign):
    """Local frame of one frame's points: v along the flat (y up), u to the arc side."""

    m = flat_w.mean(0)
    _, _, vt = np.linalg.svd(flat_w - m)
    t = vt[0] if vt[0][1] > 0 else -vt[0]
    n = np.array([t[1], -t[0]])
    c, _ = M._circle(arc_w)
    if (arc_w.mean(0) - m) @ n < 0:  # u from the flat into the bush (to the arc)
        n = -n
    o = m + ((c - m) @ t) * t
    to = lambda w: np.c_[(w - o) @ n, (w - o) @ t]  # noqa: E731
    return to, c, n, t, o


def _phi(p, c):
    """Angle (rad) of bush-local points about the arc centre c: 0 along +u (the arc lies on the
    far side of the flat from its centre), positive toward +v; no wrap over the visible arc."""

    return np.arctan2(p[:, 1] - c[1], p[:, 0] - c[0])


def _about(p, c, ref):
    """Angle (rad) of world points about c, measured from the direction ``ref``, y-up positive."""

    d = p - c
    r = np.asarray(ref, float) / np.hypot(*ref)
    return np.arctan2(r[0] * d[:, 1] - r[1] * d[:, 0], d @ r)


def _bin_mean(x, y, edges):
    idx = np.digitize(x, edges) - 1
    cen, val = [], []
    for i in range(len(edges) - 1):
        sel = idx == i
        if sel.sum() >= 5:
            cen.append(0.5 * (edges[i] + edges[i + 1]))
            val.append(np.median(y[sel]))
    return np.array(cen), np.array(val)


def _smooth(x, y, deg=4):
    """Smooth mean profile: a low-order polynomial through the bin medians."""

    c = np.polyfit(x, y, min(deg, max(1, len(x) - 2)))
    return lambda q: np.polyval(c, q)


def bush_shape(rois, frames, cal: Calib, key: str, iters: int = 4) -> Bush:
    tag = SIDES[key][0]
    flat0, arc0, wc = [], [], []
    for f in frames:
        fw, aw = cal.level(rois[f"{tag}_flat"][f]), cal.level(rois[f"{tag}_arc"][f])
        to, c, *_ = _initial(fw, aw, 1)
        flat0.append(to(fw))
        arc0.append(to(aw))
        wc.append(c)
    pose = np.zeros((len(frames), 3))

    def apply(p, q):
        return _rot(p, q[0]) + q[1:]

    for _ in range(iters):
        fl = [apply(p, q) for p, q in zip(flat0, pose, strict=True)]
        ar = [apply(p, q) for p, q in zip(arc0, pose, strict=True)]
        allf, alla = np.vstack(fl), np.vstack(ar)
        c, rad = M._circle(alla)
        vg = np.arange(allf[:, 1].min(), allf[:, 1].max() + 0.25, 0.25)
        fx, fy = _bin_mean(allf[:, 1], allf[:, 0], vg)
        fmean = _smooth(fx, fy, 4)
        phi = _phi(alla, c)
        pg = np.radians(np.arange(np.degrees(phi.min()), np.degrees(phi.max()) + 2.0, 2.0))
        ax_, ay_ = _bin_mean(phi, np.hypot(*(alla - c).T), pg)
        amean = _smooth(ax_, ay_, 4)
        # mean shape anchored: u = 0 at the flat mean, v = 0 at the arc centre
        for k in range(len(frames)):

            def r(q, k=k):
                pf, pa = apply(flat0[k], q), apply(arc0[k], q)
                ra = np.hypot(*(pa - c).T) - amean(_phi(pa, c))
                return np.r_[pf[:, 0] - fmean(pf[:, 1]), ra]

            pose[k] = least_squares(r, pose[k], loss="soft_l1", f_scale=0.03).x
        pose[:, 1:] -= pose[:, 1:].mean(0)  # no net drift of the mean shape
        pose[:, 0] -= pose[:, 0].mean()
    fl = [apply(p, q) for p, q in zip(flat0, pose, strict=True)]
    ar = [apply(p, q) for p, q in zip(arc0, pose, strict=True)]
    allf, alla = np.vstack(fl), np.vstack(ar)
    c, rad = M._circle(alla)
    vg = np.arange(allf[:, 1].min(), allf[:, 1].max() + 0.25, 0.25)
    fx, fy = _bin_mean(allf[:, 1], allf[:, 0], vg)
    phi = _phi(alla, c)
    pg = np.radians(np.arange(np.degrees(phi.min()), np.degrees(phi.max()) + 2.0, 2.0))
    ax_, ay_ = _bin_mean(phi, np.hypot(*(alla - c).T), pg)
    return Bush(key, fl, ar, c, rad, (fx, fy), (ax_, ay_), pose, np.array(wc))


def deviations(b: Bush) -> dict:
    """Per frame: normal deviation of every point from the mean shape, the area between the
    frame's contour and the mean (|d| integrated along the contour) and its length."""

    fmean = _smooth(*b.flat_mean, 4)
    amean = _smooth(*b.arc_mean, 4)
    out = {"flat": [], "arc": []}
    for pf, pa in zip(b.flat, b.arc, strict=True):
        o = np.argsort(pf[:, 1])
        v, d = pf[o, 1], pf[o, 0] - fmean(pf[o, 1])
        out["flat"].append((v, d))
        phi = _phi(pa, b.centre)
        o = np.argsort(phi)
        s = phi[o] * b.radius
        d = np.hypot(*(pa[o] - b.centre).T) - amean(phi[o])
        out["arc"].append((s, d))
    stats = {}
    for face, rows in out.items():
        area = np.array([np.trapezoid(np.abs(d), s) for s, d in rows])
        length = np.array([np.ptp(s) for s, _ in rows])
        rms = np.array([np.sqrt(np.mean(d**2)) for _, d in rows])
        stats[face] = {"area_mm2": area, "length_mm": length, "rms_um": rms * 1e3}
    return {"profiles": out, "stats": stats}


def vane_floor(rois, frames, cal: Calib) -> dict:
    """The fixed vane: each frame's straight flank points against the pooled flank line."""

    out = {}
    for v in ("Vane_D", "Vane_S"):
        pool = cal.level(cal.flank[v])
        c = np.polyfit(pool[:, 1], pool[:, 0], 2)
        area, rms, length = [], [], []
        for f in frames:
            p = cal.level(M._straight(rois[v][f]))
            o = np.argsort(p[:, 1])
            d = p[o, 0] - np.polyval(c, p[o, 1])
            area.append(np.trapezoid(np.abs(d), p[o, 1]))
            length.append(np.ptp(p[:, 1]))
            rms.append(np.sqrt(np.mean(d**2)) * 1e3)
        out[v] = {
            "area_mm2": np.array(area),
            "length_mm": np.array(length),
            "rms_um": np.array(rms),
            "poly": c,
        }
    return out


def groove_floor(rois, frames, cal: Calib) -> dict:
    """The groove circle: each frame's points against a circle of the pooled radius about the
    frame's own centre (translation = the rigid motion of a circle)."""

    w = [cal.level(rois["R_curve"][f]) for f in frames]
    rad = np.median([M._circle(p)[1] for p in w])
    area, rms, length = [], [], []
    for p in w:
        c = least_squares(
            lambda c, p=p: np.hypot(*(p - c).T) - rad, p.mean(0) * 0 + M._circle(p)[0]
        ).x
        phi = np.arctan2(p[:, 1] - c[1], p[:, 0] - c[0])
        d = np.hypot(*(p - c).T) - rad
        tot, ln = 0.0, 0.0
        for side in (phi > np.pi / 2) | (phi < -np.pi / 2), (np.abs(phi) <= np.pi / 2):
            if side.sum() < 3:
                continue
            o = np.argsort(np.unwrap(phi[side]))
            s = np.unwrap(phi[side])[o] * rad
            tot += np.trapezoid(np.abs(d[side][o]), s)
            ln += np.ptp(s)
        area.append(tot)
        length.append(ln)
        rms.append(np.sqrt(np.mean(d**2)) * 1e3)
    return {
        "area_mm2": np.array(area),
        "length_mm": np.array(length),
        "rms_um": np.array(rms),
        "radius_mm": float(rad),
    }


# --- 3. shape and dimensions ------------------------------------------------------------------


def groove_sides(rois, frames, cal: Calib) -> dict:
    """Groove radius from the blue points: per frame (one circle through both sides), and per
    side (suction / discharge arc) from the pooled points after moving each frame's circle centre
    to the origin -- each side then gets its own free circle."""

    mid = np.mean([cal.level(cal.flank[v])[:, 0].mean() for v in ("Vane_D", "Vane_S")])
    per, pooled = [], {"BS": [], "BD": []}
    for f in frames:
        g = cal.level(rois["R_curve"][f])
        c, r = M._circle(g)
        per.append(r)
        for key, sgn in (("BS", 1.0), ("BD", -1.0)):
            pooled[key].append(g[(g[:, 0] - mid) * sgn > 0] - c)
    side = {}
    for key, pts in pooled.items():
        p = np.vstack(pts)
        c, r = M._circle(p)
        side[key] = {
            "R": float(r),
            "rms_um": float(np.std(np.hypot(*(p - c).T) - r) * 1e3),
            "centre": (float(c[0]), float(c[1])),
            "phi_deg": float(
                np.ptp(np.degrees(np.arctan2(p[:, 1], p[:, 0] * (1 if key == "BS" else -1))))
            ),
        }
    per = np.array(per)
    return {"R_frame_median": float(np.median(per)), "R_frame_sd": float(per.std()), "side": side}


def shape_numbers(b: Bush, rois, frames, cal: Calib) -> dict:
    allf, alla = np.vstack(b.flat), np.vstack(b.arc)
    v, u = allf[:, 1], allf[:, 0]
    c2 = np.polyfit(v, u, 2)
    half = 0.5 * np.ptp(v)
    sag = c2[0] * half**2  # + : flat bulges toward the arc side (into the bush), - : to the vane
    line = np.polyfit(v, u, 1)
    dev = u - np.polyval(line, v)
    # vs the adjacent vane flank over the same image rows, per frame (shared imaging errors)
    tag, vane, _ = SIDES[b.key]
    rel_sag, raw_sag, vane_sag, row_c = [], [], [], []
    vp = cal.level(cal.flank[vane])
    for f in frames:
        p = cal.level(rois[f"{tag}_flat"][f])
        lo, hi = p[:, 1].min(), p[:, 1].max()
        q = vp[(vp[:, 1] >= lo) & (vp[:, 1] <= hi)]
        h = 0.5 * (hi - lo)
        cb = np.polyfit(p[:, 1], p[:, 0], 2)[0] * h**2
        cv = np.polyfit(q[:, 1], q[:, 0], 2)[0] * h**2 if len(q) > 10 else np.nan
        raw_sag.append(cb)
        vane_sag.append(cv)
        rel_sag.append(cb - cv)
        row_c.append(0.5 * (lo + hi))
    sgn = 1.0 if b.key == "BS" else -1.0  # world x -> toward the vane positive
    # arc: free circle, halves
    phi = _phi(alla, b.centre)
    up, dn = alla[phi > 0], alla[phi <= 0]
    halves = {k: M._circle(p) for k, p in (("up", up), ("down", dn)) if len(p) > 20}
    per_r = np.array([M._circle(p)[1] for p in b.arc if len(p) >= 6])
    d_flat = float(np.polyval(line, b.centre[1]) - b.centre[0])  # centre (u < 0) to the flat
    # flat straight extent: flat points within 2 px of the line
    straight = v[np.abs(dev) < 2 * cal.s]
    # corners: intersection of the flat line and the arc circle
    chord = 2 * np.sqrt(max(b.radius**2 - d_flat**2, 0.0))
    return {
        "R": float(b.radius),
        "R_frame": per_r,
        "R_halves": {k: float(v_[1]) for k, v_ in halves.items()},
        "phi_deg": (float(np.degrees(phi.min())), float(np.degrees(phi.max()))),
        "d_flat": d_flat,
        "thickness": float(b.radius - d_flat),
        "chord": float(chord),
        "flat_extent": (float(straight.min()), float(straight.max())),
        "flat_rms_um": float(np.std(dev) * 1e3),
        "sagitta_um": float(sag * 1e3),
        "flat_span": float(np.ptp(v)),
        "sag_frame_um": {
            "bush": np.array(raw_sag) * 1e3 * sgn,
            "vane": np.array(vane_sag) * 1e3 * sgn,
            "rel": np.array(rel_sag) * 1e3 * sgn,
            "row_mm": np.array(row_c),
        },
    }


# --- 4. clearances straight from the contours -------------------------------------------------


def _normals(p: np.ndarray) -> np.ndarray:
    t = np.gradient(p, axis=0)
    t /= np.linalg.norm(t, axis=1, keepdims=True)
    return np.c_[t[:, 1], -t[:, 0]]


def _offset(p, toward):
    """p (ordered) moved CHAMFER_MM along its normal, the side given by the point ``toward``
    (or a callable giving the wanted direction per point)."""

    n = _normals(p)
    want = toward(p) if callable(toward) else (np.asarray(toward) - p)
    n *= np.sign(np.sum(n * want, axis=1))[:, None]
    return p + CHAMFER_MM * n, n


def _to_polyline(q, line, nline):
    """Signed distance of points q to an ordered polyline (positive along ``nline``) and
    whether the nearest foot lies inside the polyline's span (not past either end)."""

    a, b = line[:-1], line[1:]
    ab = b - a
    t = np.clip(np.einsum("qij,ij->qi", q[:, None] - a[None], ab) / (ab**2).sum(1), 0, 1)
    foot = a[None] + t[..., None] * ab[None]
    d = np.linalg.norm(q[:, None] - foot, axis=2)
    i = np.argmin(d, axis=1)
    k = np.arange(len(q))
    ti = t[k, i]
    nn = nline[i] * (1 - ti)[:, None] + nline[i + 1] * ti[:, None]
    sign = np.sign(np.sum((q - foot[k, i]) * nn, axis=1))
    inside = ~(((i == 0) & (ti <= 0)) | ((i == len(ab) - 1) & (ti >= 1)))
    return d[k, i] * sign, inside


def contour_gaps(rois, frames, cal: Calib) -> dict:
    """Per frame, per film: the gap profile between the C0.1-offset contours and its minimum."""

    vane_x = {v: np.polyfit(*cal.level(cal.flank[v])[:, ::-1].T, 2) for v in ("Vane_D", "Vane_S")}
    mid = 0.5 * (
        np.polyval(vane_x["Vane_D"], 0.0) + np.polyval(vane_x["Vane_S"], 0.0)
    )  # vane centre x
    out = {k: [] for k in ("in_curved", "in_flat", "out_curved", "out_flat")}
    for f in frames:
        g = cal.level(rois["R_curve"][f])
        gc, _ = M._circle(g)
        for key in ("BS", "BD"):
            tag, vane, _ = SIDES[key]
            side = "in" if key == "BS" else "out"
            # flat face vs the vane flank
            p = cal.level(rois[f"{tag}_flat"][f])
            p = p[np.argsort(p[:, 1])]
            yv = np.linspace(p[:, 1].min() - 1, p[:, 1].max() + 1, 200)
            vl = np.c_[np.polyval(vane_x[vane], yv), yv]
            pb, _ = _offset(p, lambda q: np.c_[mid - q[:, 0], 0 * q[:, 0]])  # out of the bush
            xb = p[:, 0].mean()
            vo, nv = _offset(vl, lambda q, xb=xb: np.c_[xb - q[:, 0], 0 * q[:, 0]])  # out of vane
            # nv points from the vane to the bush: the gap is positive on that side
            d, ins = _to_polyline(pb, vo, nv)
            vis, _ = _to_polyline(p, vl, nv)
            out[f"{side}_flat"].append({"s": p[:, 1], "h": d * 1e3, "band": vis * 1e3, "ok": ins})
            # arc vs the groove: groove points on this bush's side, ordered by angle
            a = cal.level(rois[f"{tag}_arc"][f])
            ac, _ = M._circle(a)
            out_dir = (1.0, 0.0) if key == "BS" else (-1.0, 0.0)  # from the groove centre
            on = (g[:, 0] - mid) * out_dir[0] > 0
            gs = g[on]
            gs = gs[np.argsort(_about(gs, gc, out_dir))]
            go, ng = _offset(gs, lambda q: gc - q)  # into the groove hole
            a = a[np.argsort(_about(a, ac, out_dir))]
            ao, _ = _offset(a, lambda q, c=ac: q - c)  # out of the bush
            d, ins = _to_polyline(ao, go, ng)
            vis, _ = _to_polyline(a, gs, ng)
            phi = np.degrees(_about(a, gc, out_dir))
            out[f"{side}_curved"].append({"s": phi, "h": d * 1e3, "band": vis * 1e3, "ok": ins})
    summ = {}
    for k, rows in out.items():
        hmin = np.array([np.min(r["h"][r["ok"]]) if r["ok"].any() else np.nan for r in rows])
        bmin = np.array([np.min(r["band"][r["ok"]]) if r["ok"].any() else np.nan for r in rows])
        hmed = np.array([np.median(r["h"][r["ok"]]) if r["ok"].any() else np.nan for r in rows])
        summ[k] = {"h_min": hmin, "band_min": bmin, "h_median": hmed}
    return {"profiles": out, "summary": summ}


def load(case_results: Path):
    bmp = case_results.parents[2] / "bmp_input" / case_results.parent.name / case_results.name
    if not bmp.exists():  # input folders renamed: the folder of the same name holding a RoiSet
        hits = [
            z.parent
            for z in (case_results.parents[2] / "bmp_input").rglob("RoiSet*.zip")
            if z.parent.name == case_results.name
        ]
        if not hits:
            raise SystemExit(f"no input folder with a RoiSet for {case_results}")
        bmp = hits[0]
    rois = M.read_roiset(next(bmp.glob("RoiSet*.zip")))
    frames = sorted(rois["R_curve"])
    return bmp, rois, frames


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    _, rois, frames = load(case)
    cal = calibrate(rois, frames)
    print(
        f"vane visible width {cal.width_px:.2f} px -> {cal.s * 1e3:.4f} um/px, tilt "
        f"{np.degrees(cal.tilt):+.3f} deg, per-frame width SD {cal.width_frame_px.std():.2f} px"
    )
    print(
        "stroke",
        {k: v for k, v in stroke_check(rois, frames, cal).items() if k != "groove_R_frame_mm"},
    )
    for free in (False, True):
        print("distortion", free, distortion_check(rois, frames, cal, free))
    vf, gf = vane_floor(rois, frames, cal), groove_floor(rois, frames, cal)
    for v, d in vf.items():
        print(
            v,
            "rms",
            np.median(d["rms_um"]),
            "area/len um",
            np.median(d["area_mm2"] / d["length_mm"]) * 1e3,
        )
    print(
        "groove rms",
        np.median(gf["rms_um"]),
        "area/len",
        np.median(gf["area_mm2"] / gf["length_mm"]) * 1e3,
    )
    for key in ("BS", "BD"):
        b = bush_shape(rois, frames, cal, key)
        dv = deviations(b)
        for face, st in dv["stats"].items():
            print(
                key,
                face,
                "rms med",
                np.median(st["rms_um"]),
                "area med mm2",
                np.median(st["area_mm2"]),
                "area/len um",
                np.median(st["area_mm2"] / st["length_mm"]) * 1e3,
                "len",
                np.median(st["length_mm"]),
            )
        sn = shape_numbers(b, rois, frames, cal)
        print(key, {k: v for k, v in sn.items() if k not in ("R_frame", "sag_frame_um")})
        print("  R frame med/sd", np.median(sn["R_frame"]), sn["R_frame"].std())
        sf = sn["sag_frame_um"]
        print(
            "  sag bush/vane/rel med",
            np.nanmedian(sf["bush"]),
            np.nanmedian(sf["vane"]),
            np.nanmedian(sf["rel"]),
            "sd rel",
            np.nanstd(sf["rel"]),
            "corr rel~row",
            np.corrcoef(sf["row_mm"], sf["rel"])[0, 1],
        )
    cg = contour_gaps(rois, frames, cal)
    for k, s in cg["summary"].items():
        print(
            k,
            "h_min med",
            np.nanmedian(s["h_min"]),
            "range",
            np.nanmin(s["h_min"]),
            np.nanmax(s["h_min"]),
            "band_min med",
            np.nanmedian(s["band_min"]),
            "h_median med",
            np.nanmedian(s["h_median"]),
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
