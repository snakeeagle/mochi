"""Bush clearances over one revolution under two edge readings, side by side, as a lab deck.

    python scripts/make_chamfer_gap_deck.py [case results folder] [frames]

(default: field_kit/results/Pressure condition 2/2700 RPM, 44 frames).

The kit's edge chain (bench/pipeline/edges.py, CAD outlines, crank mode "nominal", drawing chamfer
C0.1 on every body) places the outlines on the first ``frames`` (44 = one revolution) frames of
the case. On every frame the observable chamfered boundary of each body is found along the CAD
outline's normals with the kit's q = 0.3 dark-gap onset (edges._onset; blue). Two contour sets
(red) give the clearances, side by side:

* CAD fit: the CAD outlines at the fitted poses (fitted inset by C0.1) -- smooth clearance curves
  that can go negative where the real part differs from the drawing;
* normal: the observed boundary itself moved 0.1 mm out along its normal, point by point --
  ragged (edge noise, gaps where no edge is found) but following the real part.

Crank angle from the roller hole: the groove centre O_h slides along the vane,
y_h(theta) = e cos(theta) + sqrt(l_g^2 - e^2 sin^2 theta), so with the measured height
normalised by its own stroke (mid = l_g, half stroke = e; no image scale involved)
cos(theta) = (Y^2 + e^2 - l_g^2) / (2 Y e), theta in [0, 180] deg while O_h moves down and
[180, 360] while it moves up. The rotor DOF are then re-expressed at that angle (the measured
groove centre is kept; e_c = measured - prescribed, rotor attitude the prescribed one).

Writes ``<case>/chamfer_gap_<frames>f_edges_C0.1`` (figures PNG + Tecplot .dat, GIFs; runs.txt)
and the deck ``<case>/<condition>_<rpm>rpm_간극_모따기비교.pptx`` on the lab template.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

from make_contour_check_deck import BLUE, RED, _canvas, contours  # noqa: E402
from make_visualisation_deck import (  # noqa: E402
    TEMPLATE,
    WHITE,
    caption,
    case_bmp,
    fill,
    picture,
    table,
    text_box,
    title,
)
from pptx import Presentation  # noqa: E402
from pptx.enum.text import PP_ALIGN  # noqa: E402
from pptx.util import Inches  # noqa: E402

from bench import field as F  # noqa: E402
from bench import runs as R  # noqa: E402
from bench import truth as T  # noqa: E402
from bench.pipeline import edges as E  # noqa: E402
from bench.pipeline import gap as G  # noqa: E402

KIT = ROOT / "field_kit"
INSET_KEY = {"vane": "vane", "groove": "groove", "BS": "suction_bush", "BD": "discharge_bush"}
E_MM = T.GEOMETRY.eccentricity_m * 1e3
LG_MM = T.GEOMETRY.cutout_offset_m * 1e3
GIF_MS = 150
COND_KO = {"Pressure condition 2": "제품압력"}  # deck names as the earlier decks
FILMS = {  # film: (title, x label)
    "in_curved": ("흡입 부시 곡면", r"$\beta_\mathrm{bush}$ (°)"),
    "in_flat": ("흡입 부시 평면", r"$s$ (mm)"),
    "out_curved": ("토출 부시 곡면", r"$\beta_\mathrm{bush}$ (°)"),
    "out_flat": ("토출 부시 평면", r"$s$ (mm)"),
}
COLS = {"cad": ("도면 형상 맞춤 (C0.1)", "#c0392b"), "normal": ("관찰 경계 + 0.1 mm", "#c0392b")}
SEL: dict = {}  # contour point selections (bush arc / flat, vane flanks), set in main()


def _plt():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Arial", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    return plt


# --- tracking and crank angle -----------------------------------------------------------------


def track(case: Path, frames: int):
    bmp = case_bmp(case)
    s = F.load_settings(KIT / "settings.json", bmp)
    s["max_frames"] = frames
    s["shape_file"] = None  # CAD outlines
    s["crank_mode"] = "nominal"
    rpm = F.rpm_of(bmp)
    files = F.frame_files(bmp, s)
    images = [F.read_frame(p, s) for p in files]
    print(f"{len(files)} frames, tracking ...", flush=True)
    cam, seed, _, vane = F.vane_registration(images, s, rpm, nominal=True)
    ins = {**E.DEFAULT_INSET_MM, **(s.get("edge_inset_mm") or {})}
    er = E.run(images, cam, vane.tilt_deg, (vane.left_px, vane.right_px), seed, ins, nominal=True)
    return s, rpm, files, images, er, ins, vane


def _peak(y: np.ndarray, k: int) -> float:
    """Vertex of the parabola through samples k-1, k, k+1 (the extreme between frames)."""

    if k <= 0 or k >= len(y) - 1:
        return float(y[k])
    a, b, c = y[k - 1], y[k], y[k + 1]
    den = a - 2 * b + c
    return float(b - 0.125 * (a - c) ** 2 / den) if den else float(b)


def roller_hole_angle(er) -> dict:
    """Crank angle per frame from the groove-centre height (module docstring)."""

    og = np.array([T.groove_centre_mm(float(t), d) for t, d in zip(er.theta, er.dof, strict=True)])
    y = og[:, 1]
    ymax, ymin = _peak(y, int(np.argmax(y))), _peak(y, int(np.argmin(y)))
    mid, half = 0.5 * (ymax + ymin), 0.5 * (ymax - ymin)
    yn = np.clip((y - mid) / half, -1.0, 1.0)
    big_y = LG_MM + E_MM * yn
    c = np.clip((big_y**2 + E_MM**2 - LG_MM**2) / (2 * big_y * E_MM), -1.0, 1.0)
    a = np.arccos(c)
    down = np.gradient(y) < 0
    theta = np.where(down, a, 2 * np.pi - a)
    dof = er.dof.copy()
    for k, t in enumerate(theta):
        dof[k, :3] = 0.0
        dof[k, :2] = og[k] - T.groove_centre_mm(float(t), dof[k])
    return {
        "theta": theta,
        "dof": dof,
        "og": og,
        "yn": yn,
        "stroke_mm": ymax - ymin,
        "nominal": np.asarray(er.theta),
    }


# --- figures ----------------------------------------------------------------------------------


def q_figure(out: Path, images, vane, er) -> dict:
    """One 9-row block of the left vane flank on the first frame: the dark-gap onset q = 0.3."""

    plt = _plt()
    img = images[0].astype(float)
    h, w = img.shape
    mid = 0.5 * (h - 1)
    slope = -np.tan(np.radians(vane.tilt_deg))
    rows = np.arange(int(mid) - 4, int(mid) + 5)
    t = np.arange(-E.VANE_HALF_PX, E.VANE_HALF_PX + 1e-9, 0.25)
    g = vane.left_px + slope * (rows.mean() - mid) + E.VANE_GUIDE_PX
    p = np.mean([np.interp(g + t, np.arange(w), img[r]) for r in rows], axis=0)
    e = E._onset(t, p)
    dark = np.percentile(p[(t <= -1) & (t >= -8)], 20)
    face = np.median(p[t >= 9])
    lev = dark + E.VANE_Q * (face - dark)
    sc = er.cam.scale_mm * 1e3
    fig, ax = plt.subplots(figsize=(4.8, 3.0))
    ax.plot(t, p, color="#333333", lw=1.4)
    for v, ls in ((dark, ":"), (face, ":"), (lev, "--")):
        ax.axhline(v, color="#1f6fb4" if v == lev else "#888888", lw=0.9, ls=ls)
    ax.axvline(e, color="#c0392b", lw=1.0)
    ax.plot([e], [lev], "o", color="#c0392b", ms=5)
    ax.set_xlabel("안내선에서의 거리, + 베인 쪽 (px)")
    ax.set_ylabel("밝기 (grey)")
    ax.set_xlim(t[0], t[-1])
    fig.tight_layout()
    fig.savefig(out / "q03_profile.png", dpi=200)
    plt.close(fig)
    F._write_table(
        out / "q03_profile",
        f"Frame 1, left vane flank, rows {rows[0]}-{rows[-1]} averaged: brightness across the "
        f"flank (u > 0 into the vane, px from the guide 6 px beside the dark line); dark "
        f"{dark:.1f}, face {face:.1f}, q = 0.3 level {lev:.1f}, onset u = {e:.2f} px; scale "
        f"{sc:.3f} um/px",
        ["u_px", "grey"],
        [[float(a), float(b)] for a, b in zip(t, p, strict=True)],
    )
    return {"dark": dark, "face": face, "lev": lev, "onset": e, "scale": sc}


def crank_figures(out: Path, ca: dict) -> dict:
    plt = _plt()
    k = np.arange(1, len(ca["theta"]) + 1)
    th = np.degrees(ca["theta"])
    thu = np.degrees(np.unwrap(ca["theta"]))
    # constant speed through the same first angle and the same mean step (the kit's nominal
    # angle starts at 0 instead: frame 1 is not dead centre)
    nomu = thu[0] + (k - 1) * (thu[-1] - thu[0]) / (len(k) - 1)
    fig, ax = plt.subplots(figsize=(4.8, 3.0))
    ax.plot(k, ca["yn"], "o-", ms=3, color="#333333", lw=1.0)
    ax.set_xlabel("프레임")
    ax.set_ylabel(r"$(y_h - y_\mathrm{mid})\,/\,(\mathrm{stroke}/2)$")
    ax.set_ylim(-1.1, 1.1)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out / "groove_height.png", dpi=200)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(4.8, 3.0))
    ax.plot(k, thu, "o-", ms=3, color="#c0392b", lw=1.0, label="롤러 홀")
    ax.plot(k, nomu, "--", color="#555555", lw=1.0, label="등속 (같은 평균 속도)")
    ax.set_xlabel("프레임")
    ax.set_ylabel(r"$\theta$ (°)")
    ax.grid(alpha=0.3)
    ax.legend(loc="upper left", frameon=False, fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "crank_angle.png", dpi=200)
    plt.close(fig)
    step = np.diff(thu)
    F._write_table(
        out / "crank_angle",
        "Crank angle per frame from the roller hole (groove-centre height normalised by its "
        f"stroke, e = {E_MM:.3f} mm, l_g = {LG_MM:.3f} mm) and the constant-speed nominal angle; "
        f"measured groove stroke {ca['stroke_mm']:.4f} mm at the vane scale",
        ["frame", "theta_roller_deg", "theta_roller_unwrapped_deg", "theta_nominal_deg", "y_norm"],
        [
            [int(a), float(b), float(c), float(d), float(e)]
            for a, b, c, d, e in zip(k, th, thu, nomu, ca["yn"], strict=True)
        ],
    )
    return {
        "step_mean": float(step.mean()),
        "step_min": float(step.min()),
        "step_max": float(step.max()),
        "first": float(th[0]),
        "dev": float(np.max(np.abs(thu - nomu))),
    }


# --- observed boundary and the two contour sets ----------------------------------------------

OBS_HALF = 4  # contour points averaged either side (9 x 0.03 mm ~ the vane's 9-row blocks)
OBS_MAX_PX = 6.0  # an onset further than this from the inset CAD outline is not this edge
OBS_MIN_GREY = 8.0  # face - dark below this: no edge


def selections(er) -> dict:
    """Indices of the bush arc / flat points and the vane flank points on contours()."""

    cs = contours(er, 0)
    d = er.dof[0]
    sel = {}
    for key, ix, side in (("BS", 3, 1.0), ("BD", 6, -1.0)):
        body = T.Pose(d[ix + 2], d[ix], d[ix + 1]).to_body(cs[key][0])
        r = np.hypot(*body.T)
        sel[key] = {
            "arc": np.abs(r - T.PIECE.piece_outer_radius_m * 1e3) < 0.02,
            "flat": np.abs(body[:, 0] - side * T.PIECE.flat_offset_m * 1e3) < 0.02,
        }
    v = cs["vane"][0]
    half = E.VANE_MM / 2
    sel["vane"] = {"in": np.abs(v[:, 0] - half) < 0.02, "out": np.abs(v[:, 0] + half) < 0.02}
    return sel


def observe(er, img: np.ndarray, k: int, ins: dict) -> dict:
    """Per body: CAD true contour p, inward normal n, visibility, and the q = 0.3 offset e (mm,
    + into the body) of the image edge from the inset CAD outline p + inset n (profiles along
    n, averaged over 2 OBS_HALF + 1 neighbouring points). Observed boundary = p + (inset + e) n;
    that boundary moved 0.1 mm out along its normal = p + e n (insets are 0.1 mm)."""

    from scipy.ndimage import map_coordinates, uniform_filter1d

    cam = er.cams[k]
    sc = cam.scale_mm
    t = np.arange(-E.VANE_HALF_PX, E.VANE_HALF_PX + 1e-9, 0.25)
    gap = (t <= -1) & (t >= -8)
    face = t >= 9
    im = img.astype(float)
    out = {}
    for b, (p, n, vis) in contours(er, k).items():
        guide = cam.to_pixel(p + ins[INSET_KEY[b]] * n)
        npx = np.c_[n[:, 0], -n[:, 1]]  # world y up, image rows down
        q = guide[:, None, :] + t[None, :, None] * npx[:, None, :]
        prof = map_coordinates(im, [q[..., 1].ravel(), q[..., 0].ravel()], order=1)
        prof = uniform_filter1d(prof.reshape(len(p), -1), 2 * OBS_HALF + 1, axis=0, mode="nearest")
        e = np.full(len(p), np.nan)
        for i in np.flatnonzero(vis):
            pr = prof[i]
            if np.median(pr[face]) - np.percentile(pr[gap], 20) < OBS_MIN_GREY:
                continue
            u = E._onset(t, pr)
            if np.isfinite(u) and abs(u) <= OBS_MAX_PX:
                e[i] = u * sc
        out[b] = (p, n, vis, e)
    return out


def _runs(dr, pts_px, ok, col, close=False) -> None:
    """Polyline through consecutive valid points (breaks at gaps and jumps)."""

    run = []
    for i in list(range(len(pts_px))) + ([0] if close else []):
        if ok[i]:
            v = (float(pts_px[i, 0]), float(pts_px[i, 1]))
            if run and np.hypot(v[0] - run[-1][0], v[1] - run[-1][1]) > 6:
                if len(run) > 1:
                    dr.line(run, fill=col, width=1)
                run = []
            run.append(v)
            continue
        if len(run) > 1:
            dr.line(run, fill=col, width=1)
        run = []
    if len(run) > 1:
        dr.line(run, fill=col, width=1)


def contour_gifs(out: Path, imgs, er, obs: list, ins: dict) -> dict:
    """Full frame, half size; blue = observed q = 0.3 boundary on both; red = CAD outlines fitted
    with C0.1 (cad) or the observed boundary moved 0.1 mm out along its normal (normal)."""

    from PIL import ImageDraw

    h, w = imgs[0].shape
    box, scale = (0, 0, w, h), 0.5
    frames = {"cad": [], "normal": []}
    for k, img in enumerate(imgs):
        cam = er.cams[k]
        for kind, fr in frames.items():
            cv = _canvas(img, box, scale)
            dr = ImageDraw.Draw(cv)
            for b, (p, n, vis, e) in obs[k].items():
                found = np.isfinite(e)
                ez = np.nan_to_num(e)[:, None]
                _runs(dr, cam.to_pixel(p + (ins[INSET_KEY[b]] + ez) * n) * scale, found, BLUE)
                if kind == "cad":
                    _runs(dr, cam.to_pixel(p) * scale, vis, RED, close=b != "vane")
                else:
                    _runs(dr, cam.to_pixel(p + ez * n) * scale, found, RED)
            fr.append(cv)
    paths = {}
    for kind, fr in frames.items():
        paths[kind] = out / f"contour_{kind}.gif"
        fr[0].save(paths[kind], save_all=True, append_images=fr[1:], duration=GIF_MS, loop=0)
        fr[0].convert("RGB").save(out / f"contour_{kind}_frame001.png")
    return paths


def _interp_gap(x, y, xq, tol):
    """y at xq from scattered (x, y), NaN where the nearest sample is further than tol."""

    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 2:
        return np.full(len(xq), np.nan)
    o = np.argsort(x)
    x, y = x[o], y[o]
    v = np.interp(xq, x, y, left=np.nan, right=np.nan)
    j = np.clip(np.searchsorted(x, xq), 1, len(x) - 1)
    near = np.minimum(np.abs(xq - x[j - 1]), np.abs(xq - x[j]))
    v[~(near <= tol)] = np.nan
    return v


def film_profiles(theta: float, dof: np.ndarray, surf: dict, cad: dict, n: int = 121) -> dict:
    """Clearance along each film (um) between two point sets per body (world mm, NaN = none),
    on the coordinates of gap.profiles: curved -- beta_bush (deg, + mouth) over the rotor land
    and the piece face, radii about the measured groove centre; flat -- s = distance along the
    flat from the piece centre (mm, + mouth), wherever the vane flank faces it. ``cad``: the
    CAD contours, for the flat's s coordinate."""

    from mochi.common.geometry import prescribed_state
    from mochi.common.rigid_body import rotor_land_interval

    st = prescribed_state(T.GEOMETRY, theta)
    og = T.groove_centre_mm(theta, dof)
    gpt = surf["groove"]
    rg = np.hypot(*(gpt - og).T)
    ag = np.arctan2(gpt[:, 1] - og[1], gpt[:, 0] - og[0])
    tol = np.radians(0.6)
    out = {}
    for name, side, key, xi, centre in (("in", 1.0, "BS", 3, 0.0), ("out", -1.0, "BD", 6, np.pi)):
        pose = T.Pose(dof[xi + 2], dof[xi], dof[xi + 1])
        bp = surf[key]
        face_c = centre + dof[xi + 2]
        lo, hi = rotor_land_interval(st.rotor_orientation_rad + dof[2], side)
        b = np.linspace(max(lo, face_c - G.HALF_ARC), min(hi, face_c + G.HALF_ARC), n)
        rel_b = np.angle(np.exp(1j * (b - face_c)))
        rel_g = np.angle(np.exp(1j * (ag - face_c)))
        arc = bp[SEL[key]["arc"]]
        rel_a = np.angle(np.exp(1j * (np.arctan2(arc[:, 1] - og[1], arc[:, 0] - og[0]) - face_c)))
        ra = np.hypot(*(arc - og).T)
        h = 1e3 * (_interp_gap(rel_g, rg, rel_b, tol) - _interp_gap(rel_a, ra, rel_b, tol))
        out[f"{name}_curved"] = (np.degrees(side * rel_b), h)
        # flat: bush flat points against the vane flank of this side, at the same height
        vf = surf["vane"][SEL["vane"][name]]
        fx = bp[SEL[key]["flat"]]
        xv = _interp_gap(vf[:, 1], vf[:, 0], fx[:, 1], 0.1)
        hf = 1e3 * side * (fx[:, 0] - xv)
        # s from the CAD flat (a fixed grid: missing edges leave gaps in the curve), without
        # the 0.1 mm next to each end where the flat runs into the fillets
        s = pose.to_body(cad[key][SEL[key]["flat"]])[:, 1]
        keep = np.abs(s) <= np.abs(s).max() - 0.1
        o = np.argsort(s[keep])
        out[f"{name}_flat"] = (s[keep][o], hf[keep][o])
    return out


def gap_profiles(out: Path, ca: dict, obs: list) -> dict:
    """Both contour sets' film profiles per frame; one GIF per film and set + tables."""

    from PIL import Image

    plt = _plt()
    th = np.degrees(ca["theta"]) % 360.0
    prof = {"cad": [], "normal": []}
    for k, o in enumerate(obs):
        cad = {b: v[0] for b, v in o.items()}
        nrm = {b: v[0] + v[3][:, None] * v[1] for b, v in o.items()}  # NaN where no edge
        prof["cad"].append(film_profiles(float(ca["theta"][k]), ca["dof"][k], cad, cad))
        prof["normal"].append(film_profiles(float(ca["theta"][k]), ca["dof"][k], nrm, cad))
    res = {"gif": {}, "min": {}, "found": {}, "neg": {}}
    for film, (name, xlabel) in FILMS.items():
        coord = "beta_bush_deg" if film.endswith("curved") else "s_mm"
        rows = []
        for kind in COLS:
            for k, p in enumerate(prof[kind]):
                rows += [
                    [k + 1, float(th[k]), int(kind == "normal"), float(a), float(c)]
                    for a, c in zip(*p[film], strict=True)
                ]
        F._write_table(
            out / f"film_profile_{film}",
            f"{film}: clearance along the film per frame (um); method 0 = CAD outlines fitted with "
            "C0.1, 1 = observed q = 0.3 boundary moved 0.1 mm out along its normal (NaN: no edge); "
            "crank angle from the roller hole",
            ["frame", "theta_deg", "method", coord, "h_um"],
            rows,
        )
        xs = np.concatenate([p[film][0] for kind in COLS for p in prof[kind]])
        xmin, xmax = np.nanmin(xs), np.nanmax(xs)
        for kind, (lab, colour) in COLS.items():
            allh = np.concatenate([p[film][1] for p in prof[kind]])
            res["min"][film, kind] = np.array(
                [
                    np.nanmin(p[film][1]) if np.isfinite(p[film][1]).any() else np.nan
                    for p in prof[kind]
                ]
            )
            res["found"][film, kind] = float(np.isfinite(allh).mean())
            res["neg"][film, kind] = float(np.mean(allh[np.isfinite(allh)] < 0))
            lo, hi = np.nanpercentile(allh, [0.5, 99.5])
            pad = 0.08 * (hi - lo)
            ims = []
            for k, p in enumerate(prof[kind]):
                fig, ax = plt.subplots(figsize=(5.6, 2.45))
                ax.axhline(0.0, color="#000000", lw=0.6)
                ax.plot(*p[film], color=colour, lw=1.4 if kind == "cad" else 1.0)
                ax.set_xlim(xmin, xmax)
                ax.set_ylim(min(lo - pad, -5.0), max(hi + pad, 5.0))
                ax.set_xlabel(xlabel, fontsize=10)
                ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=10)
                ax.tick_params(labelsize=9)
                ax.set_title(f"{name}, {lab}    θ = {th[k]:5.1f}°  (프레임 {k + 1})", fontsize=9)
                ax.grid(alpha=0.3)
                fig.tight_layout()
                fig.canvas.draw()
                ims.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]))
                plt.close(fig)
            gif = out / f"gap_{film}_{kind}.gif"
            pal = [im.convert("P", palette=Image.ADAPTIVE, colors=64) for im in ims]
            pal[0].save(gif, save_all=True, append_images=pal[1:], duration=GIF_MS, loop=0)
            res["gif"][film, kind] = gif
    F._write_table(
        out / "min_gap",
        "Minimum clearance per frame (um): CAD outlines fitted with C0.1 (cad), and the observed "
        "q = 0.3 boundary moved 0.1 mm out along its normal (normal); crank angle from the roller "
        "hole",
        ["frame", "theta_deg", *(f"{f}_{kind}_um" for kind in COLS for f in FILMS)],
        [
            [k + 1, float(th[k])] + [float(res["min"][f, kind][k]) for kind in COLS for f in FILMS]
            for k in range(len(th))
        ],
    )
    return res


# --- deck -------------------------------------------------------------------------------------


def _note(sl, text: str):
    text_box(sl, 0.5, 6.66, 12.3, 0.45, [text], size=14, bullet=False).name = "Summary"


def _cap(sl, x, y, w, text: str):
    caption(sl, x, y, w, text).name = f"Caption {len(sl.shapes)}"


def _lab_fonts(prs) -> None:
    """Hangul runs: Arial as the Latin face, 맑은 고딕 as the East Asian one (lab rule)."""

    from pptx.oxml.ns import qn

    for sl in prs.slides:
        for el in sl._element.iter(qn("a:rPr")):
            lat = el.find(qn("a:latin"))
            if lat is not None and lat.get("typeface") == "맑은 고딕":
                lat.set("typeface", "Arial")
                ea = el.find(qn("a:ea"))
                if ea is not None:
                    ea.set("typeface", "맑은 고딕")


def deck(case: Path, out: Path, rpm: int, n: int, qf, crank, cg, gp, ins, scale) -> Path:
    cond = COND_KO.get(case.parent.name, case.parent.name)
    prs = Presentation(str(TEMPLATE))
    ids = prs.slides._sldIdLst
    for sid in list(ids)[1:]:
        prs.part.drop_rel(sid.rId)
        ids.remove(sid)
    layout = next(lay for lay in prs.slide_layouts if lay.name == "Title Subtitle Content")
    s0 = prs.slides[0]
    for sh in list(s0.shapes):
        if not sh.has_text_frame:
            continue
        t = sh.text_frame.text
        if "Presentation" in t and "Applied Fluid Mechanics Lab" in t or "Presentation Format" in t:
            sh.text_frame.text = ""
            fill(
                sh.text_frame.paragraphs[0],
                f"{cond} {rpm} rpm 부시 간극: 도면 형상 맞춤과 관찰 경계 + 0.1 mm 비교",
                32,
                bold=True,
            )
        elif t.startswith("Conference name"):
            sh.text_frame.text = ""
            fill(sh.text_frame.paragraphs[0], "R22 회전 압축기 부시 가시화 시험 | 2026-10-30", 16)
            sh.text_frame.paragraphs[0].alignment = PP_ALIGN.RIGHT
        elif t.startswith("Name, Name"):
            sh.text_frame.text = ""
        elif t.startswith(("Please insert", "Please emphasize", "You can either")):
            sh._element.getparent().remove(sh._element)
    for sh in list(s0.shapes):
        if sh.shape_type == 9 and sh.width < Inches(0.2):
            sh._element.getparent().remove(sh._element)

    # 2. q = 0.3
    sl = prs.slides.add_slide(layout)
    title(sl, "영상 경계: 어두운 띠의 q = 0.3 지점", "베인 측면 밝기 단면, 프레임 1 (9행 평균)")
    picture(sl, out / "q03_profile.png", 0.5, 1.45, w=5.6)
    _cap(sl, 0.5, 4.97, 5.6, "점선: 띠·끝면 밝기, 파란 점선: q = 0.3 수준, 빨강: 경계")
    text_box(
        sl,
        6.5,
        1.6,
        6.4,
        3.0,
        [
            "{v:I}{r:dark}: 띠 쪽 1–8 px 하위 20 %, {v:I}{r:face}: 9 px 안쪽 중앙값",
            "경계: {v:I}{r:dark} + 0.3 ({v:I}{r:face} − {v:I}{r:dark})를 처음 넘는 곳",
            f"배율 = (7.998 − 2 × 0.1 mm) / 보이는 베인 폭 = {scale:.2f} µm/px",
        ],
        size=14,
    )
    _note(sl, "모든 부품의 관찰 경계를 윤곽 법선 방향 단면에서 이 규칙으로 찾는다.")

    # 3. crank angle from the roller hole
    sl = prs.slides.add_slide(layout)
    title(sl, "크랭크각: 롤러 홀 (그루브 중심) 높이", "그루브 중심은 베인을 따라 상하로만 움직인다")
    picture(sl, out / "groove_height.png", 0.5, 1.4, w=5.6)
    _cap(sl, 0.5, 4.92, 5.6, "그루브 중심 높이, 행정으로 정규화")
    picture(sl, out / "crank_angle.png", 7.0, 1.4, w=5.6)
    _cap(sl, 7.0, 4.92, 5.6, "프레임별 크랭크각 {v:θ}")
    text_box(
        sl,
        0.5,
        5.4,
        12.3,
        1.1,
        [
            "{v:y}{s:h} = {v:e} cos {v:θ} + √({v:l}{s:g}{p:2} − {v:e}{p:2} sin{p:2} {v:θ}), "
            "{v:e} = 4.5 mm, {v:l}{s:g} = 25 mm; 내려갈 때 0–180°, 올라갈 때 180–360°",
            f"배율·프레임 속도 불필요; 프레임당 {crank['step_min']:.1f} ~ "
            f"{crank['step_max']:.1f}°, 사점 근처는 높이 변화가 작아 오차가 크다",
        ],
        size=14,
    )
    _note(
        sl,
        f"프레임 1은 {{v:θ}} = {crank['first']:.0f}°; 같은 평균 속도의 등속선과는 "
        f"최대 {crank['dev']:.0f}° 다르다.",
    )

    # 4. contours side by side
    sl = prs.slides.add_slide(layout)
    title(sl, "관찰 경계와 두 가지 윤곽", f"{n}장 한 회전, 절반 크기; 파랑은 좌우 같음")
    picture(sl, cg["cad"], 0.3, 1.35, w=6.25)
    _cap(sl, 0.3, 6.38, 6.25, "파랑: 관찰 경계 (q = 0.3), 빨강: 도면 형상 맞춤 (C0.1)")
    picture(sl, cg["normal"], 6.8, 1.35, w=6.25)
    _cap(sl, 6.8, 6.38, 6.25, "파랑: 관찰 경계, 빨강: 관찰 경계를 법선 방향 0.1 mm 바깥으로")

    # 5-6. gaps per bush: rows = film, columns = CAD fit | normal offset
    for side, ko in (("in", "흡입"), ("out", "토출")):
        sl = prs.slides.add_slide(layout)
        title(
            sl,
            f"{ko} 부시 간극: 도면 형상 맞춤과 법선 방향 0.1 mm",
            "위: 곡면 {v:h}({v:β}{r:bush}), 아래: 평면 {v:h}({v:s}); "
            "왼쪽: 도면 형상 맞춤, 오른쪽: 관찰 경계 + 0.1 mm",
        )
        for j, face in enumerate(("curved", "flat")):
            film = f"{side}_{face}"
            y = 1.3 + j * 2.68
            fko = "곡면" if face == "curved" else "평면"
            picture(sl, gp["gif"][film, "cad"], 0.9, y, w=5.4)
            _cap(sl, 0.9, y + 2.37, 5.4, f"{fko}, 도면 형상 맞춤 (C0.1)")
            picture(sl, gp["gif"][film, "normal"], 7.0, y, w=5.4)
            _cap(sl, 7.0, y + 2.37, 5.4, f"{fko}, 관찰 경계를 법선 방향 0.1 mm 바깥으로")
        _note(
            sl,
            "최소 간극 중앙값 (도면 맞춤 / 법선 0.1 mm): "
            + ", ".join(
                f"{'곡면' if face == 'curved' else '평면'} "
                f"{np.nanmedian(gp['min'][f'{side}_{face}', 'cad']):.0f} / "
                f"{np.nanmedian(gp['min'][f'{side}_{face}', 'normal']):.0f} µm"
                for face in ("curved", "flat")
            ),
        )

    # 7. numbers
    sl = prs.slides.add_slide(layout)
    title(sl, "정리", "최소 간극 (µm), 한 회전 44장")
    rows = []
    for f, (name, _) in FILMS.items():
        row = [name]
        for kind in COLS:
            m = gp["min"][f, kind]
            row += [
                f"{np.nanmedian(m):.0f}",
                f"{np.nanmin(m):.0f} ~ {np.nanmax(m):.0f}",
                f"{np.mean(m < 0) * 100:.0f} %",
            ]
        rows.append(row)
    table(
        sl,
        0.5,
        1.5,
        [2.3, 1.6, 1.9, 1.3, 1.6, 1.9, 1.3],
        ["막", "도면 중앙값", "도면 범위", "도면 음수", "법선 중앙값", "법선 범위", "법선 음수"],
        rows,
        size=14,
    )
    text_box(
        sl,
        0.5,
        3.75,
        12.3,
        2.0,
        [
            "도면 형상 맞춤: 곡선·직선은 매끈하지만, 실제 부품과 도면의 차이 때문에 음수가 된다",
            "법선 방향 0.1 mm: 관찰 경계를 그대로 따라가 거칠지만, 간극 수준은 실제 부품 기준이다",
            "법선 방법에서 음수인 점: 평면 "
            f"{gp['neg']['in_flat', 'normal'] * 100:.0f} / "
            f"{gp['neg']['out_flat', 'normal'] * 100:.0f} %, "
            f"곡면 {gp['neg']['in_curved', 'normal'] * 100:.0f} / "
            f"{gp['neg']['out_curved', 'normal'] * 100:.0f} % (흡입 / 토출); "
            "토출 곡면은 관찰 띠가 0.2 mm보다 좁아 C0.1 × 2가 과하다",
        ],
        size=14,
    )
    _note(sl, "같은 관찰 경계에서 출발해, 도면 형상을 강제하느냐가 두 결과의 차이를 만든다.")

    for sl in prs.slides:
        if sl.shapes.title is not None and sl != s0:
            for p in sl.shapes.title.text_frame.paragraphs:
                for r in p.runs:
                    r.font.color.rgb = WHITE
    _lab_fonts(prs)
    path = case / f"{cond}_{rpm}rpm_간극_모따기비교.pptx"
    try:
        prs.save(str(path))
    except PermissionError:
        path = path.with_name(path.stem + "_new.pptx")
        prs.save(str(path))
    return path


def v_fmt(v: float, nd: int = 0) -> str:
    return f"{v:.{nd}f}"


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    n = int(argv[1]) if len(argv) > 1 else 44
    t0 = time.time()
    s, rpm, files, images, er, ins, vane = track(case, n)
    out = R.new_dir(case, R.name("chamfer_gap", len(files), "edges", R.inset_tag(ins)))
    ca = roller_hole_angle(er)
    qf = q_figure(out, images, vane, er)
    crank = crank_figures(out, ca)
    SEL.update(selections(er))
    imgs = E.level(images, er.tilts)
    del images
    print("observed boundaries ...", flush=True)
    obs = [observe(er, img, k, ins) for k, img in enumerate(imgs)]
    print("contour GIFs ...", flush=True)
    cg = contour_gifs(out, imgs, er, obs, ins)
    del imgs
    print("gap GIFs ...", flush=True)
    gp = gap_profiles(out, ca, obs)
    scale = er.cam.scale_mm * 1e3
    path = deck(case, out, rpm, len(files), qf, crank, cg, gp, ins, scale)
    R.record(
        out,
        "chamfer_gap",
        t0,
        {"rpm": rpm},
        s,
        frames=len(files),
        inset=ins,
        scale_um=scale,
        gaps={f: float(np.nanmedian(gp["min"][f, "normal"])) for f in FILMS},
        note="크랭크각 = 롤러 홀 높이; h 중앙값 = 관찰 경계 (q=0.3) + 0.1 mm 법선; 도면 맞춤 "
        + " / ".join(f"{np.nanmedian(gp['min'][f, 'cad']):.1f}" for f in FILMS)
        + f"; 발표자료 {path.name}",
    )
    for f in FILMS:
        print(
            f"{f}: cad median {np.nanmedian(gp['min'][f, 'cad']):.1f} um, normal median "
            f"{np.nanmedian(gp['min'][f, 'normal']):.1f} um, found {gp['found'][f, 'normal']:.2f}"
        )
    print(f"crank: {crank}")
    print(f"wrote {out} and {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
