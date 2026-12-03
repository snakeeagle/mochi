"""Manual contours -> camera, crank angle, 9 DOF and the whole-film clearances.

Input: the frames of one case and an ImageJ ROI set (``RoiSet*.zip``) of multi-point ROIs, one
point set per frame (the point's slice position = frame number, 1-based), named

    Vane_D, Vane_S      vane flanks on the discharge / suction side (fixed body F)
    B_D_flat, B_D_arc   discharge bush: flat face (to the vane), curved face (to the groove)
    B_S_flat, B_S_arc   suction bush, the same
    R_curve             roller groove (both sides of the circle)

What the points are: the edge of each body's bright end face. Every edge sits 0.1 - 0.2 mm inside
the true contour (edge chamfer, the dark band between two bodies is 0.3 mm wide where the film is
13 um), so each body is fitted as its CAD outline offset inward by an inset delta (one per body,
constant over the record). The drawing gives every edge as C0.1 (45 deg), which seen end-on is a
0.1 mm band, so delta = 0.1 mm is the default (setting ``edge_inset_mm``); ``inset=None`` fits
the four deltas to the points instead, and the summary always reports those best-fit values for
comparison. The chain:

1. scale s from the groove-centre stroke: the groove centre O_h (circle fit, inset-free) runs
   along the vane between top and bottom dead centre, a stroke the model fixes (8.997 mm);
   the frames sample both ends (8 deg steps -> < 0.2 % error). Free per-frame crank angles cannot
   fix the scale (a smaller scale only stops short of the dead centres), so s is fixed here.
2. camera rotation, x, y, vane inset and the crank angle theta_k: least squares of the straight
   vane-flank points against the vane outline and of O_h against the model O_h(theta_k), with
   theta_k = linear + 3 harmonics of speed ripple (the rig slows ~15 % through compression).
3. per frame: groove centre (circle R_g + delta_g), each bush pose (x, y, phi) against its CAD
   outline inset by delta_b; the rotor eccentricity from O_h, its attitude from the model.

Limits (R22_CONDITIONS.md §9.4): the marking scatter is ~1.6 px (~30 um) per point; the absolute
clearance rests on equal chamfers on a bush's flat and curved faces and on the scale (0.2 % =
16 um across the 8 mm stack), so its level is uncertain by tens of um; the variation over the
cycle and the attitude are what the contours resolve.
"""

from __future__ import annotations

import struct
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, minimize_scalar
from scipy.spatial import cKDTree

from bench import truth as T
from bench.pipeline import edges as E

NAMES = ("Vane_D", "Vane_S", "B_D_flat", "B_D_arc", "B_S_flat", "B_S_arc", "R_curve")
POINT_SIGMA_MM = 0.05  # residual weight, ~ 3 px marking scatter
HARMONICS = 3
VANE_LINE_PX = 4.0  # vane points farther than this from the flank line are fillet / stray


DEFAULT_INSET_MM = E.DEFAULT_INSET_MM  # drawing C0.1 on every edge


def read_roiset(path: Path) -> dict[str, dict[int, np.ndarray]]:
    """ImageJ RoiSet zip of multi-point ROIs -> name -> {frame (0-based): points (col, row)}."""

    out = {}
    with zipfile.ZipFile(path) as z:
        for member in z.namelist():
            b = z.read(member)
            if b[:4] != b"Iout":
                continue
            n = struct.unpack(">H", b[16:18])[0]
            top, left = struct.unpack(">hh", b[8:12])
            options = struct.unpack(">H", b[50:52])[0]
            if options & 128:  # sub-pixel coordinates, absolute
                base = 64 + 4 * n
                x = np.frombuffer(b[base : base + 4 * n], ">f4")
                y = np.frombuffer(b[base + 4 * n : base + 8 * n], ">f4")
            else:
                x = np.frombuffer(b[64 : 64 + 2 * n], ">i2") + left
                y = np.frombuffer(b[64 + 2 * n : 64 + 4 * n], ">i2") + top
            h2 = struct.unpack(">i", b[60:64])[0]
            co = struct.unpack(">i", b[h2 + 48 : h2 + 52])[0] if h2 else 0
            pos = (
                np.frombuffer(b[co : co + 4 * n], ">i4") >> 8
                if co
                else np.full(n, struct.unpack(">i", b[56:60])[0])
            )
            pts = np.c_[x, y].astype(float)
            name = Path(member).stem
            out[name] = {int(f) - 1: pts[pos == f] for f in np.unique(pos)}
    missing = [n for n in NAMES if n not in out]
    if missing:
        raise SystemExit(f"{path.name}: ROI(s) missing: {', '.join(missing)}")
    return out


@dataclass
class ImageMap:
    """Similarity image -> world: world = R(psi) [col, -row] s + (tx, ty)."""

    s: float
    psi: float
    tx: float
    ty: float

    def to_world(self, px: np.ndarray) -> np.ndarray:
        u = np.c_[px[:, 0], -px[:, 1]] * self.s
        c, si = np.cos(self.psi), np.sin(self.psi)
        return u @ np.array([[c, si], [-si, c]]) + (self.tx, self.ty)

    def to_px(self, w: np.ndarray) -> np.ndarray:
        c, si = np.cos(self.psi), np.sin(self.psi)
        u = (np.asarray(w) - (self.tx, self.ty)) @ np.array([[c, -si], [si, c]]) / self.s
        return np.c_[u[:, 0], -u[:, 1]]


class Outline:
    """A CAD outline densely sampled, inward normals, nearest-point signed distance."""

    def __init__(self, poly: np.ndarray, step: float = 0.002):
        seg = []
        for a, b in zip(poly, np.roll(poly, -1, 0), strict=True):
            m = max(1, int(np.hypot(*(b - a)) / step))
            seg.append(a + (b - a) * np.linspace(0, 1, m, endpoint=False)[:, None])
        self.p = np.vstack(seg)
        t = np.gradient(self.p, axis=0)
        n = np.c_[t[:, 1], -t[:, 0]]
        n /= np.linalg.norm(n, axis=1, keepdims=True)
        n *= np.sign(np.sum((poly.mean(0) - self.p) * n, axis=1).mean())
        self.n = n
        self.tree = cKDTree(self.p)

    def inside(self, q: np.ndarray, inset: float) -> np.ndarray:
        """Signed distance of body-frame points from the outline inset by ``inset`` (mm)."""

        i = self.tree.query(q)[1]
        return np.sum((q - self.p[i]) * self.n[i], axis=1) - inset


@dataclass
class ManualFit:
    camera: ImageMap
    theta: np.ndarray  # rad, per frame
    dof: np.ndarray  # (frames, 9), mm / rad, the code's state order
    inset_mm: dict[str, float]
    rms_um: dict[str, np.ndarray]  # per body, per frame
    stroke_px: float
    frames: list[int]
    groove_xy_resid_um: np.ndarray = field(default_factory=lambda: np.zeros((0, 2)))
    best_inset_mm: dict[str, float] = field(default_factory=dict)  # fitted, for comparison


def _circle(p: np.ndarray) -> tuple[np.ndarray, float]:
    a = np.c_[2 * p, np.ones(len(p))]
    x = np.linalg.lstsq(a, (p**2).sum(1), rcond=None)[0]
    c = x[:2]
    r0 = np.sqrt(x[2] + c @ c)
    q = least_squares(
        lambda q: np.hypot(*(p - q[:2]).T) - q[2], np.r_[c, r0], loss="soft_l1", f_scale=1.0
    ).x
    return q[:2], float(q[2])


def _straight(p: np.ndarray) -> np.ndarray:
    """Points on the straight part of a near-vertical flank (robust line col = a + b row)."""

    keep = np.ones(len(p), bool)
    for _ in range(5):
        a = np.polyfit(p[keep, 1], p[keep, 0], 1)
        d = np.abs(p[:, 0] - np.polyval(a, p[:, 1]))
        keep = d < max(VANE_LINE_PX, 2.5 * np.std(d[keep]))
    return p[d < VANE_LINE_PX]


INSET_KEYS = {
    "vane": "vane",
    "groove": "groove",
    "suction bush": "suction_bush",
    "discharge bush": "discharge_bush",
}


def fit(
    rois: dict[str, dict[int, np.ndarray]], rpm: int, inset: dict[str, float] | None = None
) -> ManualFit:
    """The chain in the module docstring, at the model orbit of ``rpm``. ``inset`` (mm, keys as
    setting ``edge_inset_mm``) fixes the four edge insets; ``None`` fits them."""

    T.select_orbit(rpm)
    frames = sorted(set(rois["R_curve"]))
    n = len(frames)
    tg = np.radians(np.arange(0.0, 360.0001, 0.1))
    og_tab = np.array([T.groove_centre_mm(t, T.model_dof(t)) for t in tg])

    def model_og(th):
        t = np.mod(th, 2 * np.pi)
        return np.c_[np.interp(t, tg, og_tab[:, 0]), np.interp(t, tg, og_tab[:, 1])]

    vane = Outline(T.OUTLINES["F"])
    gc = np.array([_circle(rois["R_curve"][f])[0] for f in frames])
    vane_px = np.vstack(
        [
            _straight(np.vstack([rois[v][f] for f in frames if f in rois[v]]))
            for v in ("Vane_D", "Vane_S")
        ]
    )

    # 1. scale from the stroke; crank angle seed by inverting O_h's height on the model stroke
    rows = gc[:, 1]
    stroke_mm = og_tab[:, 1].max() - og_tab[:, 1].min()
    stroke_px = float(rows.max() - rows.min())
    s = stroke_mm / stroke_px
    yw = og_tab[:, 1].max() - (rows - rows.min()) * s
    down = np.gradient(rows) >= 0  # moving down the image = theta in (0, 180)
    th0 = []
    for v, d in zip(yw, down, strict=True):
        br = tg <= np.pi if d else tg >= np.pi
        th0.append(tg[br][np.argmin(np.abs(og_tab[br, 1] - v))])
    th0 = np.unwrap(np.array(th0))
    lin = np.polyfit(np.arange(n), th0, 1)
    phase = np.polyval(lin, np.arange(n))
    cols = [np.ones(n), np.arange(n, dtype=float)]
    for h in range(1, HARMONICS + 1):
        cols += [np.sin(h * phase), np.cos(h * phase)]
    basis = np.array(cols).T
    p_th = np.linalg.lstsq(basis, th0, rcond=None)[0]

    # 2. camera (rotation, x, y) + vane inset + theta, scale fixed
    xs = [np.median(np.vstack(list(rois[v].values()))[:, 0]) for v in ("Vane_D", "Vane_S")]
    x0 = np.r_[0.0, -0.5 * (xs[0] + xs[1]) * s, og_tab[:, 1].max() + rows.min() * s, 0.1, p_th]

    def resid(q):
        cam = ImageMap(s, *q[:3])
        rv = vane.inside(cam.to_world(vane_px), q[3])
        rg = (cam.to_world(gc) - model_og(basis @ q[4:])).ravel()
        return np.r_[rv, rg] / POINT_SIGMA_MM

    lo = np.r_[-0.1, -np.inf, -np.inf, -0.1, np.full(len(p_th), -np.inf)]
    hi = np.r_[0.1, np.inf, np.inf, 0.5, np.full(len(p_th), np.inf)]
    if inset is not None:  # vane inset pinned (least_squares needs lo < hi)
        x0[3] = inset["vane"]
        lo[3], hi[3] = inset["vane"] - 1e-9, inset["vane"] + 1e-9
    q = least_squares(resid, x0, bounds=(lo, hi), loss="soft_l1", f_scale=2.0).x
    cam = ImageMap(s, *q[:3])
    theta = basis @ q[4:]
    gres = (cam.to_world(gc) - model_og(theta)) * 1e3

    # 3. per-frame groove and bush fits, insets per body
    rg_mm = T.GEOMETRY.cutout_radius_m * 1e3
    bush = {"BS": Outline(T.OUTLINES["BS"]), "BD": Outline(T.OUTLINES["BD"])}
    wpts = {k: {f: cam.to_world(p) for f, p in v.items()} for k, v in rois.items()}

    def groove(k, inset):
        w = wpts["R_curve"][frames[k]]
        f = lambda c: np.hypot(*(w - c).T) - (rg_mm + inset)  # noqa: E731
        r = least_squares(f, cam.to_world(gc[k : k + 1])[0], loss="soft_l1", f_scale=0.03)
        return r.x, f(r.x)

    def piece(k, b, inset):
        tag = "B_S" if b == "BS" else "B_D"
        parts = [wpts[f"{tag}_{e}"].get(frames[k]) for e in ("arc", "flat")]
        w = np.vstack([p for p in parts if p is not None])
        md = T.model_dof(theta[k])
        p0 = (md[5], md[3], md[4]) if b == "BS" else (md[8], md[6], md[7])
        f = lambda p: bush[b].inside(T.Pose(*p).to_body(w), inset)  # noqa: E731
        r = least_squares(f, p0, loss="soft_l1", f_scale=0.03, x_scale=[1e-3, 1e-2, 1e-2])
        return r.x, f(r.x)

    def total(fn, *a):
        return lambda d: sum(np.sum(np.minimum(fn(k, *a, d)[1] ** 2, 0.01)) for k in range(n))

    best = {
        "vane": float(q[3]),
        "groove": minimize_scalar(total(groove), bounds=(-0.1, 0.4), method="bounded").x,
        "suction bush": minimize_scalar(total(piece, "BS"), bounds=(-0.1, 0.4), method="bounded").x,
        "discharge bush": minimize_scalar(
            total(piece, "BD"), bounds=(-0.1, 0.4), method="bounded"
        ).x,
    }
    if inset is None:
        ins = best
    else:
        ins = {k: float(inset[v]) for k, v in INSET_KEYS.items()}
        # best-fit vane inset with the camera free (reported only)
        free = least_squares(
            resid,
            np.r_[q[:3], 0.1, q[4:]],
            bounds=(np.r_[lo[:3], -0.1, lo[4:]], np.r_[hi[:3], 0.5, hi[4:]]),
            loss="soft_l1",
            f_scale=2.0,
        ).x
        best["vane"] = float(free[3])
    dof, rms = [], {"groove": [], "suction bush": [], "discharge bush": []}
    for k in range(n):
        og, r1 = groove(k, ins["groove"])
        ps, r2 = piece(k, "BS", ins["suction bush"])
        pd, r3 = piece(k, "BD", ins["discharge bush"])
        md = T.model_dof(theta[k])
        e = md[:2] + (og - T.groove_centre_mm(theta[k], md))
        dof.append(np.r_[e, md[2], ps[1], ps[2], ps[0], pd[1], pd[2], pd[0]])
        for key, r in (("groove", r1), ("suction bush", r2), ("discharge bush", r3)):
            rms[key].append(1e3 * float(np.sqrt(np.mean(r**2))))
    vres = vane.inside(cam.to_world(vane_px), ins["vane"])
    rms["vane"] = np.full(n, 1e3 * float(np.sqrt(np.mean(vres**2))))
    return ManualFit(
        camera=cam,
        theta=theta,
        dof=np.array(dof),
        inset_mm={k: float(v) for k, v in ins.items()},
        best_inset_mm={k: float(v) for k, v in best.items()},
        rms_um={k: np.asarray(v) for k, v in rms.items()},
        stroke_px=stroke_px,
        frames=frames,
        groove_xy_resid_um=gres,
    )


def outline_px(cam: ImageMap, body: str, pose: T.Pose, inset: float = 0.0) -> np.ndarray:
    """A body's CAD outline (optionally inset) in image pixels."""

    o = Outline(T.OUTLINES[body], 0.02)
    return cam.to_px(pose.to_world(o.p + inset * o.n))


FIT_COLOUR = (255, 0, 0)
POINT_COLOUR = (255, 255, 0)


def body_poses(theta: float, dof: np.ndarray) -> dict[str, T.Pose]:
    return {
        "C": T.frame_from_dof(theta, dof).poses["C"],
        "BS": T.Pose(dof[5], dof[3], dof[4]),
        "BD": T.Pose(dof[8], dof[6], dof[7]),
        "F": T.Pose(0.0, 0.0, 0.0),
    }


def overlay(
    out: Path, files: list[Path], s: dict, mf: ManualFit, rois: dict[str, dict[int, np.ndarray]]
) -> None:
    """Per frame: the manual points (yellow) and the fitted CAD outlines (red, true contour --
    the points sit ``inset`` inside it); one PNG per frame and a GIF."""

    from PIL import Image, ImageDraw, ImageFont

    from bench.field import read_frame

    out.mkdir(parents=True, exist_ok=True)
    try:
        font = ImageFont.truetype("arial.ttf", 22)
    except OSError:
        font = ImageFont.load_default()
    strip = 34
    rg = T.GEOMETRY.cutout_radius_m * 1e3
    a = np.linspace(0, 2 * np.pi, 721)
    circle = np.c_[np.cos(a), np.sin(a)]
    frames = []
    for k, f in enumerate(mf.frames):
        img = read_frame(files[f], s)
        h, w = img.shape
        canvas = Image.new("RGB", (w, h + strip), "white")
        canvas.paste(Image.fromarray(img).convert("RGB"), (0, strip))
        dr = ImageDraw.Draw(canvas)
        poses = body_poses(float(mf.theta[k]), mf.dof[k])
        og = T.groove_centre_mm(float(mf.theta[k]), mf.dof[k])
        lines = [outline_px(mf.camera, b, poses[b]) for b in ("F", "BS", "BD")]
        lines.append(mf.camera.to_px(og + rg * circle))
        for line in lines:
            dr.line([(c, r + strip) for c, r in line], fill=FIT_COLOUR, width=1)
        for name in NAMES:
            for c, r in rois[name].get(f, np.zeros((0, 2))):
                dr.ellipse(
                    (c - 2.5, r + strip - 2.5, c + 2.5, r + strip + 2.5), outline=POINT_COLOUR
                )
        dr.text(
            (8, 5),
            f"frame {f + 1}   crank angle {np.degrees(mf.theta[k]) % 360:6.1f} deg   "
            "(yellow: manual points, red: CAD fitted to them)",
            fill="black",
            font=font,
        )
        canvas.save(out / f"fit_{f + 1:03d}.png")
        frames.append(canvas.resize((w // 2, (h + strip) // 2), Image.LANCZOS))
    frames[0].save(out / "fit.gif", save_all=True, append_images=frames[1:], duration=150, loop=0)


def run(case_dir: Path, out_root: Path, s: dict, rpm: int, roiset: Path) -> Path:
    """Manual contours of one case -> ``<out_root>/manual_<frames>f_<inset>``: crank_angle, dof_9,
    clearance_4, film_profile_* (GIF + table), fit/ overlays, summary.txt."""

    import time

    from bench import field as F
    from bench import runs as R
    from bench.pipeline import gap as G

    t0 = time.time()
    rois = read_roiset(roiset)
    files = F.frame_files(case_dir, dict(s, first_frame=0, every=1, max_frames=None))
    print(f"[manual] {roiset.name}: {len(rois['R_curve'])} frames with contours", flush=True)
    ins = s.get("edge_inset_mm")
    inset = None if ins is None else {**DEFAULT_INSET_MM, **ins}
    out = R.new_dir(out_root, R.name("manual", len(rois["R_curve"]), R.inset_tag(inset)))
    mf = fit(rois, rpm, inset)
    th_deg = np.degrees(mf.theta)
    frame = np.array(mf.frames) + 1
    step = np.diff(th_deg)
    F._write_table(
        out / "crank_angle",
        "Crank angle per frame from the manual contours (groove centre on the model stroke)",
        ["frame", "theta_deg", "dtheta_deg"],
        [
            [int(frame[i]), float(th_deg[i] % 360.0), float(step[i - 1]) if i else float("nan")]
            for i in range(len(frame))
        ],
    )
    F._write_table(
        out / "dof_9",
        "9 DOF per frame from the manual contours; um and urad",
        ["frame", "theta_deg"] + [n for n, _ in F.DOF_LABELS],
        [
            [int(frame[i]), float(th_deg[i] % 360.0)]
            + [float(mf.dof[i, j] * fac) for j, (_, fac) in enumerate(F.DOF_LABELS)]
            for i in range(len(frame))
        ],
    )
    gm = [G.gaps(float(t), d) for t, d in zip(mf.theta, mf.dof, strict=True)]
    F._write_table(
        out / "clearance_4",
        "Minimum clearance of the four bush films from the manual contours (um)",
        ["frame", "theta_deg"] + [f"{k[:-3]}_manual_um" for k in F.GAPS],
        [
            [int(frame[i]), float(th_deg[i] % 360.0)] + [float(gm[i][k]) for k in F.GAPS]
            for i in range(len(frame))
        ],
    )
    for k in F.GAPS:
        F._theta_plot(
            out / f"clearance_{k[:-3]}.png",
            np.mod(th_deg, 360.0),
            np.array([g[k] for g in gm]),
            {},
            np.array([]),
            None,
            F.GAP_TITLES[k] + " (수동 윤곽)",
            r"최소 간극 ($\mu$m)",
        )
    plt = F._pyplot()
    fig, ax = plt.subplots(figsize=(5.0, 3.0))
    ax.plot(frame, np.mod(th_deg, 360.0), "o-", ms=3, lw=1.0, color="#c0392b")
    ax.set_xlabel("프레임 번호", fontfamily="Malgun Gothic")
    ax.set_ylabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
    fig.tight_layout()
    fig.savefig(out / "crank_angle.png", dpi=150)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(5.0, 3.0))
    ax.plot(np.mod(th_deg[1:] - 0.5 * step, 360.0), step, "o", ms=3, color="#c0392b")
    ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
    ax.set_ylabel(r"프레임당 증가 $\Delta\theta$ (°)", fontfamily="Malgun Gothic")
    ax.set_xlim(0, 360)
    fig.tight_layout()
    fig.savefig(out / "crank_step.png", dpi=150)
    plt.close(fig)
    F.film_profile_gifs(
        out, frame, mf.theta, mf.dof, rpm, model=bool(s["compare_model"]), label="수동 윤곽"
    )
    overlay(out / "fit", files, s, mf, rois)
    cam = mf.camera
    origin = cam.to_px(np.zeros((1, 2)))[0]
    fps = s.get("frame_rate_fps")
    mean_step = float(np.mean(step))
    rms_xy = np.sqrt((mf.groove_xy_resid_um**2).mean(0))
    lines = [
        f"case             {Path(case_dir).parent.name} / {Path(case_dir).name} ({rpm} rpm model)",
        f"contours         {roiset.name}: {len(frame)} frames ({', '.join(NAMES)})",
        f"scale            {cam.s * 1e3:.3f} um/px (groove-centre stroke {mf.stroke_px:.1f} px "
        "= model 8.997 mm)",
        f"camera           rotation {np.degrees(cam.psi):+.3f} deg, world (0, 0) at "
        f"col {origin[0]:.1f}, row {origin[1]:.1f}",
        "edge inset       "
        + ", ".join(f"{k} {v:.3f} mm" for k, v in mf.inset_mm.items())
        + " (visible edge inside the CAD contour; drawing C0.1 = 0.1 mm)",
        "best-fit inset   "
        + ", ".join(f"{k} {v:.3f} mm" for k, v in mf.best_inset_mm.items())
        + " (insets fitted to the points, for comparison)",
        "fit residual     "
        + ", ".join(f"{k} {np.median(v):.0f} um" for k, v in mf.rms_um.items())
        + " (RMS per frame, median)",
        f"groove centre    vs the model path, RMS x {rms_xy[0]:.0f} / y {rms_xy[1]:.0f} um",
        f"crank angle      {th_deg[0] % 360:.1f} -> {th_deg[-1] % 360:.1f} deg, "
        f"{np.ptp(th_deg) / 360:.2f} rev, step {step.min():.2f} - {step.max():.2f} deg/frame "
        f"(mean {mean_step:.2f})",
    ]
    if fps:
        lines.append(f"speed            {mean_step * float(fps) / 6.0:.0f} rpm at {fps} frame/s")
    else:
        lines.append(
            f"frame rate       {6.0 * rpm / mean_step:.0f} frame/s if the speed is {rpm} rpm"
        )
    for k in F.GAPS:
        v = np.array([g[k] for g in gm])
        lines.append(
            f"{k[:-3]:<17}min clearance median {np.median(v):7.1f} um, "
            f"range {v.min():.1f} .. {v.max():.1f}"
        )
    lines += [
        "NOTE             the clearance LEVEL rests on equal chamfers on a bush's flat and",
        "                 curved faces and on the scale (0.2 % = 16 um over the 8 mm stack);",
        "                 the groove path runs 0.5 deg off the vane (perspective or marking).",
        "                 Trust the variation over the cycle and the attitudes, not the level.",
        f"elapsed          {time.time() - t0:.0f} s",
    ]
    (out / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    R.record(
        out,
        "manual",
        t0,
        {"rpm": rpm, "source": "manual"},
        s,
        frames=len(frame),
        inset=inset if inset is not None else "맞춤",
        scale_um=cam.s * 1e3,
        gaps={k[:-3]: float(np.median([g[k] for g in gm])) for k in F.GAPS},
        note=f"수동 윤곽 {roiset.name}",
    )
    print("\n".join(lines), flush=True)
    print(f"manual results in {out}", flush=True)
    return out
