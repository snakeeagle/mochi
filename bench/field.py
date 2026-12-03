"""Field analysis of a real recording: a folder of BMP frames -> crank angle, 9 DOF, the four
clearances, then -- as a separate step -- the comparison with the model. The measuring chain is
``bench.pipeline.analyse`` -- the very function the synthetic bench measures -- so an
improvement made and measured on the bench is what runs in the field.

    python -m bench.field measure INPUT_DIR OUTPUT_DIR [SETTINGS_JSON] [RPM]
    python -m bench.field compare RUN_DIR [SETTINGS_JSON] [RPM]
    python -m bench.field measure-cases BMP_ROOT RESULTS_ROOT [SETTINGS_JSON] [RPM|CONDITION ...]
    python -m bench.field compare-cases RESULTS_ROOT [SETTINGS_JSON] [RPM|CONDITION ...]
    python -m bench.field INPUT_DIR OUTPUT_DIR [SETTINGS_JSON]        # both steps, one record

The ``*-cases`` forms are the field kit's: one test case per pressure condition and speed, the
frames in ``BMP_ROOT/<condition>/<rpm>rpm`` (or ``BMP_ROOT/<rpm>rpm``; "2700 RPM" works too) and
the results under the same path in ``RESULTS_ROOT`` -- ``measure_<frames>f_<tracker>[_<inset>]``
and, when the case folder holds an ImageJ ``RoiSet*.zip`` of manual contours,
``manual_<frames>f_<inset>`` (bench/manual.py); the date goes into the case's ``runs.txt``
(bench/runs.py).
A ``settings.json`` inside a case folder overrides the kit settings for that case (frame rate,
``compare_model: false`` for pressures the bundled model orbits do not have).
``compare-cases`` takes the newest measurement of each case.

What a real recording does not carry is supplied as follows:

* setting ``registration: "window"`` (synthetic bench view, the self test): crank angle from
  the roller silhouette, then the measured roller centre; scale from the data sheet, then bush
  width and roller orbit radius; the window sits where its circle of known radius is fitted;
* setting ``registration: "vane"`` (rig footage, bench/pipeline/register.py): scale and x from
  the vane flanks, y and the crank angle from the rotor and bush outlines fitted along the
  line fixed by the frame rate and the case speed (``crank_mode: "outline"``);
* frame-0 registration -- every body at the model state at the frame-0 crank angle, from the
  model orbit of the case speed (the same anchoring the bench uses); everything after frame 0
  is measured motion.

Model orbits: the R22 rig with POE VG32 oil at 2700, 3600 and 4800 rpm (bench.truth.MODEL_RPMS).

Outputs (Tecplot .dat + .csv, PNG for a look only).
measure: crank_angle, dof_9, clearance_4 (measured), summary.txt, case.json.
compare (``<run>/compare``): clearance_compare and dof_compare (measured, the case-speed model at
the measured crank angle, their difference, and every bundled speed; in dof_compare the piece
centres are taken relative to the groove centre O_h), model_clearance_by_speed
(model only, 1 deg steps), phase_average (record longer than one revolution), compare_summary.txt
(RMS difference per quantity and per model speed), one PNG per clearance and per DOF, and the
whole-film clearance per frame -- h(beta) on the curved films, h(s) on the flat films, measured
and model, as the deck's p.23 GIFs -- film_profile_<film>.gif with its table.
"""

from __future__ import annotations

import csv
import json
import re
import sys
import time
from pathlib import Path

import numpy as np

from bench import runs as R
from bench import truth as T
from bench.pipeline import gap as G
from bench.pipeline import register as RG
from bench.pipeline.analyse import analyse
from bench.pipeline.tracker import Settings
from bench.render import Camera

DEFAULTS = {
    "scale_um_per_px": 21.6,
    "registration": "window",
    "window_radius_mm": 11.0,
    "window_centre_px": None,
    "rotate_deg": 0,
    "flip_left_right": False,
    "flip_up_down": False,
    "crank_mode": "frame",
    "tracker": "patch",
    "patch_px": 64,
    "patches_per_body": 6,
    "first_frame": 0,
    "max_frames": None,
    "every": 1,
    "phase_bin_deg": 5.0,
    "model_rpm": T.DEFAULT_RPM,
    "frame_rate_fps": None,
    # false: the case ran at pressures the bundled model orbits do not have (e.g. the product
    # pressures) -- no model curve in the film GIFs and no compare step
    "compare_model": True,
    # with shape_file: place the groove's two side arcs on each record (edges tracker) and mark
    # a curved clearance as not measured in frames where its side arc is not seen
    "groove_side_fit": False,
}
#: CASE FOLDER SETTINGS: a ``settings.json`` inside a case folder overrides the kit settings
#: for that case only (frame rate, model_rpm, compare_model ...)
CASE_SETTINGS = "settings.json"
#: a case folder: "<rpm>rpm" or "<rpm> RPM" ...
CASE_RE = re.compile(r"^\s*(\d+)\s*rpm\s*$", re.IGNORECASE)
#: the test speed written anywhere in a folder name: "2700 RPM", "45Hz 2700 RPM", "30Hz (1800 rpm)"
RPM_RE = re.compile(r"(\d+(?:\.\d+)?)\s*rpm\b", re.IGNORECASE)
#: else the motor supply frequency, rpm = 60 f (two-pole motor: 45 Hz = 2700 rpm)
HZ_RE = re.compile(r"(\d+(?:\.\d+)?)\s*hz\b", re.IGNORECASE)
IMAGE_EXT = (".bmp", ".tif", ".tiff", ".png")


def rpm_of(path: Path, root: Path | None = None) -> int | None:
    """The test speed from the folder names, the nearest first: "<n> rpm" (any case), else
    "<f> Hz" (rpm = 60 f). ``root``: look only below it."""

    p = Path(path)
    parts = p.relative_to(root).parts if root is not None else p.parts
    for name in reversed(parts):
        m = RPM_RE.search(name)
        if m:
            return int(round(float(m[1])))
        m = HZ_RE.search(name)
        if m:
            return int(round(60 * float(m[1])))
    return None


def cihx_rate(folder: Path) -> float | None:
    """Frame rate (frame/s) from a Photron .cihx file in the folder (``<recordRate>``)."""

    for f in sorted(Path(folder).glob("*.cihx")):
        m = re.search(rb"<recordRate>\s*([\d.]+)\s*</recordRate>", f.read_bytes())
        if m:
            return float(m[1])
    return None


DOF_LABELS = (
    ("e_cx_um", 1e3),
    ("e_cy_um", 1e3),
    ("dphi_r_urad", 1e6),
    ("x_s_um", 1e3),
    ("y_s_um", 1e3),
    ("phi_s_urad", 1e6),
    ("x_d_um", 1e3),
    ("y_d_um", 1e3),
    ("phi_d_urad", 1e6),
)
#: DOF plot labels as mathtext (docs/notation.md)
DOF_TITLES = {
    "e_cx_um": (r"롤러 편심 $e_{cx}$", r"$e_{cx}$ ($\mu$m)"),
    "e_cy_um": (r"롤러 편심 $e_{cy}$", r"$e_{cy}$ ($\mu$m)"),
    "dphi_r_urad": (r"롤러 자세각 편차 $\delta\varphi_r$", r"$\delta\varphi_r$ ($\mu$rad)"),
    "x_s_um": (r"흡입 부시 위치 $x_s$", r"$x_s$ ($\mu$m)"),
    "y_s_um": (r"흡입 부시 위치 $y_s$", r"$y_s$ ($\mu$m)"),
    "phi_s_urad": (r"흡입 부시 자세각 $\varphi_s$", r"$\varphi_s$ ($\mu$rad)"),
    "x_d_um": (r"토출 부시 위치 $x_d$", r"$x_d$ ($\mu$m)"),
    "y_d_um": (r"토출 부시 위치 $y_d$", r"$y_d$ ($\mu$m)"),
    "phi_d_urad": (r"토출 부시 자세각 $\varphi_d$", r"$\varphi_d$ ($\mu$rad)"),
}
#: The comparison plots the piece centres RELATIVE to the groove centre O_h: their world
#: position is dominated by the prescribed crank motion (tens of mm) and hides the micrometre
#: motion being compared. (quantity, DOF index of x, of y)
PIECE_REL = (("s", 3, 4), ("d", 6, 7))
REL_TITLES = {
    "xs_rel_um": (
        r"흡입 부시 중심의 홈 중심 기준 위치 $(O_s - O_h)_x$",
        r"$(O_s - O_h)_x$ ($\mu$m)",
    ),
    "ys_rel_um": (
        r"흡입 부시 중심의 홈 중심 기준 위치 $(O_s - O_h)_y$",
        r"$(O_s - O_h)_y$ ($\mu$m)",
    ),
    "xd_rel_um": (
        r"토출 부시 중심의 홈 중심 기준 위치 $(O_d - O_h)_x$",
        r"$(O_d - O_h)_x$ ($\mu$m)",
    ),
    "yd_rel_um": (
        r"토출 부시 중심의 홈 중심 기준 위치 $(O_d - O_h)_y$",
        r"$(O_d - O_h)_y$ ($\mu$m)",
    ),
}
GAPS = ("in_curved_um", "in_flat_um", "out_curved_um", "out_flat_um")
GAP_TITLES = {
    "in_curved_um": "흡입 부시 곡면 최소 간극",
    "in_flat_um": "흡입 부시 평면 최소 간극",
    "out_curved_um": "토출 부시 곡면 최소 간극",
    "out_flat_um": "토출 부시 평면 최소 간극",
}


def load_settings(path: Path | None, case_dir: Path | None = None) -> dict:
    """Kit settings, then the case folder's: the frame rate from the camera's .cihx file in the
    case folder unless the case folder's settings.json gives it."""

    s = dict(DEFAULTS)
    if path is not None and Path(path).exists():
        s.update(json.loads(Path(path).read_text(encoding="utf-8")))
    own = {}
    if case_dir is not None and (Path(case_dir) / CASE_SETTINGS).exists():
        own = json.loads((Path(case_dir) / CASE_SETTINGS).read_text(encoding="utf-8"))
    if case_dir is not None and "frame_rate_fps" not in own:
        fps = cihx_rate(case_dir)
        if fps:
            s["frame_rate_fps"] = fps
    s.update(own)
    return s


def _natural(name: str) -> list:
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", name)]


def frame_files(folder: Path, s: dict) -> list[Path]:
    files = sorted(
        (
            p
            for p in Path(folder).iterdir()
            if p.suffix.lower() in (".bmp", ".tif", ".tiff", ".png")
        ),
        key=lambda p: _natural(p.name),
    )
    files = files[int(s["first_frame"]) :: int(s["every"])]
    if s["max_frames"]:
        files = files[: int(s["max_frames"])]
    return files


def read_frame(path: Path, s: dict) -> np.ndarray:
    from PIL import Image

    img = np.asarray(Image.open(path).convert("L"), dtype=np.uint8)
    k = int(s["rotate_deg"]) // 90 % 4
    if k:
        img = np.rot90(img, k)
    if s["flip_left_right"]:
        img = img[:, ::-1]
    if s["flip_up_down"]:
        img = img[::-1]
    return np.ascontiguousarray(img)


def find_window(img: np.ndarray, radius_px: float) -> tuple[float, float]:
    """Centre (col, row) of the observation window: a circle of known radius through the
    outermost bright pixels (convex hull), trimming hull points that lie on chords cut by
    dark open space."""

    from scipy.optimize import least_squares
    from scipy.spatial import ConvexHull

    v = img.astype(np.float32)
    thr = 0.5 * float(np.percentile(v, 60))
    rows, cols = np.nonzero(v > thr)
    pts = np.c_[cols, rows].astype(float)
    hull = pts[ConvexHull(pts).vertices]
    c = np.array([cols.mean(), rows.mean()])
    keep = np.ones(len(hull), bool)
    for _ in range(5):
        pts_k = hull[keep]
        c = least_squares(lambda q, pk=pts_k: np.hypot(*(pk - q).T) - radius_px, c).x
        d = np.hypot(*(hull - c).T)
        new = d > radius_px - 3.0
        if new.sum() < 8 or (new == keep).all():
            break
        keep = new
    return float(c[0]), float(c[1])


WINDOW_XY_MM = (0.0, 29.0)  # window centre in the world (mm), as built


def camera_for(img: np.ndarray, s: dict) -> Camera:
    scale = float(s["scale_um_per_px"]) * 1e-3
    r_mm = float(s["window_radius_mm"])
    h, w = img.shape
    if s["window_centre_px"]:
        cx, cy = (float(v) for v in s["window_centre_px"])
    else:
        cx, cy = find_window(img, r_mm / scale)
    wx, wy = WINDOW_XY_MM
    return Camera(
        scale_mm=scale,
        width=w,
        height=h,
        x0=wx - (cx - w / 2 + 0.5) * scale,
        y0=wy + (cy - h / 2 + 0.5) * scale,
        window_r=r_mm,
        window_x=wx,
        window_y=wy,
    )


def vane_registration(
    images: list[np.ndarray], s: dict, rpm: int, nominal: bool = False
) -> tuple[Camera, np.ndarray, list[str], RG.VaneEdges]:
    """Setting ``registration: "vane"`` (rig footage, bench/pipeline/register.py): the scale and
    x from the vane flanks, the row of y = 0 and the crank-angle seed (rad per frame) from the
    rotor and bush outlines along theta_0 + k dtheta, dtheta = 6 rpm / frame rate.
    ``nominal`` (crank mode "nominal"): no outline fit -- the crank angle is k dtheta from 0 and
    the image centre row a provisional y = 0 (the edge chain sets y from the groove stroke)."""

    fps = s["frame_rate_fps"]
    if not fps:
        raise SystemExit(
            'registration "vane" needs the camera frame rate: set frame_rate_fps in settings.json'
        )
    h, w = images[0].shape
    every = max(1, len(images) // 60)
    median = np.median(np.array(images[::every], np.float32), axis=0)
    vane = RG.vane_edges(median, float(s["scale_um_per_px"]) * 1e-3)
    sc = vane.scale_mm
    wy = WINDOW_XY_MM[1]
    centre_row = float(s["window_centre_px"][1]) if s["window_centre_px"] else 0.5 * (h - 1)
    step = 6.0 * rpm / float(fps)
    if nominal:
        print(
            f"  vane flanks at col {vane.left_px:.1f} / {vane.right_px:.1f}; crank angle nominal "
            f"{step:.3f} deg/frame from 0 (no outline fit)",
            flush=True,
        )
        cam = Camera(
            scale_mm=sc,
            width=w,
            height=h,
            x0=-(vane.centre_px - w / 2 + 0.5) * sc,
            y0=WINDOW_XY_MM[1] + (centre_row - h / 2 + 0.5) * sc,
            window_r=float(s["window_radius_mm"]),
            window_x=WINDOW_XY_MM[0],
            window_y=WINDOW_XY_MM[1],
        )
        lines = [
            f"registration     vane: flanks col {vane.left_px:.1f} / {vane.right_px:.1f} "
            f"({vane.rows} row bands), tilt {vane.tilt_deg:+.2f} deg",
            f"crank angle      nominal: frame 0 = 0 deg, {step:.3f} deg/frame = 6 x {rpm} rpm "
            f"(case folder) / {fps} fps; no model (constant speed assumed)",
        ]
        if abs(vane.tilt_deg) > 0.3:
            lines.append(
                f"WARNING          vane tilted {vane.tilt_deg:+.2f} deg in the image: level the "
                "camera"
            )
        return cam, np.radians(step * np.arange(len(images))), lines, vane
    print(
        f"  vane flanks at col {vane.left_px:.1f} / {vane.right_px:.1f}: {sc * 1e3:.3f} um/px; "
        f"fitting the outlines ({step:.2f} deg/frame) ...",
        flush=True,
    )
    fit = RG.fit_outlines(images, vane, step, centre_row + wy / sc)
    cam = Camera(
        scale_mm=sc,
        width=w,
        height=h,
        x0=-(vane.centre_px - w / 2 + 0.5) * sc,
        y0=(fit.row_y0_px - h / 2 + 0.5) * sc,
        window_r=float(s["window_radius_mm"]),
        window_x=WINDOW_XY_MM[0],
        window_y=wy,
    )
    lines = [
        f"registration     vane: flanks col {vane.left_px:.1f} / {vane.right_px:.1f} "
        f"({vane.rows} row bands), {sc * 1e3:.3f} um/px (data sheet {s['scale_um_per_px']}), "
        f"tilt {vane.tilt_deg:+.2f} deg",
        f"crank seed       outline fit: theta_0 {fit.theta0_deg:.2f} deg, speed "
        f"{fit.speed_factor:.4f} x {rpm} = {fit.speed_factor * rpm:.0f} rpm, direction "
        f"{'as CAD' if fit.direction > 0 else 'MIRRORED'}, "
        f"score {fit.score:.2f} (other direction {fit.score_mirror:.2f}), window centre row "
        f"{fit.row_y0_px - wy / sc:.1f}",
    ]
    if fit.direction < 0:
        lines.append(
            "WARNING          the image is the mirror of the CAD view: set flip_left_right "
            "(suction and discharge bush would be swapped)"
        )
    if abs(vane.tilt_deg) > 0.3:
        lines.append(
            f"WARNING          vane tilted {vane.tilt_deg:+.2f} deg in the image: level the camera"
        )
    if fit.score < 1.5 or fit.score < 1.15 * fit.score_mirror:
        lines.append("WARNING          weak outline fit: check the crank angle plot")
    return cam, np.radians(fit.theta_deg), lines, vane


def _write_table(stem: Path, title: str, names: list[str], rows: list[list]) -> None:
    with stem.with_suffix(".csv").open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(names)
        w.writerows(rows)
    with stem.with_suffix(".dat").open("w", encoding="utf-8") as fh:
        fh.write(f'TITLE = "{title}"\n')
        fh.write("VARIABLES = " + " ".join(f'"{n}"' for n in names) + "\n")
        fh.write(f'ZONE T="{stem.name}", I={len(rows)}, DATAPACKING=POINT\n')
        for r in rows:
            fh.write(" ".join(f"{v:.6e}" if isinstance(v, float) else str(v) for v in r) + "\n")


def _read_table(path: Path) -> dict[str, np.ndarray]:
    with Path(path).open(encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def _pyplot():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    return plt


def _theta_plot(
    path: Path,
    theta_deg: np.ndarray,
    measured: np.ndarray,
    model_curves: dict[int, np.ndarray],
    model_theta_deg: np.ndarray,
    case_rpm: int | None,
    title: str,
    ylabel: str,
) -> None:
    """One quantity against crank angle: measured points and, when given, one black line per
    model speed (case speed heavier). Legend above the axes so it never covers the curves."""

    plt = _pyplot()
    o = np.argsort(theta_deg)
    styles = ("-", "--", ":", "-.")
    fig, ax = plt.subplots(figsize=(5.0, 3.4))
    for j, (rpm, curve) in enumerate(sorted(model_curves.items())):
        ax.plot(
            model_theta_deg,
            curve,
            color="#000000",
            ls=styles[j % len(styles)],
            lw=1.6 if rpm == case_rpm else 0.9,
            label=f"모델 {rpm} rpm" + (" (시험 회전수)" if rpm == case_rpm else ""),
        )
    ax.plot(theta_deg[o], measured[o], "o", ms=3, color="#c0392b", label="측정값")
    ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
    ax.set_ylabel(ylabel, fontfamily="Malgun Gothic")
    ax.set_title(title, fontfamily="Malgun Gothic", fontsize=10, pad=24)
    ax.set_xlim(0, 360)
    ax.legend(
        prop={"family": "Malgun Gothic", "size": 7},
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=len(model_curves) + 1,
        frameon=False,
        handlelength=2.2,
    )
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def _crank_plot(out: Path, crank: dict) -> None:
    plt = _pyplot()
    fig, ax = plt.subplots(figsize=(5.0, 3.0))
    for name, th in crank.items():
        ax.plot(np.arange(len(th)), th, lw=1.0, label=name)
    ax.set_xlabel("프레임 번호", fontfamily="Malgun Gothic")
    ax.set_ylabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
    ax.legend(prop={"family": "Malgun Gothic", "size": 8})
    fig.tight_layout()
    fig.savefig(out / "crank_angle.png", dpi=150)
    plt.close(fig)


def _case_rpm(s: dict, rpm: int | None) -> int:
    rpm = int(rpm if rpm is not None else s["model_rpm"])
    if rpm not in T.available_rpms():
        raise SystemExit(f"no model orbit at {rpm} rpm; bundled: {T.available_rpms()}")
    return rpm


def measure(
    input_dir: Path, output_root: Path, settings_path: Path | None = None, rpm: int | None = None
) -> Path:
    """Images -> crank angle, 9 DOF and the four measured clearances (no model comparison).
    ``rpm`` (default: setting ``model_rpm``) is the test speed; its model anchors frame 0."""

    s = load_settings(settings_path, input_dir)
    if s.get("shape_file"):  # relative to the settings file (the kit folder)
        sp = Path(s["shape_file"])
        if not sp.is_absolute() and settings_path is not None:
            sp = Path(settings_path).resolve().parent / sp
        s["shape_file"] = str(sp)
    case = _case_rpm(s, rpm)
    files = frame_files(Path(input_dir), s)
    if len(files) < 3:
        raise SystemExit(f"{input_dir}: fewer than 3 image files")
    t0 = time.time()
    tracker = s["tracker"]
    inset = dict(_inset_defaults(), **(s.get("edge_inset_mm") or {}))
    out = R.new_dir(
        output_root,
        R.name(
            "measure",
            len(files),
            tracker,
            R.inset_tag(inset) if tracker == "edges" else None,
            "sides"
            if tracker == "edges" and s.get("groove_side_fit") and s.get("shape_file")
            else None,
        ),
    )
    print(f"[{case} rpm] {len(files)} frames from {input_dir}", flush=True)
    images = [read_frame(p, s) for p in files]
    mode = s["crank_mode"]
    T.select_orbit(case)  # before the registration: the outline fit draws this speed's model
    seed, reg_lines = None, []
    if s["registration"] == "vane":
        cam, seed, reg_lines, vane = vane_registration(images, s, case, nominal=mode == "nominal")
    else:
        cam = camera_for(images[0], s)
    if mode in ("outline", "nominal") and seed is None:
        raise SystemExit(f'crank_mode "{mode}" needs registration "vane"')
    if mode == "nominal" and s["tracker"] != "edges":
        raise SystemExit('crank_mode "nominal" needs tracker "edges"')
    if s["tracker"] == "edges":
        if seed is None:
            raise SystemExit('tracker "edges" needs registration "vane"')
        return _measure_edges(
            out, s, case, input_dir, files, images, cam, vane, seed, reg_lines, t0
        )
    settings = Settings(patch_px=int(s["patch_px"]), patches_per_body=int(s["patches_per_body"]))

    def progress(k: int) -> None:
        if k % 20 == 0 or k == len(images) - 1:
            print(f"  tracking frame {k + 1}/{len(images)}", flush=True)

    an = analyse(
        images,
        cam,
        lambda th0: T.frame_from_dof(th0, T.model_dof(th0)).poses,
        settings,
        crank="frame",
        saturation=254.5,
        on_frame=progress,
        tracker=s["tracker"],
        seed_angles=seed,
        registration_scale=cam.scale_mm if seed is not None else None,
    )
    theta = an.theta_modes[mode]
    est = an.est_modes[mode]
    th_deg = np.degrees(theta)
    _write_table(
        out / "crank_angle",
        "Crank angle per frame: image seed (dark silhouette, or outline fit with registration "
        "vane) and from the measured roller centre",
        ["frame", "theta_seed_deg", "theta_frame_deg", "theta_constant_deg"],
        [
            [i, float(np.degrees(a)), float(np.degrees(b)), float(np.degrees(c))]
            for i, (a, b, c) in enumerate(
                zip(
                    an.theta_image, an.theta_modes["frame"], an.theta_modes["constant"], strict=True
                )
            )
        ],
    )
    _write_table(
        out / "dof_9",
        f"9 DOF per frame (crank angle mode: {mode}); um and urad",
        ["frame", "theta_deg"] + [n for n, _ in DOF_LABELS],
        [
            [i, float(th_deg[i])] + [float(est[i, j] * f) for j, (_, f) in enumerate(DOF_LABELS)]
            for i in range(len(est))
        ],
    )
    gm = {k: [] for k in GAPS}
    for th, d in zip(theta, est, strict=True):
        a = G.gaps(float(th), d)
        for k in GAPS:
            gm[k].append(a[k])
    _write_table(
        out / "clearance_4",
        "Measured minimum clearance of the four bush films (um)",
        ["frame", "theta_deg"] + [f"{k[:-3]}_meas_um" for k in GAPS],
        [[i, float(th_deg[i])] + [float(gm[k][i]) for k in GAPS] for i in range(len(theta))],
    )
    for k in GAPS:
        _theta_plot(
            out / f"clearance_{k[:-3]}.png",
            np.mod(th_deg, 360.0),
            np.asarray(gm[k]),
            {},
            np.array([]),
            None,
            GAP_TITLES[k],
            r"최소 간극 ($\mu$m)",
        )
    _crank_plot(
        out,
        {
            ("윤곽 맞춤" if seed is not None else "실루엣"): np.degrees(np.unwrap(an.theta_image)),
            "프레임별 (롤러 중심)": np.degrees(np.unwrap(an.theta_modes["frame"])),
            "등속 맞춤": np.degrees(np.unwrap(an.theta_modes["constant"])),
        },
    )
    turns = np.ptp(np.unwrap(theta)) / (2 * np.pi)
    kept = {b: float(np.mean([st[b]["kept"] for st in an.stats[1:]])) for b in ("C", "BS", "BD")}
    step = np.median(np.diff(np.degrees(np.unwrap(theta))))
    lines = [
        f"test case        {case} rpm",
        f"input            {Path(input_dir).resolve()}",
        f"frames           {len(images)} ({files[0].name} ... {files[-1].name})",
        f"image            {images[0].shape[1]} x {images[0].shape[0]} px",
        f"window centre    col {cam.width / 2 - 0.5 - cam.x0 / cam.scale_mm:.1f}, "
        f"row {cam.height / 2 - 0.5 + (cam.y0 - 29.0) / cam.scale_mm:.1f} px",
        *reg_lines,
        f"crank angle mode {mode}",
        f"crank step       {step:.3f} deg/frame, {turns:.2f} revolutions",
        f"scale            data sheet {s['scale_um_per_px']:.3f}, "
        f"bush width {an.scale_provisional * 1e3:.3f}, final {an.scale_final * 1e3:.4f} um/px "
        f"({'vane' if seed is not None else 'orbit radius' if an.scale_orbit else 'bush width'})",
        *_tracking_lines(s["tracker"], an.stats, kept),
        f"frame-0 anchor   {case} rpm model state at theta = {th_deg[0] % 360:.2f} deg",
        f"elapsed          {time.time() - t0:.0f} s",
    ]
    if s["frame_rate_fps"]:
        rpm_meas = step * float(s["frame_rate_fps"]) / 6.0  # deg/frame * frame/s * 60/360
        lines.insert(-1, f"measured speed   {rpm_meas:.0f} rpm (crank step x frame rate)")
        if abs(rpm_meas - case) > 0.1 * case:
            nearest = min(T.available_rpms(), key=lambda r: abs(r - rpm_meas))
            lines.append(
                f"WARNING          measured {rpm_meas:.0f} rpm is far from the case speed "
                f"{case} rpm; nearest model {nearest} rpm -- check the folder and the frame rate"
            )
    if s["tracker"] != "dense" and min(kept.values()) < 3:
        lines.append("WARNING          fewer than 3 patches kept on some body: check glare / focus")
    if an.scale_orbit is None:
        lines.append("WARNING          record covers < 240 deg: scale from the bush width only")
    (out / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    R.record(
        out,
        "measure",
        t0,
        {"rpm": case},
        s,
        frames=len(images),
        scale_um=an.scale_final * 1e3,
        gaps=R.medians(out / "clearance_4.csv"),
        note=f"추적 {s['tracker']}",
    )
    print("\n".join(lines), flush=True)
    print(f"results in {out}", flush=True)
    return out


def _inset_defaults() -> dict:
    from bench.pipeline import edges as E

    return dict(E.DEFAULT_INSET_MM)


def _measure_edges(
    out: Path,
    s: dict,
    case: int,
    input_dir: Path,
    files: list[Path],
    images: list[np.ndarray],
    cam: Camera,
    vane: RG.VaneEdges,
    seed: np.ndarray,
    reg_lines: list[str],
    t0: float,
) -> Path:
    """Setting ``tracker: "edges"`` (bench/pipeline/edges.py): every frame's bodies fitted to
    the visible end-face edges, the way the manual contours are marked."""

    from bench.pipeline import edges as E
    from bench.pipeline import shapes as SH

    sh = SH.load(Path(s["shape_file"])) if s.get("shape_file") else None

    def gaps_of(t, d):
        return SH.gaps(t, d, sh) if sh is not None else G.gaps(t, d)

    def progress(k: int) -> None:
        if k % 20 == 0 or k == len(images) - 1:
            print(f"  fitting frame {k + 1}/{len(images)}", flush=True)

    er = E.run(
        images,
        cam,
        vane.tilt_deg,
        (vane.left_px, vane.right_px),
        seed,
        s.get("edge_inset_mm"),
        on_frame=progress,
        nominal=s["crank_mode"] == "nominal",
        shapes=sh,
        side_fit=bool(s.get("groove_side_fit")),
    )
    theta, est = er.theta, er.dof
    sf = er.side_fit
    if sf is not None:
        sh = er.shapes  # with the groove side arcs of this record
    th_deg = np.degrees(theta)
    _write_table(
        out / "crank_angle",
        "Crank angle per frame: outline-fit seed (constant speed), edge scan, final (groove "
        "centre on the model path, linear + 3 harmonics)",
        ["frame", "theta_seed_deg", "theta_edges_deg", "theta_deg"],
        [
            [i, float(np.degrees(a)), float(np.degrees(b)), float(np.degrees(c) % 360.0)]
            for i, (a, b, c) in enumerate(zip(seed, er.theta_raw, theta, strict=True))
        ],
    )
    _write_table(
        out / "dof_9",
        "9 DOF per frame (edge fits, rotor attitude = model); um and urad",
        ["frame", "theta_deg"] + [n for n, _ in DOF_LABELS],
        [
            [i, float(th_deg[i] % 360.0)]
            + [float(est[i, j] * f) for j, (_, f) in enumerate(DOF_LABELS)]
            for i in range(len(est))
        ],
    )
    gm = [gaps_of(float(t), d) for t, d in zip(theta, est, strict=True)]
    if sf is not None:  # the groove side arc of a curved film not seen: that gap not measured
        for g, a, b in zip(gm, sf["seen"]["BS"], sf["seen"]["BD"], strict=True):
            if not a:
                g["in_curved_um"] = float("nan")
            if not b:
                g["out_curved_um"] = float("nan")
        _write_table(
            out / "groove_sides",
            "Groove side arcs per frame, each placed alone on the edges: shift from the shape "
            "file's place (um, world) and edge response (grey levels / px); seen 1 = response >= "
            f"{E.GROOVE_WEAK} x the record median of the stronger side (else that curved clearance "
            "is not measured)",
            [
                "frame",
                "S_dx_um",
                "S_dy_um",
                "S_resp",
                "S_seen",
                "D_dx_um",
                "D_dy_um",
                "D_resp",
                "D_seen",
            ],
            [
                [i]
                + [
                    v
                    for b in ("BS", "BD")
                    for v in (
                        1e3 * float(sf["shift"][b][i, 0]),
                        1e3 * float(sf["shift"][b][i, 1]),
                        float(sf["resp"][b][i]),
                        int(sf["seen"][b][i]),
                    )
                ]
                for i in range(len(gm))
            ],
        )
    _write_table(
        out / "clearance_4",
        "Measured minimum clearance of the four bush films (um)",
        ["frame", "theta_deg"] + [f"{k[:-3]}_meas_um" for k in GAPS],
        [[i, float(th_deg[i] % 360.0)] + [float(g[k]) for k in GAPS] for i, g in enumerate(gm)],
    )
    for k in GAPS:
        _theta_plot(
            out / f"clearance_{k[:-3]}.png",
            np.mod(th_deg, 360.0),
            np.array([g[k] for g in gm]),
            {},
            np.array([]),
            None,
            GAP_TITLES[k],
            r"최소 간극 ($\mu$m)",
        )
    _crank_plot(
        out,
        {
            "윤곽 맞춤 (등속)": np.degrees(np.unwrap(seed)),
            "가장자리 탐색": np.degrees(np.unwrap(er.theta_raw)),
            "최종": np.degrees(np.unwrap(theta)),
        },
    )
    film_profile_gifs(
        out, np.arange(len(theta)), theta, est, case, model=bool(s["compare_model"]), shapes=sh
    )
    E.overlay(out / "fit", files, images, er)
    step = np.diff(np.degrees(np.unwrap(theta)))
    resp = {b: np.array([st[b] for st in er.stats]) for b in ("groove", "BS", "BD")}
    cvane = np.array([0.5 * (v.left_px + v.right_px) for v in er.vane_frames])
    wvane = np.array([v.width_px for v in er.vane_frames])
    rvane = np.array([v.rms_px for v in er.vane_frames])
    ins = dict(E.DEFAULT_INSET_MM, **(s.get("edge_inset_mm") or {}))
    lines = [
        f"test case        {case} rpm",
        f"input            {Path(input_dir).resolve()}",
        f"frames           {len(images)} ({files[0].name} ... {files[-1].name})",
        f"image            {images[0].shape[1]} x {images[0].shape[0]} px",
        *reg_lines,
        f"levelled         each frame rotated by its own vane tilt: mean {er.tilt_deg:+.3f} deg, "
        f"SD {np.std(er.tilts):.3f} deg",
        f"vane per frame   centre col SD {np.std(cvane):.2f} px, range {np.ptp(cvane):.2f} px "
        f"(camera motion, removed: bodies measured on each frame's vane); width "
        f"{np.std(wvane):.2f} px SD, flank RMS {np.median(rvane):.2f} px",
        f"vane visible     cols {er.vane.left_px:.1f} / {er.vane.right_px:.1f} "
        f"({er.vane.width_px:.1f} px, dark-gap edge q = 0.3) + inset {ins['vane']:.3f} mm "
        "each side",
        f"scale            {er.cam.scale_mm * 1e3:.3f} um/px (mean vane visible width + inset)"
        + (
            f"; groove stroke check {er.stroke_scale_mm * 1e3:.3f} um/px"
            if er.stroke_scale_mm
            else ""
        ),
        "edge inset       " + ", ".join(f"{k} {v:.3f} mm" for k, v in ins.items()),
        "shapes           "
        + (
            f"measured ({Path(s['shape_file']).name}: {sh.source}); clearances from these shapes"
            if sh is not None
            else "CAD outlines; clearances by the code's film definitions (bench/pipeline/gap.py)"
        ),
        *(
            [
                f"groove sides     placed on this record ({b}: seen in {sf['used'][b]} / {len(gm)} "
                f"frames, offset dx {sf['groove'][b]['dx']:+.3f} dy {sf['groove'][b]['dy']:+.3f} "
                f"mm, "
                f"file {sf['file'][b]['dx']:+.3f} / {sf['file'][b]['dy']:+.3f}"
                + ("" if sf["used"][b] >= E.GROOVE_SIDE_MIN_FRAMES else "; too few, file kept")
                + ")"
                for b in ("BS", "BD")
            ]
            if sf is not None
            else []
        ),
        "tracking         edges (bench/pipeline/edges.py): edge response median groove "
        f"{np.median(resp['groove']):.2f}, suction {np.median(resp['BS']):.2f}, discharge "
        f"{np.median(resp['BD']):.2f} (grey levels / px)",
        f"crank step       {step.min():.2f} - {step.max():.2f} deg/frame (mean {step.mean():.2f}), "
        f"{np.ptp(np.unwrap(theta)) / (2 * np.pi):.2f} revolutions",
    ]
    if s["frame_rate_fps"]:
        lines.append(
            f"measured speed   {step.mean() * float(s['frame_rate_fps']) / 6.0:.0f} rpm "
            f"(mean step x frame rate {s['frame_rate_fps']})"
        )
    for k in GAPS:
        v = np.array([g[k] for g in gm])
        ok = np.isfinite(v)
        lines.append(
            f"{k[:-3]:<17}min clearance median {np.median(v[ok]):7.1f} um, range "
            f"{v[ok].min():.1f} .. {v[ok].max():.1f}"
            + ("" if ok.all() else f" ({ok.sum()} / {len(v)} frames measured)")
            if ok.any()
            else f"{k[:-3]:<17}not measured (groove side arc not seen)"
        )
    lines += [
        "NOTE             the edges are the chamfer boundaries 0.1 - 0.2 mm inside the true",
        "                 contours; the clearance LEVEL rests on the insets and the scale",
        "                 (tens of um); the variation over the cycle is what is resolved.",
        f"elapsed          {time.time() - t0:.0f} s",
    ]
    (out / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    R.record(
        out,
        "measure",
        t0,
        {"rpm": case},
        s,
        frames=len(images),
        inset=ins,
        scale_um=er.cam.scale_mm * 1e3,
        gaps={k[:-3]: float(np.nanmedian([g[k] for g in gm])) for k in GAPS},
        note="추적 edges, 프레임별 베인 기준 (어두운 경계 q=0.3)",
    )
    print("\n".join(lines), flush=True)
    print(f"results in {out}", flush=True)
    return out


def _tracking_lines(tracker: str, stats: list, kept: dict) -> list[str]:
    if tracker != "dense":
        return [
            f"patches kept     roller {kept['C']:.1f}, suction bush {kept['BS']:.1f}, "
            f"discharge bush {kept['BD']:.1f} (mean)"
        ]
    z = {b: np.array([st[b]["zncc"] for st in stats[1:]]) for b in ("C", "BS", "BD")}
    dev = {b: np.array([st[b]["outline_dev_px"] for st in stats[1:]]) for b in ("BS", "BD")}
    rs = {b: sum(bool(st[b]["restarted"]) for st in stats[1:]) for b in ("BS", "BD")}
    out = [
        "tracking         dense texture (bench/pipeline/dense.py): samples / ZNCC median, min",
        *(
            f"  {name:<15}{kept[b]:8.0f} / {np.median(z[b]):.3f}, {z[b].min():.3f}"
            for b, name in (("C", "roller"), ("BS", "suction bush"), ("BD", "discharge bush"))
        ),
        "outline check    texture pose vs CAD outline fit, median / max px: suction "
        f"{np.nanmedian(dev['BS']):.1f} / {np.nanmax(dev['BS']):.1f}, discharge "
        f"{np.nanmedian(dev['BD']):.1f} / {np.nanmax(dev['BD']):.1f}; restarts from the outline "
        f"{rs['BS']} / {rs['BD']}",
    ]
    if min(np.median(v) for v in z.values()) < 0.7:
        out.append("WARNING          texture match weak (ZNCC median < 0.7) on some body")
    return out


def _rms(a: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.square(a))))


def _compared(theta: np.ndarray, dof_mm: np.ndarray) -> dict[str, np.ndarray]:
    """The nine compared quantities per frame (um, urad): the rotor DOF and the piece
    attitudes as measured, the piece centres relative to the groove centre O_h."""

    q = {n: dof_mm[:, j] * f for j, (n, f) in enumerate(DOF_LABELS)}
    og = np.array([T.groove_centre_mm(float(t), d) for t, d in zip(theta, dof_mm, strict=True)])
    rel = {}
    for side, ix, iy in PIECE_REL:
        rel[f"x{side}_rel_um"] = (dof_mm[:, ix] - og[:, 0]) * 1e3
        rel[f"y{side}_rel_um"] = (dof_mm[:, iy] - og[:, 1]) * 1e3
    return {
        "e_cx_um": q["e_cx_um"],
        "e_cy_um": q["e_cy_um"],
        "dphi_r_urad": q["dphi_r_urad"],
        "xs_rel_um": rel["xs_rel_um"],
        "ys_rel_um": rel["ys_rel_um"],
        "phi_s_urad": q["phi_s_urad"],
        "xd_rel_um": rel["xd_rel_um"],
        "yd_rel_um": rel["yd_rel_um"],
        "phi_d_urad": q["phi_d_urad"],
    }


def compare(run_dir: Path, settings_path: Path | None = None, rpm: int | None = None) -> Path:
    """A measurement (``measure`` output) against the model at the measured crank angles."""

    run_dir = Path(run_dir)
    s = load_settings(settings_path)
    if (run_dir / "settings_used.json").exists():
        s.update(json.loads((run_dir / "settings_used.json").read_text(encoding="utf-8")))
    if rpm is None and (run_dir / "case.json").exists():
        rpm = json.loads((run_dir / "case.json").read_text(encoding="utf-8"))["rpm"]
    case = _case_rpm(s, rpm)
    rpms = T.available_rpms()
    out = run_dir / "compare"
    out.mkdir(exist_ok=True)
    dof = _read_table(run_dir / "dof_9.csv")
    gap = _read_table(run_dir / "clearance_4.csv")
    theta = np.radians(dof["theta_deg"])
    th_deg = np.mod(dof["theta_deg"], 360.0)
    frame = dof["frame"].astype(int)
    meas_gap = {k: gap[f"{k[:-3]}_meas_um"] for k in GAPS}
    meas_dof = {n: dof[n] for n, _ in DOF_LABELS}
    # model at the measured crank angles, every speed
    mdof = {r: np.array([T.model_dof(float(t), r) for t in theta]) for r in rpms}
    mgap = {
        r: {
            k: np.array([G.gaps(float(t), q)[k] for t, q in zip(theta, mdof[r], strict=True)])
            for k in GAPS
        }
        for r in rpms
    }
    meas_mm = np.column_stack([meas_dof[n] / f for n, f in DOF_LABELS])
    meas_q = _compared(theta, meas_mm)
    model_q = {r: _compared(theta, mdof[r]) for r in rpms}
    qnames = list(meas_q)
    _write_table(
        out / "clearance_compare",
        f"Minimum clearance (um): measured, model at the case speed {case} rpm, measured - model, "
        "and the model at every bundled speed",
        ["frame", "theta_deg"]
        + [f"{k[:-3]}_meas_um" for k in GAPS]
        + [f"{k[:-3]}_model_um" for k in GAPS]
        + [f"{k[:-3]}_diff_um" for k in GAPS]
        + [f"{k[:-3]}_model_{r}rpm_um" for r in rpms for k in GAPS],
        [
            [int(frame[i]), float(dof["theta_deg"][i])]
            + [float(meas_gap[k][i]) for k in GAPS]
            + [float(mgap[case][k][i]) for k in GAPS]
            + [float(meas_gap[k][i] - mgap[case][k][i]) for k in GAPS]
            + [float(mgap[r][k][i]) for r in rpms for k in GAPS]
            for i in range(len(theta))
        ],
    )
    _write_table(
        out / "dof_compare",
        f"9 DOF (um, urad; piece centres relative to the groove centre O_h): measured, model at "
        f"the case speed {case} rpm, measured - model, and the model at every bundled speed",
        ["frame", "theta_deg"]
        + [f"{n}_meas" for n in qnames]
        + [f"{n}_model" for n in qnames]
        + [f"{n}_diff" for n in qnames]
        + [f"{n}_model_{r}rpm" for r in rpms for n in qnames],
        [
            [int(frame[i]), float(dof["theta_deg"][i])]
            + [float(meas_q[n][i]) for n in qnames]
            + [float(model_q[case][n][i]) for n in qnames]
            + [float(meas_q[n][i] - model_q[case][n][i]) for n in qnames]
            + [float(model_q[r][n][i]) for r in rpms for n in qnames]
            for i in range(len(theta))
        ],
    )
    # the model alone, every speed, 1 deg steps (same gap geometry as the measurement)
    grid = np.radians(np.arange(0.0, 360.0, 1.0))
    gdof = {r: np.array([T.model_dof(float(t), r) for t in grid]) for r in rpms}
    gcurve = {
        r: {
            k: np.array([G.gaps(float(t), q)[k] for t, q in zip(grid, gdof[r], strict=True)])
            for k in GAPS
        }
        for r in rpms
    }
    _write_table(
        out / "model_clearance_by_speed",
        "Model minimum clearance of the four bush films (um) vs crank angle, per speed",
        ["theta_deg"] + [f"{k[:-3]}_{r}rpm_um" for r in rpms for k in GAPS],
        [
            [float(np.degrees(t))] + [float(gcurve[r][k][j]) for r in rpms for k in GAPS]
            for j, t in enumerate(grid)
        ],
    )
    grid_deg = np.degrees(grid)
    for k in GAPS:
        _theta_plot(
            out / f"clearance_{k[:-3]}.png",
            th_deg,
            meas_gap[k],
            {r: gcurve[r][k] for r in rpms},
            grid_deg,
            case,
            GAP_TITLES[k],
            r"최소 간극 ($\mu$m)",
        )
    grid_q = {r: _compared(grid, gdof[r]) for r in rpms}
    for n in qnames:
        title, ylabel = (DOF_TITLES | REL_TITLES)[n]
        _theta_plot(
            out / f"dof_{n.rsplit('_', 1)[0]}.png",
            th_deg,
            meas_q[n],
            {r: grid_q[r][n] for r in rpms},
            grid_deg,
            case,
            title,
            ylabel,
        )
    # phase average over revolutions
    turns = np.ptp(np.unwrap(theta)) / (2 * np.pi)
    if turns > 1.05:
        w = float(s["phase_bin_deg"])
        bins = np.floor(th_deg / w).astype(int)
        rows = []
        for b in np.unique(bins):
            sel = bins == b
            tc = np.radians((b + 0.5) * w)
            rows.append(
                [float((b + 0.5) * w), int(sel.sum())]
                + [float(np.mean(meas_dof[n][sel])) for n, _ in DOF_LABELS]
                + [float(np.mean(meas_gap[k][sel])) for k in GAPS]
                + [float(G.gaps(tc, T.model_dof(tc, r))[k]) for r in rpms for k in GAPS]
            )
        _write_table(
            out / "phase_average",
            f"Phase average over {turns:.1f} revolutions, {w:g} deg bins; model at the bin centre",
            ["theta_deg", "K"]
            + [n for n, _ in DOF_LABELS]
            + [f"{k[:-3]}_meas_um" for k in GAPS]
            + [f"{k[:-3]}_model_{r}rpm_um" for r in rpms for k in GAPS],
            rows,
        )
    lines = [
        f"measurement      {run_dir.resolve()}",
        f"test case        {case} rpm; model R22 SEER A, POE VG32 median 75 degC",
        f"frames           {len(theta)}, {turns:.2f} revolutions",
        "",
        "RMS of (measured - model) over the frames, per model speed",
        f"  {'quantity':<16}" + "".join(f"{str(r) + ' rpm':>12}" for r in rpms) + "   unit",
    ]
    for k in GAPS:
        lines.append(
            f"  {k[:-3]:<16}"
            + "".join(f"{_rms(meas_gap[k] - mgap[r][k]):12.3f}" for r in rpms)
            + "   um"
        )
    for n in qnames:
        unit = n.rsplit("_", 1)[1]
        name = n.rsplit("_", 1)[0]
        lines.append(
            f"  {name:<16}"
            + "".join(f"{_rms(meas_q[n] - model_q[r][n]):12.3f}" for r in rpms)
            + f"   {unit}"
        )
    best = min(rpms, key=lambda r: sum(_rms(meas_gap[k] - mgap[r][k]) for k in GAPS))
    lines += [
        "",
        f"closest model (sum of clearance RMS): {best} rpm"
        + ("" if best == case else f"  -- NOTE differs from the case speed {case} rpm"),
        "Notes: xs_rel ... yd_rel are the piece centres relative to the groove centre O_h.",
        "       frame 0 is set to the case-speed model, so its difference is zero by construction.",
        "       crank_mode 'frame' absorbs the tangential part of e_c into the crank angle.",
        "       Flat clearances (~1.2 um) are below the bench-validated range (>= 10 um).",
    ]
    (out / "compare_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines), flush=True)
    film_profile_gifs(out, frame, theta, meas_mm, case)
    print(f"comparison in {out}", flush=True)
    return out


#: (film, x label, colour) of the whole-film GIFs -- the deck's p.23 profile panels
FILMS = (
    ("in_curved", r"$\beta$ (deg, 챔버 쪽 +)", "#2b6cb0"),
    ("in_flat", r"$s$ (mm, 챔버 쪽 +)", "#2b6cb0"),
    ("out_curved", r"$\beta$ (deg, 챔버 쪽 +)", "#c05a1a"),
    ("out_flat", r"$s$ (mm, 챔버 쪽 +)", "#c05a1a"),
)
FILM_TITLES = {
    "in_curved": "흡입 부시 곡면 간극",
    "in_flat": "흡입 부시 평면 간극",
    "out_curved": "토출 부시 곡면 간극",
    "out_flat": "토출 부시 평면 간극",
}
GIF_FRAME_MS = 120


def film_profile_gifs(
    out: Path,
    frame: np.ndarray,
    theta: np.ndarray,
    meas_mm: np.ndarray,
    case: int,
    model: bool = True,
    label: str = "측정",
    shapes=None,
) -> list[Path]:
    """Whole-film clearance per frame, as the deck's p.23 GIFs: h(beta) on the curved films,
    h(s) on the flat films (bench.pipeline.gap.profiles), measured and the case-speed model at
    the measured crank angle (``model`` False: measured only, the model column NaN); one GIF and
    one table (film_profile_<film>.csv/.dat) per film. ``shapes``: the measured profile from
    the measured part shapes (bench/pipeline/shapes.py); the model's stays the code's."""

    from PIL import Image

    plt = _pyplot()
    if shapes is not None:
        from bench.pipeline import shapes as SH

        meas = [SH.profiles(float(t), d, shapes) for t, d in zip(theta, meas_mm, strict=True)]
    else:
        meas = [G.profiles(float(t), d) for t, d in zip(theta, meas_mm, strict=True)]
    model_p = [G.profiles(float(t), T.model_dof(float(t), case)) for t in theta]
    paths = []
    for film, xlabel, colour in FILMS:
        coord = "beta_deg" if film.endswith("curved") else "s_mm"
        rows = []
        for i, (pm, po) in enumerate(zip(meas, model_p, strict=True)):
            x, hm = pm[film]
            ho = np.interp(x, *po[film]) if model else np.full_like(x, np.nan)
            rows += [
                [int(frame[i]), float(np.degrees(theta[i]) % 360.0), float(a), float(b), float(c)]
                for a, b, c in zip(x, hm, ho, strict=True)
            ]
        _write_table(
            out / f"film_profile_{film}",
            f"{FILM_TITLES[film]} along the film per frame (um): measured, model {case} rpm",
            ["frame", "theta_deg", coord, "h_meas_um", "h_model_um"],
            rows,
        )
        allh = np.array([[r[3], r[4]] for r in rows])
        allh = allh[np.isfinite(allh)]
        lo = min(-1.0, float(np.percentile(allh, 0.5)))
        hi = max(1.0, float(np.percentile(allh, 99.5))) * 1.05
        both = meas + model_p if model else meas
        xmin = min(float(p[film][0].min()) for p in both)
        xmax = max(float(p[film][0].max()) for p in both)
        images = []
        for i, (pm, po) in enumerate(zip(meas, model_p, strict=True)):
            fig, ax = plt.subplots(figsize=(4.6, 2.9))
            ax.axhline(0.0, color="#000000", lw=0.6)
            if model:
                ax.plot(*po[film], color="#555555", lw=1.2, ls="--", label=f"모델 {case} rpm")
            ax.plot(*pm[film], color=colour, lw=1.6, label=label)
            ax.set_xlim(xmin, xmax)
            ax.set_ylim(lo, hi)
            ax.set_xlabel(xlabel, fontfamily="Malgun Gothic", fontsize=10)
            ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=10)
            ax.tick_params(labelsize=9)
            ax.set_title(
                f"{FILM_TITLES[film]}   "
                + r"$\theta$"
                + f" = {np.degrees(theta[i]) % 360.0:5.1f}°   (프레임 {int(frame[i])})",
                fontfamily="Malgun Gothic",
                fontsize=9,
                pad=22,
            )
            # legend above the axes, never over the curves
            ax.legend(
                loc="lower center",
                bbox_to_anchor=(0.5, 1.0),
                ncol=2 if model else 1,
                frameon=False,
                prop={"family": "Malgun Gothic", "size": 8},
            )
            fig.tight_layout()
            fig.canvas.draw()
            images.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]))
            plt.close(fig)
        gif = out / f"film_profile_{film}.gif"
        pal = [im.convert("P", palette=Image.ADAPTIVE, colors=64) for im in images]
        pal[0].save(gif, save_all=True, append_images=pal[1:], duration=GIF_FRAME_MS, loop=0)
        paths.append(gif)
    print(f"  whole-film GIFs: {', '.join(p.name for p in paths)}", flush=True)
    return paths


def run(input_dir: Path, output_root: Path, settings_path: Path | None = None) -> Path:
    """Both steps on one record (the self test's route); returns the measurement folder."""

    out = measure(input_dir, output_root, settings_path)
    compare(out, settings_path)
    return out


def case_folders(
    root: Path, only: list[str] | None = None, results: bool = False
) -> list[tuple[str, int, Path]]:
    """(condition, rpm, folder) of every case under ``root``, at any depth: a folder holding
    at least 3 images (``results``: a folder holding a runs.txt), its speed from the folder
    names (``rpm_of``: "2700 RPM", "45Hz 2700 RPM", "30Hz (1800 rpm)"). condition = the path
    between ``root`` and the case folder ("" at the top), so the case lands at the same path
    under the results. ``only``: keep the cases whose rpm or any folder name is listed."""

    out = []
    root = Path(root)
    if not root.is_dir():
        return out
    for d in sorted(
        [root, *(q for q in root.rglob("*") if q.is_dir())],
        key=lambda q: [_natural(x) for x in q.relative_to(root).parts],
    ):
        if results:
            ok = (d / "runs.txt").exists()
        else:
            ok = sum(1 for f in d.iterdir() if f.suffix.lower() in IMAGE_EXT) >= 3
        if not ok or d == root:
            continue
        rpm = rpm_of(d, root)
        if rpm is None:
            print(f"skipped {d}: no rpm or Hz in the folder names", flush=True)
            continue
        rel = d.parent.relative_to(root).as_posix()
        out.append(("" if rel == "." else rel, rpm, d))
    if only:
        out = [c for c in out if str(c[1]) in only or set(only) & set(c[2].relative_to(root).parts)]
    return out


def _label(cond: str, rpm: int) -> str:
    return f"[{cond + ' / ' if cond else ''}{rpm} rpm]"


def measure_cases(
    bmp_root: Path, results_root: Path, settings_path: Path | None, only: list[str] | None = None
) -> list[Path]:
    """Every case folder under ``bmp_root`` (``case_folders``) that holds images -> the same
    path under ``results_root``. A case folder holding an ImageJ ``RoiSet*.zip`` of manual
    contours is analysed from those too (bench/manual.py) -> ``manual_<frames>f_<inset>``."""

    from bench import manual, tidy_results

    done = []
    for cond, r, folder in case_folders(bmp_root, only):
        s = load_settings(settings_path, folder)
        dest = Path(results_root) / cond / folder.name
        tag = _label(cond, r)
        if dest.is_dir():
            tidy_results.tidy(dest)  # folders from before the naming rule (bench/runs.py)
        if len(frame_files(folder, s)) < 3:
            print(f"{tag} skipped: no images in {folder}", flush=True)
            continue
        if r not in T.available_rpms() and int(s["model_rpm"]) not in T.available_rpms():
            print(f"{tag} skipped: no model orbit at {r} rpm ({T.available_rpms()})", flush=True)
            continue
        rpm = r if r in T.available_rpms() else int(s["model_rpm"])
        for roiset in sorted(folder.glob("RoiSet*.zip")):
            try:
                manual.run(folder, dest, s, rpm, roiset)
            except Exception as exc:  # the automatic chain still runs
                print(f"{tag} manual contours {roiset.name} failed: {exc}", flush=True)
        done.append(measure(folder, dest, settings_path, rpm))
    if not done:
        print("no case folder held images", flush=True)
    return done


def compare_cases(
    results_root: Path, settings_path: Path | None, only: list[str] | None = None
) -> list[Path]:
    """The newest measurement of every case under ``results_root`` against the model."""

    from bench import tidy_results

    done = []
    for cond, r, folder in case_folders(results_root, only, results=True):
        tag = _label(cond, r)
        tidy_results.tidy(folder)
        last = R.newest(folder, "measure", "dof_9.csv")
        if last is None:
            print(f"{tag} skipped: no measurement in {folder} (run the measure step first)")
            continue
        used = last / "settings_used.json"
        if used.exists() and not json.loads(used.read_text(encoding="utf-8")).get(
            "compare_model", True
        ):
            print(
                f"{tag} skipped: compare_model is false for this case (no model at its pressures)"
            )
            continue
        print(f"{tag} comparing {last.name}", flush=True)
        case = json.loads((last / "case.json").read_text(encoding="utf-8"))["rpm"]
        done.append(compare(last, settings_path, case))
    return done


def _opt(argv: list[str], i: int) -> Path | None:
    return Path(argv[i]) if len(argv) > i else None


def main(argv: list[str]) -> int:
    if not argv:
        print(__doc__)
        return 2
    job = argv[0]
    if job == "measure" and len(argv) >= 3:
        measure(
            Path(argv[1]), Path(argv[2]), _opt(argv, 3), int(argv[4]) if len(argv) > 4 else None
        )
    elif job == "compare" and len(argv) >= 2:
        compare(Path(argv[1]), _opt(argv, 2), int(argv[3]) if len(argv) > 3 else None)
    elif job == "measure-cases" and len(argv) >= 3:
        measure_cases(Path(argv[1]), Path(argv[2]), _opt(argv, 3), argv[4:])
    elif job == "compare-cases" and len(argv) >= 2:
        compare_cases(Path(argv[1]), _opt(argv, 2), argv[3:])
    elif len(argv) >= 2 and job not in ("measure", "compare", "measure-cases", "compare-cases"):
        run(Path(argv[0]), Path(argv[1]), _opt(argv, 2))
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
