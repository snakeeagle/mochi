"""[E] Error metrics over the baseline and the one-variable-at-a-time sweeps.

Each experiment caches its numbers in ``results/bench/cache/<name>.json``; delete a file to
re-run it. Outputs: ``results/bench/summary.csv``, ``results/bench/figs/*.png`` (one plot per
file), ``results/data/bench/*.dat`` (the numbers behind every figure), ``expected_view_*.png``.
"""

from __future__ import annotations

import csv
import json
import time
from pathlib import Path

import numpy as np

from bench import sequence as Q
from bench import truth as T
from bench.pipeline import gap as G
from bench.pipeline.calib import piece_scale
from bench.pipeline.segment import cad_labels, iou
from bench.pipeline.tracker import Settings, Tracker
from bench.render import Camera, default_textures
from bench.sensor import Sensor, expose

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "bench"
CACHE = OUT / "cache"
DAT = ROOT / "results" / "data" / "bench"
REQUIREMENT = 0.10  # C_meas error <= 10 % of C (spec section 5)
CONTACT_FRAMES = 12


def _cached(name: str, fn):
    path = CACHE / f"{name}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    t0 = time.time()
    out = fn()
    out["_seconds"] = round(time.time() - t0, 1)
    path.write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    print(f"  {name}: {out['_seconds']} s", flush=True)
    return out


# ---- helpers ------------------------------------------------------------------------------------


def contact_case(
    c_true_um: float,
    *,
    seed: int = 1,
    cam=None,
    sensor=None,
    tex=None,
    settings=None,
    theta_deg=90.0,
) -> dict:
    """B_S oscillates between two contacts C_true apart; C_meas = range of measured x_s."""

    frames = T.prescribed_frames("contact", CONTACT_FRAMES, c_true_um * 1e-3, np.radians(theta_deg))
    r = Q.run(frames, cam=cam, sensor=sensor, textures=tex, settings=settings, seed=seed)
    x_true, x_est = r.truth[:, 3] * 1e3, r.est[:, 3] * 1e3
    return {
        "c_true": c_true_um,
        "c_meas": float(np.ptp(x_est)),
        "c_err": float(np.ptp(x_est) - np.ptp(x_true)),
        "x_rms": float(np.sqrt(np.mean((x_est - x_true) ** 2))),
        "scale_err_pct": float((r.scale_final / r.scale_true - 1) * 100),
        "patches_bs": float(np.mean([s["BS"]["patches"] for s in r.stats[1:]])),
        "kept_bs": float(np.mean([s["BS"]["kept"] for s in r.stats[1:]])),
        "x_est": x_est.tolist(),
        "x_true": x_true.tolist(),
    }


def shift_case(step_px: float, n: int, sensor=None, seed: int = 1) -> dict:
    cam = Camera()
    frames = T.prescribed_frames("shift_x", n, step_px * cam.scale_mm, np.radians(90.0))
    r = Q.run(frames, cam=cam, sensor=sensor, seed=seed)
    true_px = (r.truth[:, 3] - r.truth[0, 3]) / cam.scale_mm
    est_px = (r.est[:, 3] - r.truth[0, 3]) / cam.scale_mm
    return {"true_px": true_px.tolist(), "err_px": (est_px - true_px).tolist()}


# ---- experiments --------------------------------------------------------------------------------


def baseline(step_deg: float = 5.0, uniform: bool = False) -> dict:
    frames = T.orbit_frames(step_deg)
    if uniform:  # bodies and their clearances equally bright (no visible boundary between the
        # three parts); open space around them black (DRAFT_REVIEW_v3 follow-up, 2026-10-06)
        r = Q.run(
            frames,
            keep_images=True,
            textures=default_textures(uniform_albedo=0.6),
            sensor=Sensor(gap_albedo=0.6, void_albedo=0.0),
        )
    else:
        r = Q.run(frames, keep_images=True)
    err = r.est - r.truth
    gt = [G.gaps(f.theta, f.dof) for f in frames]
    ge = [G.gaps(f.theta, d) for f, d in zip(frames, r.est, strict=True)]
    keys = ["in_curved_um", "out_curved_um", "in_flat_um", "out_flat_um"]
    gap_err = {
        k: float(np.sqrt(np.mean([(b[k] - a[k]) ** 2 for a, b in zip(gt, ge, strict=True)])))
        for k in keys
    }
    cmeas = {}
    for k in ("in_x_um", "out_x_um", "in_curved_um", "out_curved_um"):
        t = np.array([a[k] for a in gt])
        e = np.array([b[k] for b in ge])
        cmeas[k] = {
            "true": float(np.ptp(t)),
            "meas": float(np.ptp(e)),
            "err": float(np.ptp(e) - np.ptp(t)),
        }
    # contact events of the discharge curved film: first / last angle with h < 0
    th = np.degrees(r.theta)
    hc_t = np.array([a["out_curved_um"] for a in gt])
    hc_e = np.array([b["out_curved_um"] for b in ge])

    def span(h):
        idx = np.nonzero(h < 0)[0]
        return (float(th[idx[0]]), float(th[idx[-1]])) if len(idx) else (np.nan, np.nan)

    # expected views and segmentation at 0 / 90 / 180 / 270 deg
    from PIL import Image

    ious = {}
    cam = Camera()
    for ang in (0, 90, 180, 270):
        j = int(round(ang / step_deg))
        Image.fromarray(np.clip(r.images[j], 0, 255).astype(np.uint8)).save(
            OUT / f"expected_view{'_uniform' if uniform else ''}_{ang:03d}.png"
        )
        est_pose = {b: T.frame_from_dof(frames[j].theta, r.est[j]).poses[b] for b in T.BODIES}
        ious[str(ang)] = iou(cad_labels(est_pose, frames[j].theta, cam), r.labels[j])
    return {
        "theta": th.tolist(),
        "dof_rms": (np.sqrt(np.mean(err**2, axis=0))).tolist(),
        "dof_bias": err.mean(axis=0).tolist(),
        "dof_std": err.std(axis=0).tolist(),
        "err": err.tolist(),
        "truth": r.truth.tolist(),
        "gap_rms_um": gap_err,
        "c_meas": cmeas,
        "contact_true": span(hc_t),
        "contact_est": span(hc_e),
        "gaps_true": {k: [a[k] for a in gt] for k in keys},
        "gaps_est": {k: [b[k] for b in ge] for k in keys},
        "scale_true": r.scale_true,
        "scale_width": r.scale_series.tolist(),
        "scale_radius": r.radius_scale_series.tolist(),
        "scale_orbit": r.scale_orbit,
        "iou": ious,
        "patches": {b: [s[b]["patches"] for s in r.stats] for b in T.BODIES},
    }


def bias_curves() -> dict:
    out = {}
    for psf in (0.5, 1.0, 2.0, 3.0):
        out[str(psf)] = shift_case(0.05, 21, sensor=Sensor(psf_sigma_px=psf, noise=False))
    return out


def noise_sigma() -> dict:
    out = {}
    for label, fill in (("low", 0.15), ("mid", 0.55), ("high", 0.9)):
        frames = T.prescribed_frames("static", 10, 0.0)
        r = Q.run(frames, sensor=Sensor(fill=fill))
        e = (r.est - r.truth)[1:]
        out[label] = {
            "fill": fill,
            "sigma_um": (e[:, [3, 4, 6, 7]].std(axis=0) * 1e3).tolist(),
            "sigma_px": float(e[:, 3].std() * 1e3 / 21.6),
        }
    return out


def sweep(name: str) -> dict:
    """One variable at a time on the contact case (C_true = 20 um, K = 1)."""

    rows = {}
    if name == "scale":
        for s_um in (13.0, 17.0, 21.6):
            w = min(1280, int(np.ceil(22.4 / (s_um * 1e-3))))
            h = min(1024, w)
            rows[str(s_um)] = contact_case(
                20.0, cam=Camera(scale_mm=s_um * 1e-3, width=w, height=h)
            )
    elif name == "patch_size":
        for n in (32, 64, 128):
            rows[str(n)] = contact_case(20.0, settings=Settings(patch_px=n))
    elif name == "patch_count":
        for n in (3, 5, 8):
            rows[str(n)] = contact_case(20.0, settings=Settings(patches_per_body=n))
    elif name == "contrast":
        for c in (0.06, 0.18, 0.35):
            rows[str(c)] = contact_case(20.0, tex=default_textures(contrast=c))
    elif name == "lay":
        for sp in (15.0, 30.0, 60.0, 90.0):
            rows[str(sp)] = contact_case(20.0, tex=default_textures(piece_spread=sp))
    elif name == "shading":
        for sh in (0.0, 0.3, 0.6):
            rows[str(sh)] = contact_case(20.0, sensor=Sensor(shading=sh))
    elif name == "glare":
        for g in (0.0, 0.1, 0.3, 0.6):
            rows[str(g)] = contact_case(20.0, sensor=Sensor(glare_frac=g))
    elif name == "clearance":
        for c in (1.0, 3.0, 10.0, 20.0, 28.0):
            rows[str(c)] = contact_case(c)
    elif name == "psf":
        for p in (0.5, 1.0, 2.0, 3.0):
            rows[str(p)] = contact_case(20.0, sensor=Sensor(psf_sigma_px=p))
    return rows


def oil_detection() -> dict:
    """Oil-film fringes fixed in the image over 0 / 1 / 3 of the B_S patches."""

    frames = T.prescribed_frames("contact", CONTACT_FRAMES, 0.020, np.radians(90.0))
    cam = Camera()
    probe = Tracker(cam, Settings(), frames[0].poses)
    probe.step(0, np.zeros((cam.height, cam.width)), frames[0].theta, None)
    pts = np.array(
        [
            frames[0].poses["BS"].to_world(probe.sets["BS"].points[i][None])[0]
            for i in probe.sets["BS"].anchor_frame
        ]
    )
    out = {}
    for n in (0, 1, 3):
        spots = [(float(x), float(y), 0.5, 0.25) for x, y in pts[:n]]
        r = Q.run(frames, sensor=Sensor(oil_spots=spots))
        bad, good_rej, bad_rej, good = 0, 0, 0, 0
        for st in r.stats[1:]:
            s = st["BS"]
            for i in s["ids"]:
                w = np.array(s["points"][i])
                hit = any(np.hypot(w[0] - x, w[1] - y) < 0.6 for x, y, *_ in spots)
                rej = i not in s["kept_ids"]
                bad += hit
                good += not hit
                bad_rej += hit and rej
                good_rej += (not hit) and rej
        x_true, x_est = r.truth[:, 3] * 1e3, r.est[:, 3] * 1e3
        out[str(n)] = {
            "detected": bad_rej / bad if bad else np.nan,
            "false_reject": good_rej / good if good else np.nan,
            "c_err": float(np.ptp(x_est) - np.ptp(x_true)),
        }
    return out


def motion_blur() -> dict:
    frames = T.orbit_frames(5.0)[:16]
    out = {}
    for us in (0.0, 5.0, 13.0, 30.0):
        r = Q.run(frames, exposure_us=us)
        e = r.est - r.truth
        out[str(us)] = {
            "rms_um": (np.sqrt(np.mean(e[:, [0, 1, 3, 4, 6, 7]] ** 2, axis=0)) * 1e3).tolist()
        }
    return out


def rotation() -> dict:
    out = {}
    for deg in (0.0, 1.0, 3.0, 10.0):
        frames = T.prescribed_frames("rotate", 11, np.radians(deg) / 10, np.radians(90.0))
        r = Q.run(frames)
        e = r.est - r.truth
        out[str(deg)] = {
            "phi_rms_urad": float(np.sqrt(np.mean(e[:, 5] ** 2)) * 1e6),
            "xy_rms_um": float(np.sqrt(np.mean(e[:, [3, 4]] ** 2)) * 1e3),
        }
    return out


def k_cycles() -> dict:
    """Phase averaging: K repeats of the C_true = 10 um contact cycle with fresh noise."""

    runs = [contact_case(10.0, seed=s) for s in range(1, 11)]
    est = np.array([r["x_est"] for r in runs])
    out = {}
    for k in (1, 2, 5, 10):
        cm = [np.ptp(est[i : i + k].mean(axis=0)) for i in range(0, 10 - k + 1)]
        out[str(k)] = {"c_err_mean": float(np.mean(cm) - 10.0), "c_err_sd": float(np.std(cm))}
    return out


def roi_height() -> dict:
    """Patches available and bush calibration success when fps forces a shorter ROI."""

    frames = T.orbit_frames(10.0)
    tex = default_textures()
    out = {}
    for rows_px in (1024, 820, 640, 512):
        cam = Camera(height=rows_px)
        counts = {b: [] for b in T.BODIES}
        calib_ok = 0
        for fr in frames[::3]:
            img, _ = expose([fr], cam, tex, Sensor(), np.random.default_rng(1))
            tr = Tracker(cam, Settings(), fr.poses)
            for b in T.BODIES:
                ps = tr.sets[b]
                vis = tr._visible(b, fr.poses[b], ps.points, fr.poses)
                # inside the cropped sensor rows too
                w = fr.poses[b].to_world(ps.points) if b not in ("H", "F") else ps.points
                px = cam.to_pixel(w)
                inside = (px[:, 1] > tr.set.patch_px) & (px[:, 1] < rows_px - tr.set.patch_px)
                counts[b].append(int((vis & inside).sum()))
            calib_ok += piece_scale(img, fr.poses["BS"], cam) is not None
        out[str(rows_px)] = {
            "min_patches": {b: min(v) for b, v in counts.items()},
            "calib_ok_frac": calib_ok / len(frames[::3]),
        }
    return out


def orbit_accuracy(k: int = 4, step_deg: float = 5.0, uniform: bool = True) -> dict:
    """Per-crank-angle 9-DOF accuracy (DRAFT_REVIEW_v4 p.30): the production orbit recorded K
    times with fresh noise, phase-averaged per angle, compared with the truth DOF by DOF.

    Default view is the expected look of the real parts (bodies equally bright, open space
    black). Returns the truth, the K = 1 and K = k estimates per angle, and per-DOF RMS and
    bias; C_meas stays a secondary metric elsewhere."""

    frames = T.orbit_frames(step_deg)
    tex = default_textures(uniform_albedo=0.6) if uniform else None
    sensor = Sensor(gap_albedo=0.6, void_albedo=0.0) if uniform else None
    runs = [Q.run(frames, textures=tex, sensor=sensor, seed=s) for s in range(1, k + 1)]
    truth = runs[0].truth
    est = np.array([r.est for r in runs])  # (k, n_angles, 9)
    mean = est.mean(axis=0)

    def stats(e):
        d = e - truth
        return {
            "rms": np.sqrt(np.mean(d**2, axis=0)).tolist(),
            "bias": d.mean(axis=0).tolist(),
            "sd": d.std(axis=0).tolist(),
            "truth_range": np.ptp(truth, axis=0).tolist(),
        }

    return {
        "theta_deg": np.degrees(runs[0].theta).tolist(),
        "truth": truth.tolist(),
        "est_k1": est[0].tolist(),
        "est_mean": mean.tolist(),
        "k": k,
        "k1": stats(est[0]),
        "kk": stats(mean),
        "scale_err_pct": [float((r.scale_final / r.scale_true - 1) * 100) for r in runs],
        "patches": {
            b: float(np.mean([s[b]["kept"] for s in runs[0].stats[1:]])) for b in ("C", "BS", "BD")
        },
    }


# ---- crank angle from the images instead of an encoder (2026-10-13) ---------------------------


def crank_case(seed: int, ripple_deg: float = 0.0, crank: str = "frame") -> dict:
    """orbit_accuracy's view and settings (72 frames, 5 deg), but no crank angle given: the
    roller silhouette seeds it and the measured roller centre sets it (bench/pipeline/crank.py),
    and frame 0 is registered at the model state of that angle, as in the field.
    ``ripple_deg``: the frames are taken at theta_k = 5k + ripple sin(theta) deg, a once-per-
    revolution speed ripple the constant-speed mode does not know about."""

    k = np.arange(72)
    th = np.radians(5.0 * k)
    th = th + np.radians(ripple_deg) * np.sin(th)
    frames = T.orbit_frames_at(th)
    r = Q.run(
        frames,
        textures=default_textures(uniform_albedo=0.6),
        sensor=Sensor(gap_albedo=0.6, void_albedo=0.0),
        seed=seed,
        crank=crank,
    )
    return {
        "seed": seed,
        "ripple_deg": ripple_deg,
        "crank": crank,
        "theta_true_deg": np.degrees(r.theta).tolist(),
        "theta_image_deg": None if r.theta_coarse is None else np.degrees(r.theta_coarse).tolist(),
        "theta_modes_deg": {m: np.degrees(t).tolist() for m, t in r.theta_modes.items()},
        "truth": r.truth.tolist(),
        "est_modes": {m: e.tolist() for m, e in r.est_modes.items()},
        "scale_err_pct": float((r.scale_final / r.scale_true - 1) * 100),
        "kept": {b: [st[b]["kept"] for st in r.stats] for b in ("C", "BS", "BD")},
    }


def crank_bench_case(seed: int, ripple_deg: float = 0.0, crank: str = "frame") -> dict:
    name = f"crank/{crank}_seed{seed}_ripple{ripple_deg:g}"
    return _cached(name, lambda: crank_case(seed, ripple_deg, crank))


# ---- 9-DOF sensitivity on the 1800 rpm orbit (replaces the C_meas contact sweeps) -------------

#: one variable at a time about the orbit_accuracy view (bodies equally bright, K = 1, 5 deg)
ORBIT_SWEEPS = {
    "scale": (13.0, 17.0, 21.6),
    "psf": (0.5, 1.0, 2.0, 3.0),
    "patch_size": (32, 64, 128),
    "patch_count": (3, 6, 8),
    "contrast": (0.06, 0.18, 0.35),
    "lay": (15.0, 30.0, 60.0, 90.0),
    "shading": (0.0, 0.3, 0.6),
    "glare": (0.0, 0.1, 0.3, 0.6),
    "oil": (0, 1, 3),
    "blur": (0.0, 5.0, 13.0, 30.0),
    "reanchor": (1.0, 4.0, 10.0, 1000.0),
    "roi": (1024, 820, 640, 512),
}
ORBIT_BASE = {
    "scale": 21.6,
    "psf": 1.0,
    "patch_size": 64,
    "patch_count": 6,
    "contrast": 0.18,
    "lay": 60.0,
    "shading": 0.0,
    "glare": 0.0,
    "oil": 0,
    "blur": 0.0,
    "reanchor": 4.0,
    "roi": 1024,
}
ORBIT_OIL_DEG = 90.0  # oil fringes sit where the B_S patches are at this crank angle


def _oil_spots(frames, n: int) -> list:
    if n == 0:
        return []
    j = int(round(ORBIT_OIL_DEG / 5.0))
    cam = Camera()
    probe = Tracker(cam, Settings(), frames[j].poses)
    probe.step(0, np.zeros((cam.height, cam.width)), frames[j].theta, None)
    ids = list(probe.sets["BS"].anchor_frame)[:n]
    pts = frames[j].poses["BS"].to_world(probe.sets["BS"].points[ids])
    return [(float(x), float(y), 0.5, 0.25) for x, y in pts]


def orbit_case(var: str, value: float, step_deg: float = 5.0, seed: int = 1) -> dict:
    """The 1800 rpm orbit (72 frames, K = 1) with one imaging condition changed; 9-DOF and
    film-thickness errors against the truth, as orbit_accuracy's K = 1 column."""

    from bench.pipeline import tracker as TR

    frames = T.orbit_frames(step_deg)
    c = dict(ORBIT_BASE, **{var: value})
    s_um = c["scale"]
    # base lens = Camera() (1024 px square, as orbit_accuracy); finer scales widen to 1280
    w = 1024 if s_um == ORBIT_BASE["scale"] else min(1280, int(np.ceil(22.4 / (s_um * 1e-3))))
    cam = Camera(scale_mm=s_um * 1e-3, width=w, height=min(int(c["roi"]), w, 1024))
    tex = default_textures(uniform_albedo=0.6, contrast=c["contrast"], piece_spread=c["lay"])
    sensor = Sensor(
        gap_albedo=0.6,
        void_albedo=0.0,
        psf_sigma_px=c["psf"],
        shading=c["shading"],
        glare_frac=c["glare"],
        oil_spots=_oil_spots(frames, int(c["oil"])),
    )
    settings = Settings(patch_px=int(c["patch_size"]), patches_per_body=int(c["patch_count"]))
    old = TR.REANCHOR_DEG
    TR.REANCHOR_DEG = c["reanchor"]
    try:
        r = Q.run(
            frames,
            cam=cam,
            sensor=sensor,
            textures=tex,
            settings=settings,
            seed=seed,
            exposure_us=c["blur"],
        )
    finally:
        TR.REANCHOR_DEG = old
    d = r.est - r.truth
    gt = [G.gaps(f.theta, f.dof) for f in frames]
    ge = [G.gaps(f.theta, e) for f, e in zip(frames, r.est, strict=True)]
    keys = ["in_curved_um", "out_curved_um", "in_flat_um", "out_flat_um"]
    return {
        "var": var,
        "value": value,
        "theta_deg": np.degrees(r.theta).tolist(),
        "rms": np.sqrt(np.mean(d**2, axis=0)).tolist(),
        "bias": d.mean(axis=0).tolist(),
        "max_abs": np.abs(d).max(axis=0).tolist(),
        "gap_rms_um": {
            k: float(np.sqrt(np.mean([(b[k] - a[k]) ** 2 for a, b in zip(gt, ge, strict=True)])))
            for k in keys
        },
        "scale_err_pct": float((r.scale_final / r.scale_true - 1) * 100),
        "kept": {b: [s[b]["kept"] for s in r.stats] for b in ("C", "BS", "BD")},
        "est": r.est.tolist(),
        "truth": r.truth.tolist(),
    }


def orbit_sweep_case(var: str, value: float) -> dict:
    return _cached(f"orbit_sweep/{var}_{value:g}", lambda: orbit_case(var, value))


ALL = {
    "baseline": baseline,
    "orbit_accuracy": orbit_accuracy,
    "baseline_uniform": lambda: baseline(uniform=True),
    "contact_uniform": lambda: {
        str(c): contact_case(
            c,
            tex=default_textures(uniform_albedo=0.6),
            sensor=Sensor(gap_albedo=0.6, void_albedo=0.0),
        )
        for c in (10.0, 20.0)
    },
    "bias_curves": bias_curves,
    "noise_sigma": noise_sigma,
    "sweep_scale": lambda: sweep("scale"),
    "sweep_psf": lambda: sweep("psf"),
    "sweep_patch_size": lambda: sweep("patch_size"),
    "sweep_patch_count": lambda: sweep("patch_count"),
    "sweep_contrast": lambda: sweep("contrast"),
    "sweep_lay": lambda: sweep("lay"),
    "sweep_shading": lambda: sweep("shading"),
    "sweep_glare": lambda: sweep("glare"),
    "sweep_clearance": lambda: sweep("clearance"),
    "oil_detection": oil_detection,
    "motion_blur": motion_blur,
    "rotation": rotation,
    "k_cycles": k_cycles,
    "roi_height": roi_height,
}


def run_all(names: list[str] | None = None) -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    results = {}
    for name in names or list(ALL):
        print(f"[bench] {name}", flush=True)
        results[name] = _cached(name, ALL[name])
    return results


def write_summary(results: dict) -> Path:
    rows = []
    for name, res in results.items():
        if name.startswith("sweep_"):
            for val, r in res.items():
                if val.startswith("_"):
                    continue
                rows.append(
                    {
                        "case": name,
                        "value": val,
                        "c_true_um": r["c_true"],
                        "c_err_um": round(r["c_err"], 3),
                        "c_err_pct": round(100 * r["c_err"] / r["c_true"], 2),
                        "x_rms_um": round(r["x_rms"], 3),
                        "scale_err_pct": round(r["scale_err_pct"], 4),
                        "patches": round(r["kept_bs"], 1),
                        "within_10pct": abs(r["c_err"]) <= REQUIREMENT * r["c_true"],
                    }
                )
    path = OUT / "summary.csv"
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return path
