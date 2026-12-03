"""The post-processing chain on a recorded image sequence -- the one function both the synthetic
bench (bench/sequence.py) and the field kit (bench/field.py, field_kit/) call.

images -> crank angle (encoder, or from the images: bench/pipeline/crank.py, or a seed fitted
          by the caller, e.g. bench/pipeline/register.py on rig footage)
       -> provisional scale (data sheet, then the bush width on the first frame)
       -> patch tracking + rigid fit per body (tracker.py)
       -> final scale (roller orbit radius, else bush width)
       -> 9 DOF in the code's state-vector convention (state.py), anchored at frame 0
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field, replace

import numpy as np

from bench.pipeline import crank as CR
from bench.pipeline.calib import piece_scale
from bench.pipeline.state import inverse, rescale, to_dof
from bench.pipeline.tracker import Settings, Tracker
from bench.render import Camera
from bench.truth import GEOMETRY, MM, Pose, dof_from_poses

CRANK_MODES = ("encoder", "frame", "constant")
#: extra final mode when the caller supplies the seed (registration "vane"): the seed itself
SEED_MODE = "outline"


def orbit_scale(rotor_xy: np.ndarray, s0: float) -> float | None:
    """Scale from the rotor's own orbit: the bore centre circles O at the crank eccentricity
    e = 4.500 mm (measured), so a circle fit of its track measured at scale s0 has radius
    e s0 / s. Needs most of a revolution; returns None on a short arc."""

    xy = rotor_xy
    ang = np.unwrap(np.arctan2(xy[:, 1] - 0.0, xy[:, 0]))
    if np.ptp(ang) < np.radians(240.0):
        return None
    x, y = xy[:, 0], xy[:, 1]
    sol, *_ = np.linalg.lstsq(np.c_[2 * x, 2 * y, np.ones_like(x)], x**2 + y**2, rcond=None)
    radius = float(np.sqrt(sol[2] + sol[0] ** 2 + sol[1] ** 2))
    return s0 * (GEOMETRY.eccentricity_m * MM) / radius


@dataclass
class Analysis:
    theta_image: np.ndarray | None  # image seed angle per frame (rad); None with an encoder
    theta_modes: dict  # final crank angle per mode (rad)
    est_modes: dict  # (n, 9) per mode, motion anchored at frame 0's reference DOF
    scale_provisional: float
    scale_series: np.ndarray  # bush-width scale per frame
    radius_scale_series: np.ndarray
    scale_orbit: float | None
    scale_final: float
    stats: list = field(default_factory=list)
    poses: list = field(default_factory=list)


def analyse(
    images: list[np.ndarray],
    cam_nominal: Camera,
    first_poses_at: Callable[[float], dict[str, Pose]],
    settings: Settings | None = None,
    crank: str = "frame",
    theta_given: np.ndarray | None = None,
    saturation: float | None = None,
    on_frame: Callable[[int], None] | None = None,
    registration_scale: float | None = None,
    seed_angles: np.ndarray | None = None,
    tracker: str = "patch",
) -> Analysis:
    """``first_poses_at(theta0)``: every body's pose (true-scale world, mm) at frame 0 -- the
    registration a real test gets from a CAD fit / contact event, the bench from its truth.
    ``crank='encoder'`` needs ``theta_given`` (rad per frame); ``frame``/``constant`` take the
    angle from the images and report both modes (one tracking pass).
    ``registration_scale``: mm per pixel at which the frame-0 poses were registered (bench
    with an encoder: the true scale; otherwise the best scale known, the bush-width one).
    ``seed_angles`` (rad per frame): an image seed found by the caller, used instead of the
    dark-silhouette seed. The seed is then trusted as a measurement: it is reported as the
    mode ``outline``, frame 0 is not re-registered from the roller track (on rig footage the
    roller face is mostly out of view) and the scale stays ``registration_scale`` -- unless
    ``tracker="dense"`` (bench/pipeline/dense.py, whole-body texture registration), whose
    roller track is whole: then frame 0 and the scale are refined from it as without a seed."""

    if crank not in CRANK_MODES:
        raise ValueError(crank)
    settings = settings or Settings()
    if crank == "encoder":
        if theta_given is None:
            raise ValueError("crank='encoder' needs theta_given")
        seed = np.asarray(theta_given, float)
        theta_image = None
    elif seed_angles is not None:
        theta_image = np.mod(np.asarray(seed_angles, float), 2 * np.pi)
        seed = theta_image
    else:
        sil, _ = CR.image_angles(images, cam_nominal, saturation=saturation)
        theta_image = np.radians(sil)
        seed = theta_image
    poses0 = first_poses_at(float(seed[0]))
    # provisional scale: data-sheet value, then the bush width on the first frame
    sc0 = piece_scale(images[0], poses0["BS"], cam_nominal)
    # an edge scale far from the data sheet means the bush edges were not seen (no contrast):
    # keep the data-sheet value and let the rotor orbit set the scale
    usable = sc0 is not None and abs(sc0["s_width"] / cam_nominal.scale_mm - 1) < 0.03
    # the dense tracker draws the CAD bodies to choose its samples: it needs the camera's own
    # scale (the vane-measured one on the rig); the bush-width estimate is 2-3 % off, which puts
    # the rotor's CAD outline ~30 px from the rotor at the window edge
    usable = usable and tracker != "dense"
    s0 = sc0["s_width"] if usable else cam_nominal.scale_mm
    cam_est = replace(cam_nominal, scale_mm=s0)
    # the frame-0 registration is given in image pixels (CAD fit / contact event in the test):
    # express it in the provisional-scale world the tracker works in
    centre = (cam_nominal.x0, cam_nominal.y0)
    true_scale = registration_scale or s0
    first = {b: rescale(p, s0 / true_scale, *centre) for b, p in poses0.items()}
    trust_track = seed_angles is None or tracker == "dense"
    if tracker == "dense":
        from bench.pipeline.dense import DenseTracker

        tracker = DenseTracker(cam_est, settings, first)
    else:
        tracker = Tracker(cam_est, settings, first)
    s_w, s_r = [], []
    for k, img in enumerate(images):
        poses = tracker.step(k, img, seed[k], seed[k - 1] if k else None)
        sc = piece_scale(img, poses["BS"], cam_est)
        if sc is not None and abs(sc["s_width"] / cam_est.scale_mm - 1) > 0.03:
            sc = None  # edge fit on texture, not on an edge
        s_w.append(sc["s_width"] if sc else np.nan)
        s_r.append(sc["s_radius"] if sc else np.nan)
        if on_frame is not None:
            on_frame(k)
    s_width = float(np.nanmedian(s_w)) if np.isfinite(s_w).any() else s0
    tracked = tracker.poses

    def rotor_centres(pose_list, r):
        # roller bore centre in the vane frame: e_c + O_c(theta = 0)
        e = np.array([to_dof(0.0, p, r, centre)[:2] for p in pose_list])
        return e + np.array([0.0, CR.ECC_MM])

    poses_used = tracked
    if crank != "encoder" and trust_track:
        # The tracker measures each body's motion D_k = pose_k o first^-1, whatever frame 0 was
        # registered with. Re-register frame 0 at a better angle without tracking again:
        # pose_k' = D_k o reg(theta_0). The better angle comes from the roller track, whose
        # circle about the crankshaft centre a misregistration shifts.
        motion = [{b: p.compose(inverse(first[b])) for b, p in pk.items()} for pk in tracked]

        def reregistered(theta0, scale):
            # the registration in the provisional-scale world the tracker measured in
            reg = {b: rescale(p, s0 / scale, *centre) for b, p in first_poses_at(theta0).items()}
            return [{b: d.compose(reg[b]) for b, d in mk.items()} for mk in motion]

        # angle and scale of the registration together: the angle from the roller track's
        # circle centre, the scale from its radius (the crank throw e)
        theta0, scale = float(seed[0]), true_scale
        for _ in range(30):
            poses_used = reregistered(theta0, scale)
            c = rotor_centres(poses_used, 1.0)
            c0 = c[0] - CR.orbit_centre(c)
            new = float(np.mod(np.arctan2(c0[0], c0[1]), 2 * np.pi))
            s_new = orbit_scale(np.array([[p["C"].tx, p["C"].ty] for p in poses_used]), s0)
            s_new = scale if s_new is None else s_new
            done = (
                abs((new - theta0 + np.pi) % (2 * np.pi) - np.pi) < 1e-9
                and abs(s_new / scale - 1) < 1e-9
            )
            theta0, scale = new, s_new
            if done:
                break
        poses_used = reregistered(theta0, scale)
    s_orb = orbit_scale(np.array([[p["C"].tx, p["C"].ty] for p in poses_used]), s0)
    s_final = s_orb if s_orb is not None else s_width
    if not trust_track:
        s_final = true_scale
    ratio = s_final / s0

    def dofs(thetas, anchor):
        e = np.array([to_dof(t, p, ratio, centre) for t, p in zip(thetas, poses_used, strict=True)])
        # what the pipeline reports is motion from frame 0, at the measured scale
        return e - e[0] + anchor

    modes = {}
    if crank == "encoder":
        modes["encoder"] = seed
    else:
        # roller centre track at the final scale, its circle centre moved onto O
        centres = rotor_centres(poses_used, ratio)
        centres = centres - CR.orbit_centre(centres)
        modes["frame"] = CR.frame_angles(centres)
        modes["constant"] = CR.constant_speed_angles(centres, seed)
        if seed_angles is not None:
            modes[SEED_MODE] = seed
    # frame 0's DOF: the registration's own, evaluated at the final frame-0 angle
    est_modes = {}
    for m, th in modes.items():
        anchor = dof_from_poses(float(th[0]), first_poses_at(float(th[0])))
        est_modes[m] = dofs(th, anchor)
    return Analysis(
        theta_image=theta_image,
        theta_modes=modes,
        est_modes=est_modes,
        scale_provisional=s0,
        scale_series=np.array(s_w),
        radius_scale_series=np.array(s_r),
        scale_orbit=s_orb,
        scale_final=s_final,
        stats=tracker.stats,
        poses=poses_used,
    )
