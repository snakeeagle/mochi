"""One recorded sequence through the whole chain: truth -> render -> sensor -> pipeline -> DOF."""

from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np

from bench.pipeline.analyse import analyse, orbit_scale  # noqa: F401  (orbit_scale re-exported)
from bench.pipeline.tracker import Settings
from bench.render import Camera, Texture, default_textures
from bench.sensor import Sensor, expose
from bench.truth import Frame, frame_from_dof, model_dof

RPM = 1800.0
#: the pipeline starts from the lens data sheet, not the truth: 1 % off
NOMINAL_SCALE_ERROR = 0.01


@dataclass
class Result:
    theta: np.ndarray
    truth: np.ndarray  # (n, 9)
    est: np.ndarray  # (n, 9), motion relative to frame 0 added to the frame-0 truth
    scale_true: float
    scale_series: np.ndarray  # bush-width scale per frame
    radius_scale_series: np.ndarray
    scale_final: float = 0.0  # what the DOF were converted with
    scale_orbit: float | None = None
    stats: list = field(default_factory=list)
    images: list = field(default_factory=list)
    labels: list = field(default_factory=list)
    crank: str = "encoder"  # where the crank angle came from (see run)
    theta_coarse: np.ndarray | None = None  # silhouette angle per frame (rad)
    theta_modes: dict = field(default_factory=dict)  # final angle per mode (rad)
    est_modes: dict = field(default_factory=dict)  # 9 DOF per mode, same anchoring as est


def blur_frames(frame: Frame, nxt: Frame | None, exposure_us: float, n: int) -> list[Frame]:
    """Sub-frames over the exposure, linearly between this frame's DOF and the next frame's."""

    if exposure_us <= 0 or n <= 1 or nxt is None:
        return [frame]
    dtheta = np.radians(RPM * 6.0) * exposure_us * 1e-6  # crank angle swept in the exposure
    step = (nxt.theta - frame.theta) % (2 * np.pi)
    out = []
    for f in np.linspace(-0.5, 0.5, n):
        a = f * dtheta / step if step else 0.0
        out.append(frame_from_dof(frame.theta + a * step, frame.dof + a * (nxt.dof - frame.dof)))
    return out


def run(
    frames: list[Frame],
    cam: Camera | None = None,
    sensor: Sensor | None = None,
    textures: dict[str, Texture] | None = None,
    settings: Settings | None = None,
    seed: int = 1,
    exposure_us: float = 0.0,
    keep_images: bool = False,
    crank: str = "encoder",
) -> Result:
    """``crank``: ``encoder`` -- every frame's crank angle is given (the old bench);
    ``frame`` / ``constant`` -- no angle is given: silhouette seed, then the roller pose
    (bench/pipeline/crank.py). With either of the last two both modes are reported in
    ``est_modes`` (they share one tracking pass; only the final angle differs)."""

    cam = cam or Camera()
    sensor = sensor or Sensor()
    textures = textures or default_textures()
    settings = settings or Settings()
    rng = np.random.default_rng(seed)
    shots = []
    for k, fr in enumerate(frames):
        nxt = frames[k + 1] if k + 1 < len(frames) else None
        shots.append(expose(blur_frames(fr, nxt, exposure_us, 5), cam, textures, sensor, rng))
    # the pipeline starts from the lens data sheet, not the truth
    nominal = replace(cam, scale_mm=cam.scale_mm * (1 + NOMINAL_SCALE_ERROR))
    # registration of frame 0: with an encoder, the truth (the old bench); without one, as in
    # the field -- every body at the model state at the angle the images give (bench/field.py)
    if crank == "encoder":

        def register(_theta0):
            return frames[0].poses
    else:

        def register(theta0):
            return frame_from_dof(theta0, model_dof(theta0)).poses

    an = analyse(
        [img for img, _ in shots],
        nominal,
        register,
        settings,
        crank="encoder" if crank == "encoder" else "frame",
        theta_given=np.array([f.theta for f in frames]),
        saturation=2**sensor.bits - 1.5,
        registration_scale=cam.scale_mm if crank == "encoder" else None,
    )
    images = [img for img, _ in shots] if keep_images else []
    labels = [lab for _, lab in shots] if keep_images else []
    del shots
    truth = np.array([f.dof for f in frames])
    est_modes = dict(an.est_modes)
    if crank == "encoder":  # the old bench: anchored at the truth
        est_modes = {m: e - e[0] + truth[0] for m, e in est_modes.items()}
    return Result(
        theta=np.array([f.theta for f in frames]),
        truth=truth,
        est=est_modes[crank],
        scale_true=cam.scale_mm,
        scale_series=an.scale_series,
        scale_final=an.scale_final,
        scale_orbit=an.scale_orbit,
        radius_scale_series=an.radius_scale_series,
        stats=an.stats,
        images=images,
        labels=labels,
        crank=crank,
        theta_coarse=an.theta_image,
        theta_modes=an.theta_modes,
        est_modes=est_modes,
    )
