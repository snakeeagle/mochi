"""Frame loop: predict each body's pose, track its patches, fit, (re)anchor patches.

Inputs are only what a real recording has: the images, the crank angle of each frame (encoder),
the CAD outlines, the window, and an initial pose per body at the first frame (absolute
positions come from contact events / CMM in the real test -- the bench measures the error of
the *motion*). Prediction uses the prescribed kinematics between frames (rotor and pieces
follow the groove), so the template only has to absorb micrometres.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from matplotlib.path import Path as MplPath

from bench.pipeline.rigid import robust_fit
from bench.pipeline.track import hann, highpass, sample, shift_between
from bench.render import Camera
from bench.truth import OUTLINES, R_CYL, Pose, frame_from_dof

TRACKED = ("H", "F", "C", "BS", "BD")
REANCHOR_DEG = 4.0
FREE_UNUSED = True  # drop high-passed frames no patch is anchored to (long recordings)
#: bodies drawn over each body in the image (render.py label priority)
OCCLUDERS = {
    "H": ("C", "F", "BS", "BD"),
    "C": ("F", "BS", "BD"),
    "F": ("BS", "BD"),
    "BS": (),
    "BD": (),
}


@dataclass
class PatchSet:
    body: str
    points: np.ndarray  # candidate patch centres, body coordinates (mm)
    anchor_frame: dict = field(default_factory=dict)  # point index -> frame index
    anchor_pose: dict = field(default_factory=dict)  # point index -> Pose at anchor


@dataclass
class Settings:
    patch_px: int = 64
    patches_per_body: int = 6
    iterations: int = 3


def _inside_body(body: str, q: np.ndarray, margin: float) -> np.ndarray:
    """All of a square of half-size ``margin`` (mm) around each body point lies in the body."""

    offs = np.array([[dx, dy] for dx in (-1, 0, 1) for dy in (-1, 0, 1)]) * margin
    ok = np.ones(len(q), bool)
    for o in offs:
        p = q + o
        if body == "H":
            ok &= np.hypot(p[:, 0], p[:, 1]) > R_CYL + 0.05
            ok &= ~MplPath(OUTLINES["F"]).contains_points(p, radius=-0.05)
        else:
            ok &= MplPath(OUTLINES[body]).contains_points(p)
    return ok


def candidate_points(body: str, spacing: float) -> np.ndarray:
    if body in ("H", "F"):
        xs, ys = np.meshgrid(np.arange(-12, 12.01, spacing), np.arange(17, 41.01, spacing))
    elif body == "C":
        xs, ys = np.meshgrid(np.arange(-36, 36.01, spacing), np.arange(-36, 36.01, spacing))
    else:
        xs, ys = np.meshgrid(np.arange(-9, 9.01, spacing), np.arange(-9, 9.01, spacing))
    return np.c_[xs.ravel(), ys.ravel()]


def _spread(points: np.ndarray, n: int) -> np.ndarray:
    """Farthest-point selection: n well-spread indices."""

    if len(points) <= n:
        return np.arange(len(points))
    chosen = [int(np.argmin(np.sum((points - points.mean(0)) ** 2, axis=1)))]
    d = np.sum((points - points[chosen[0]]) ** 2, axis=1)
    while len(chosen) < n:
        k = int(np.argmax(d))
        chosen.append(k)
        d = np.minimum(d, np.sum((points - points[k]) ** 2, axis=1))
    return np.array(chosen)


class Tracker:
    def __init__(self, cam: Camera, settings: Settings, first_poses: dict[str, Pose]):
        self.cam = cam
        self.set = settings
        half = settings.patch_px * cam.scale_mm / 2
        self.margin = half * 1.15
        self.sets = {
            b: PatchSet(b, (c := candidate_points(b, 2 * half))[_inside_body(b, c, self.margin)])
            for b in TRACKED
        }
        self.poses: list[dict[str, Pose]] = []
        self.images: list[np.ndarray] = []
        self.first = first_poses
        self.window = hann(settings.patch_px)
        self.stats: list[dict] = []

    def _visible(
        self, body: str, pose: Pose, pts: np.ndarray, poses: dict[str, Pose]
    ) -> np.ndarray:
        """Inside the window and not covered by a body drawn over this one (axially stepped
        parts overlap in the image: pieces over the vane over the rotor over the housing)."""

        w = pose.to_world(pts) if body not in ("H", "F") else pts
        r = np.hypot(w[:, 0] - self.cam.window_x, w[:, 1] - self.cam.window_y)
        ok = r < self.cam.window_r - self.margin * 1.5
        above = OCCLUDERS[body]
        if above:
            offs = np.array([[dx, dy] for dx in (-1, 0, 1) for dy in (-1, 0, 1)]) * self.margin
            for o in offs:
                wp = w + o
                for other in above:
                    q = poses[other].to_body(wp) if other != "F" else wp
                    ok &= ~MplPath(OUTLINES[other]).contains_points(q, radius=-0.05)
        return ok

    def _grid(self, centre_px: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        n = self.set.patch_px
        c0 = np.round(centre_px).astype(int)
        cols, rows = np.meshgrid(np.arange(n) + c0[0] - n // 2, np.arange(n) + c0[1] - n // 2)
        return cols.astype(float), rows.astype(float)

    def _world_of_px(self, cols: np.ndarray, rows: np.ndarray) -> np.ndarray:
        c = self.cam
        x = (cols - c.width / 2 + 0.5) * c.scale_mm + c.x0
        y = c.y0 - (rows - c.height / 2 + 0.5) * c.scale_mm
        return np.stack([x, y], axis=-1)

    def _measure(self, body: str, pose: Pose, k: int, idx: int, hp: np.ndarray) -> tuple | None:
        ps = self.sets[body]
        q = ps.points[idx]
        w_pred = pose.to_world(q[None])[0]
        centre = self.cam.to_pixel(w_pred)
        cols, rows = self._grid(centre)
        if (
            cols.min() < 2
            or rows.min() < 2
            or cols.max() > hp.shape[1] - 3
            or rows.max() > hp.shape[0] - 3
        ):
            return None
        cur = hp[rows.astype(int), cols.astype(int)]
        a = ps.anchor_frame[idx]
        world = self._world_of_px(cols, rows)
        body_q = pose.to_body(world.reshape(-1, 2))
        src = self.cam.to_pixel(ps.anchor_pose[idx].to_world(body_q)).reshape(*cols.shape, 2)
        ref = sample(self.hp_images[a], src[..., 0], src[..., 1])
        dy, dx, z = shift_between(ref, cur, self.window)
        obs = w_pred + np.array([dx * self.cam.scale_mm, -dy * self.cam.scale_mm])
        return w_pred, obs, z

    def step(
        self, k: int, img: np.ndarray, theta: float, prev_theta: float | None
    ) -> dict[str, Pose]:
        hp = highpass(img)
        if k == 0:
            self.hp_images = [hp]
            poses = dict(self.first)
        else:
            self.hp_images.append(hp)
            poses = {}
            pred_now = frame_from_dof(theta, np.zeros(9)).poses
            pred_prev = frame_from_dof(prev_theta, np.zeros(9)).poses
            for b, p in self.poses[-1].items():
                if b in ("H", "F"):
                    poses[b] = p
                    continue
                # carry the measured deviation, move with the prescribed kinematics
                dev = Pose(
                    p.angle - pred_prev[b].angle, p.tx - pred_prev[b].tx, p.ty - pred_prev[b].ty
                )
                if b == "C":
                    poses[b] = Pose(
                        pred_now[b].angle + dev.angle,
                        pred_now[b].tx + dev.tx,
                        pred_now[b].ty + dev.ty,
                    )
                else:
                    og_now = _groove_y(theta)
                    og_prev = _groove_y(prev_theta)
                    poses[b] = Pose(p.angle, p.tx, p.ty + og_now - og_prev)
        info = {}
        for b in TRACKED:
            ps = self.sets[b]
            pose = poses[b]
            vis = np.nonzero(self._visible(b, pose, ps.points, poses))[0]
            # drop anchors no longer visible, (re)anchor visible ones that have none / rotated
            for idx in list(ps.anchor_frame):
                if idx not in vis:
                    ps.anchor_frame.pop(idx)
                    ps.anchor_pose.pop(idx)
            anchored = [i for i in vis if i in ps.anchor_frame]
            fresh = [i for i in vis if i not in ps.anchor_frame]
            use = anchored
            if len(use) < self.set.patches_per_body and k > 0:
                pick = np.array(anchored + fresh)
                use = (
                    list(pick[_spread(ps.points[pick], self.set.patches_per_body)])
                    if len(pick)
                    else []
                )
            if k == 0:
                use = (
                    list(np.array(vis)[_spread(ps.points[vis], self.set.patches_per_body)])
                    if len(vis)
                    else []
                )
            measured = [i for i in use if i in ps.anchor_frame]
            rows, keep, ids = [], np.zeros(0, bool), []
            if len(measured) >= 2:
                for _ in range(self.set.iterations):
                    pairs = [
                        (i, m)
                        for i in measured
                        if (m := self._measure(b, pose, k, i, hp)) is not None
                    ]
                    ids = [i for i, _ in pairs]
                    rows = [m for _, m in pairs]
                    if len(rows) < 2:
                        break
                    p = np.array([r[0] for r in rows])
                    q = np.array([r[1] for r in rows])
                    z = np.array([r[2] for r in rows])
                    ang, t, keep = robust_fit(p, q, z)
                    c, s = np.cos(ang), np.sin(ang)
                    rot = np.array([[c, -s], [s, c]])
                    new_t = rot @ np.array([pose.tx, pose.ty]) + t
                    pose = Pose(pose.angle + ang, float(new_t[0]), float(new_t[1]))
            info[b] = {
                "ids": [int(i) for i in ids] if rows else [],
                "kept_ids": [int(i) for i, kp in zip(ids, keep, strict=False) if kp]
                if rows
                else [],
                "points": {
                    int(i): pose.to_world(ps.points[i][None])[0].tolist()
                    for i in (ids if rows else [])
                },
                "patches": len(measured),
                "kept": int(keep.sum()),
                "zncc": float(np.median([r[2] for r in rows])) if rows else 0.0,
            }
            poses[b] = pose
            for i in use:
                rotated = (
                    i in ps.anchor_frame
                    and abs(np.degrees(pose.angle - ps.anchor_pose[i].angle)) > REANCHOR_DEG
                )
                if i not in ps.anchor_frame or rotated:
                    ps.anchor_frame[i] = k
                    ps.anchor_pose[i] = pose
        self.poses.append(poses)
        self.stats.append(info)
        # keep only the high-passed frames some patch is still anchored to (long recordings)
        if FREE_UNUSED:
            live = {a for ps in self.sets.values() for a in ps.anchor_frame.values()} | {k}
            for j in range(k):
                if j not in live:
                    self.hp_images[j] = None
        return poses


def _groove_y(theta: float) -> float:
    from bench.truth import GEOMETRY
    from mochi.common.geometry import prescribed_state

    return prescribed_state(GEOMETRY, theta).cutout_center_m[1] * 1e3
