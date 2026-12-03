"""Hybrid tracker for rig footage: whole-body texture registration, seeded by the kinematics and
checked against the CAD outline fit (bench/pipeline/register.py).

Why not the patch tracker (tracker.py) on the rig: six 64 px patches per body, chained frame to
frame, lose the bodies on real footage (2-3 patches survive, one bad frame and the chain is
gone). Why not the outline fit alone: both faces of every film lie on one dark line, so an
outline cannot separate a piece from its groove (register.py, section 3).

Each moving body (rotor ``C``, pieces ``BS`` / ``BD``) and the vane ``F`` (camera shake) is
registered as a whole:

* samples -- every 3rd pixel of the reference frame that belongs to the body (CAD labels at the
  reference pose, eroded by ``ERODE_PX`` so no sample sits on an edge line), not saturated,
  inside the window, and still on the body in the current frame at the predicted pose;
* intensity -- band-passed images divided by their local RMS (shading and vignetting removed);
* fit -- Gauss-Newton on (x, y, phi) with a per-iteration gain and offset (brightness change)
  on two band-pass levels to 1e-3 px, started from the prediction and from the peak of a
  +-12 px translation search (a crank-angle seed 1-2 deg off puts the rotor ~5-10 px from its
  prediction); the start with the better final ZNCC wins;
* reference -- during the first revolution each body keeps an anchor frame while 60 % of its
  samples still overlap (and ZNCC >= 0.8), then re-anchors on the previous frame (as the patch
  tracker re-anchors its patches; chaining every frame drifted 10-15 um per revolution on the
  bench); afterwards the first-revolution frame at the nearest crank angle, so drift cannot
  build up past the first revolution;
* prediction -- the reference pose moved by the model's own motion between the two crank
  angles; if the result disagrees with the outline fit by more than ``OUTLINE_TOL_PX`` the
  fit is restarted from the outline pose and the better ZNCC kept (``restarted`` in the stats).

The poses are motion measured from frame 0's registration, exactly as the patch tracker's, so
bench/pipeline/analyse.py treats both alike (frame-0 anchor, orbit scale and centre).

Synthetic bench (field_kit/sample_bmp, 3600 rpm, 36 frames; and the same orbit over 4
revolutions, 144 frames), RMS against the truth, dense vs the patch tracker: clearances
0.10-0.18 vs 0.23-1.57 um, piece attitude 25-48 vs 97-204 urad, piece x 0.07-0.11 vs
0.25-0.48 um, piece y and e_cy 3.0-3.3 vs 1.8-2.8 um; no growth over the 4 revolutions.
"""

from __future__ import annotations

import numpy as np
from scipy.ndimage import binary_erosion, gaussian_filter, map_coordinates, spline_filter

from bench.pipeline.register import fit_pose, valley
from bench.pipeline.state import inverse
from bench.render import BODIES, Camera, label_points
from bench.truth import OUTLINES, Frame, Pose, frame_from_dof, model_dof

MOVING = ("C", "BS", "BD")
STRIDE = 3
ERODE_PX = 15
SATURATED = 250
RIM_MM = 0.4
BORDER_PX = 20
#: band-pass levels (blur, high-pass) px, coarse to fine. Wider bands reach past the eroded
#: mask into the neighbouring bodies and voids, whose edges move differently and pull the fit
#: off by several pixels (tried 4-24 px: rotor 10 px off on the synthetic bench)
LEVELS = ((2.0, 6.0), (0.8, 6.0))
CONTRAST_PX = 16.0  # local contrast normalisation scale
SEARCH_PX = 12  # translation search on the coarse level before Gauss-Newton
MAX_ITER = 40
OUTLINE_TOL_PX = 3.0
MIN_SAMPLES = 400
ANCHOR_OVERLAP = 0.6  # keep the anchor while this share of its samples is still on the body
ANCHOR_ZNCC = 0.8


def _at(coef: np.ndarray, rows: np.ndarray, cols: np.ndarray) -> np.ndarray:
    """Cubic-spline sample of prefiltered coefficients."""

    return map_coordinates(coef, [rows, cols], order=3, prefilter=False, mode="nearest")


def _model_poses(theta: float) -> dict[str, Pose]:
    return frame_from_dof(theta, model_dof(theta)).poses


class DenseTracker:
    def __init__(self, cam: Camera, settings, first_poses: dict[str, Pose]):
        self.cam = cam
        self.first = dict(first_poses)
        self.poses: list[dict[str, Pose]] = []
        self.stats: list[dict] = []
        self.thetas: list[float] = []
        self.keys: dict[int, tuple] = {}  # frame -> (smoothed hp levels, raw, poses, theta)
        self.prev: tuple | None = None
        self.key_done = False
        self.anchor: dict[str, int] = {}
        g = np.mgrid[STRIDE // 2 : cam.height : STRIDE, STRIDE // 2 : cam.width : STRIDE]
        self.grid_rows, self.grid_cols = g[0], g[1]
        gx, gy = cam.pixel_centres()
        self.grid_world = np.stack([gx[g[0], g[1]], gy[g[0], g[1]]], axis=-1)
        r = np.hypot(self.grid_world[..., 0] - cam.window_x, self.grid_world[..., 1] - cam.window_y)
        # the window rim and the frame border are static edges: keep the band-pass reach away
        self.in_window = r < cam.window_r - RIM_MM
        border = (
            (g[0] > BORDER_PX)
            & (g[0] < cam.height - BORDER_PX)
            & (g[1] > BORDER_PX)
            & (g[1] < cam.width - BORDER_PX)
        )
        self.in_window &= border

    # -- masks -------------------------------------------------------------------------
    def _labels(self, theta: float, poses: dict[str, Pose]) -> np.ndarray:
        w = self.grid_world.reshape(-1, 2)
        return label_points(Frame(theta, poses), w).reshape(self.grid_world.shape[:2])

    def _mask(self, labels: np.ndarray, body: str, raw: np.ndarray) -> np.ndarray:
        m = labels == BODIES.index(body)
        m = binary_erosion(m, iterations=max(1, ERODE_PX // STRIDE))
        m &= self.in_window
        m &= raw[self.grid_rows, self.grid_cols] < SATURATED
        return m

    # -- registration ----------------------------------------------------------------------
    def _levels(self, img: np.ndarray) -> list[np.ndarray]:
        """Band-passed, then divided by the local RMS: the window's vignetting and glare scale the
        texture contrast with position, which one gain per body cannot absorb (it biased the
        piece attitude by ~0.6 mrad on the bench)."""

        f = img.astype(np.float32)
        out = []
        for lo, hi in LEVELS:
            bp = gaussian_filter(f, lo) - gaussian_filter(f, hi)
            n = bp / np.sqrt(gaussian_filter(bp * bp, CONTRAST_PX) + 1e-3)
            # cubic-spline coefficients once per level (bilinear sampling of a fine texture
            # biases the sub-pixel position with its fractional part)
            gy, gx = np.gradient(n)
            out.append((spline_filter(n, order=3), gx, gy))
        return out

    def _register(self, ref, cur, body, ref_pose, init_pose, cur_mask_fn):
        """Pose of ``body`` in the current frame; ref/cur = (levels, raw, labels...)."""

        cam = self.cam
        s = cam.scale_mm
        ref_levels, ref_raw, ref_labels = ref
        cur_levels, cur_raw = cur
        m = self._mask(ref_labels, body, ref_raw)
        ref_n = int(m.sum())
        if ref_n < MIN_SAMPLES:
            return init_pose, {"kept": ref_n, "zncc": 0.0, "ref_n": ref_n}
        w_ref = self.grid_world[m]
        q = ref_pose.to_body(w_ref) if body != "F" else w_ref
        ref_px = np.c_[self.grid_cols[m], self.grid_rows[m]].astype(float)
        # still on the body (and in the frame) at the predicted pose
        ok = cur_mask_fn(init_pose.to_world(q) if body != "F" else q)
        q, ref_px = q[ok], ref_px[ok]
        if len(q) < MIN_SAMPLES:
            return init_pose, {"kept": int(len(q)), "zncc": 0.0, "ref_n": ref_n}
        c0 = (init_pose.to_world(q) if body != "F" else q).mean(axis=0)
        p = np.zeros(3)  # dx, dy (px, world axes), dphi (rad) about c0

        def world(p):
            w = init_pose.to_world(q) if body != "F" else q
            c, sn = np.cos(p[2]), np.sin(p[2])
            d = w - c0
            return np.c_[c * d[:, 0] - sn * d[:, 1], sn * d[:, 0] + c * d[:, 1]] + c0 + p[:2] * s

        # coarse translation search: ZNCC on every 4th sample, 2 px steps on the coarsest level
        sub = slice(None, None, 4)
        R0 = _at(ref_levels[0][0], ref_px[sub, 1], ref_px[sub, 0])
        R0 = (R0 - R0.mean()) / (R0.std() + 1e-9)
        best = (-2.0, 0.0, 0.0)
        H, W = cur_levels[0][0].shape
        for dx in range(-SEARCH_PX, SEARCH_PX + 1, 2):
            for dy in range(-SEARCH_PX, SEARCH_PX + 1, 2):
                px = cam.to_pixel(world(np.array([dx, dy, 0.0]))[sub])
                ok = (px[:, 0] > 2) & (px[:, 0] < W - 3) & (px[:, 1] > 2) & (px[:, 1] < H - 3)
                C = _at(cur_levels[0][0], px[ok, 1], px[ok, 0])
                if ok.sum() < MIN_SAMPLES // 4:
                    continue
                Cn = (C - C.mean()) / (C.std() + 1e-9)
                z = float(np.mean(Cn * R0[ok]))
                if z > best[0]:
                    best = (z, dx, dy)

        def gauss_newton(p):
            zncc, n = -2.0, 0
            for lvl in range(len(LEVELS)):
                R = _at(ref_levels[lvl][0], ref_px[:, 1], ref_px[:, 0])
                img, gx, gy = cur_levels[lvl]
                for _ in range(MAX_ITER):
                    w = world(p)
                    px = cam.to_pixel(w)
                    inside = (
                        (px[:, 0] > 2)
                        & (px[:, 0] < img.shape[1] - 3)
                        & (px[:, 1] > 2)
                        & (px[:, 1] < img.shape[0] - 3)
                    )
                    n = int(inside.sum())
                    if n < MIN_SAMPLES:
                        return p, -2.0, n
                    cr = [px[inside, 1], px[inside, 0]]
                    C = _at(img, *cr)
                    Gx = map_coordinates(gx, cr, order=1)
                    Gy = map_coordinates(gy, cr, order=1)
                    Ri = R[inside]
                    (a, b), *_ = np.linalg.lstsq(np.c_[C, np.ones_like(C)], Ri, rcond=None)
                    res = a * C + b - Ri
                    d = w[inside] - c0
                    # d(col, row)/d(dx_px, dy_px, dphi)
                    dcol = np.c_[np.ones_like(C), np.zeros_like(C), -d[:, 1] / s]
                    drow = np.c_[np.zeros_like(C), -np.ones_like(C), -d[:, 0] / s]
                    J = a * (Gx[:, None] * dcol + Gy[:, None] * drow)
                    step, *_ = np.linalg.lstsq(J, -res, rcond=None)
                    p = p + step
                    if np.hypot(step[0], step[1]) < 1e-3 and abs(step[2]) * 300 < 1e-3:
                        break
                Cc, Rc = C - C.mean(), Ri - Ri.mean()
                zncc = float(np.sum(Cc * Rc) / (np.sqrt(np.sum(Cc**2) * np.sum(Rc**2)) + 1e-12))
            return p, zncc, n

        # from the prediction and from the search peak (a periodic texture can fool the search);
        # the better final ZNCC wins
        starts = [np.zeros(3)]
        if (best[1], best[2]) != (0.0, 0.0):
            starts.append(np.array([best[1], best[2], 0.0]))
        p, zncc, n = max((gauss_newton(p0) for p0 in starts), key=lambda r: r[1])
        if zncc <= -2.0:
            return init_pose, {"kept": n, "zncc": 0.0, "ref_n": ref_n}
        w0 = init_pose.to_world(np.zeros((1, 2)))[0] if body != "F" else np.zeros(2)
        c, sn = np.cos(p[2]), np.sin(p[2])
        d = w0 - c0
        t = np.array([c * d[0] - sn * d[1], sn * d[0] + c * d[1]]) + c0 + p[:2] * s
        pose = Pose(init_pose.angle + p[2], float(t[0]), float(t[1]))
        return pose, {"kept": n, "zncc": zncc, "ref_n": ref_n}

    # -- frame loop --------------------------------------------------------------------------
    def step(self, k: int, img: np.ndarray, theta: float, prev_theta: float | None):
        levels = self._levels(img)
        cur = (levels, img)
        cache = {}

        def cur_mask_fn_for(body, poses_pred):
            def fn(wpts):
                if "labels" not in cache:  # CAD labels at the predicted poses, once per frame
                    cache["labels"] = self._labels(theta, poses_pred)
                if body not in cache:
                    cache[body] = self._mask(cache["labels"], body, img)
                mk = cache[body]
                px = self.cam.to_pixel(wpts)
                gi = np.round((px[:, 1] - STRIDE // 2) / STRIDE).astype(int)
                gj = np.round((px[:, 0] - STRIDE // 2) / STRIDE).astype(int)
                ok = (gi >= 0) & (gi < mk.shape[0]) & (gj >= 0) & (gj < mk.shape[1])
                out = np.zeros(len(wpts), bool)
                out[ok] = mk[gi[ok], gj[ok]]
                return out

            return fn

        if k == 0:
            poses = dict(self.first)
            info = {
                b: {"kept": 0, "zncc": 1.0, "restarted": False, "outline_dev_px": 0.0}
                for b in MOVING
            }
        else:
            th_u = np.unwrap(np.r_[self.thetas, theta])
            if not self.key_done and th_u[-1] - th_u[0] >= 2 * np.pi - 0.5 * abs(
                th_u[-1] - th_u[-2]
            ):
                self.key_done = True
            mask_pred = self._predict(self.prev, theta)  # CAD labels for the current samples
            poses = {"H": Pose(0.0, 0.0, 0.0)}
            info = {}
            k0 = self.keys[0]  # vane (camera shake) against frame 0
            poses["F"], _ = self._register(
                (k0[0], k0[1], k0[4]),
                cur,
                "F",
                k0[2]["F"],
                k0[2]["F"],
                cur_mask_fn_for("F", mask_pred),
            )
            v = valley(img)
            for b in MOVING:
                fn = cur_mask_fn_for(b, mask_pred)
                if self.key_done:  # the first-revolution frame at the nearest crank angle
                    cands = [
                        min(
                            self.keys,
                            key=lambda f: abs(
                                (self.keys[f][3] - theta + np.pi) % (2 * np.pi) - np.pi
                            ),
                        )
                    ]
                else:  # the body's anchor while it still overlaps, else the previous frame
                    a = self.anchor.get(b, 0)
                    cands = [a] + ([k - 1] if a != k - 1 else [])
                for j in cands:
                    ref = self.keys[j]
                    pred = self._predict(ref, theta)[b]
                    rk = (ref[0], ref[1], ref[4])
                    pose, st = self._register(rk, cur, b, ref[2][b], pred, fn)
                    if st["kept"] >= ANCHOR_OVERLAP * st["ref_n"] and st["zncc"] >= ANCHOR_ZNCC:
                        break
                if not self.key_done:
                    self.anchor[b] = j
                st["ref"] = j
                st["restarted"] = False
                st["outline_dev_px"] = float("nan")
                if b != "C":  # pieces: check against the CAD outline fit
                    opose, _, _ = fit_pose(v, self.cam, b, pred)
                    st["outline_dev_px"] = self._dev_px(b, pose, opose)
                    if st["outline_dev_px"] > OUTLINE_TOL_PX or st["zncc"] < 0.5:
                        p2, st2 = self._register(rk, cur, b, ref[2][b], opose, fn)
                        if st2["zncc"] > st["zncc"]:
                            dev = self._dev_px(b, p2, opose)
                            pose = p2
                            st = {**st2, "ref": j, "restarted": True, "outline_dev_px": dev}
                poses[b] = pose
                info[b] = st
        lab = self._labels(theta, poses)
        entry = (levels, img, poses, theta, lab)
        if not self.key_done:
            self.keys[k] = entry
        self.prev = entry
        self.thetas.append(theta)
        self.poses.append(poses)
        self.stats.append(info)
        return poses

    def _predict(self, ref: tuple, theta: float) -> dict[str, Pose]:
        """The reference frame's poses moved by the model's own motion to ``theta``."""

        ref_poses, ref_theta = ref[2], ref[3]
        m_ref, m_cur = _model_poses(ref_theta), _model_poses(theta)
        pred = {"H": Pose(0.0, 0.0, 0.0), "F": ref_poses["F"]}
        for b in MOVING:
            pred[b] = m_cur[b].compose(inverse(m_ref[b])).compose(ref_poses[b])
        return pred

    def _dev_px(self, body: str, a: Pose, b: Pose) -> float:
        """Largest displacement (px) between two poses of ``body`` over its outline."""

        q = OUTLINES[body]
        return float(np.max(np.hypot(*(a.to_world(q) - b.to_world(q)).T)) / self.cam.scale_mm)
