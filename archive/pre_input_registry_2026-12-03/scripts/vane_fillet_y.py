"""Absolute vertical reference from the vane root fillets (R 2.1 mm into the cylinder bore).

    python scripts/vane_fillet_y.py ["field_kit/results/Pressure condition 2/2700 RPM"]

The vane flanks fix x and the image tilt but say nothing about y; so far y came from the model
(the groove-centre path in the manual 9-DOF fit, the model state in the edge tracker). The two
root fillets at the top of the image are fixed CAD features: centres at (+-6.099, 35.885) mm from
the crankshaft, radius 2.1 mm, tangent to the flanks x = +-3.999 mm. Per frame and side, the
dark-gap onset (q = 0.3, horizontal profiles per row about the manual vane contour) is taken
over the top rows, levelled by the calibration tilt and scaled (17.938 um/px); the straight flank
below gives the visible flank line, and a circle of radius R + d (the visible boundary lies d
inside the material, d = 0.1 mm; for this concave fillet the radius grows) tangent to it is
fitted with its height free -> the fillet-centre height y_c in the levelled image. Also a free
circle (radius free) as a check. Compared: frame-to-frame scatter, suction vs discharge side,
and the height the manual 9-DOF fit's camera puts the same point at (CAD: 35.885 mm). Writes a
work folder (bench/runs.py naming), each PNG with its Tecplot .dat.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, minimize_scalar

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

import blue_contour_analysis as B  # noqa: E402
from make_blue_contour_decks import calibrate_dark  # noqa: E402
from vane_dark_frame import onset  # noqa: E402
from vane_edge_frame import SIGN  # noqa: E402

from bench import field as F  # noqa: E402
from bench import manual as M  # noqa: E402
from bench import runs as R  # noqa: E402

R_MM = 2.1
YC_MM = 35.885
D_MM = 0.1
TOP_ROWS = 320  # rows searched from the top
FLANK_ROWS = (160, 320)  # straight flank rows for the line
HALF = 16.0
STEP = 0.25


def edge_rows(img, guide, sign, rows):
    """Dark-gap onset per row on horizontal profiles about the guide column."""

    t = np.arange(-HALF, HALF + STEP / 2, STEP)
    cols = np.arange(img.shape[1])
    out = []
    for r in rows:
        r0, r1 = max(0, r - 1), min(img.shape[0], r + 2)  # 3-row mean
        p = np.mean([np.interp(guide(r) + t, cols, img[k]) for k in range(r0, r1)], axis=0)
        e = onset(sign * t, p, qs=(0.3,))[0]
        if not np.isnan(e):
            out.append([guide(r) + sign * e, r])
    return np.array(out)


def fit_side(pts_mm, out_sign):
    """pts (x, y) levelled mm, y up. Flank line from the straight part, then the tangent circle."""

    y = pts_mm[:, 1]
    ys = np.sort(y)
    lo_y = ys[0]
    flank_top = lo_y + (FLANK_ROWS[1] - FLANK_ROWS[0]) * 0.017938
    flank = pts_mm[y <= flank_top]
    c = np.polyfit(flank[:, 1], flank[:, 0], 1)
    for _ in range(5):
        e = flank[:, 0] - np.polyval(c, flank[:, 1])
        keep = np.abs(e) < 3 * 0.017938
        c = np.polyfit(flank[keep, 1], flank[keep, 0], 1)
    u = pts_mm[:, 0] - np.polyval(c, pts_mm[:, 1])  # horizontal offset from the visible flank
    rv = R_MM + D_MM
    arc = (out_sign * u > 0.03) & (y > flank_top)  # off the flank, outward, above the line part
    if arc.sum() < 5:
        return None

    def res_yc(yc):
        dx = u[arc] - out_sign * rv
        return np.hypot(dx, y[arc] - yc) - rv

    ytop = y[arc].min()
    r = minimize_scalar(lambda yc: np.sum(res_yc(yc) ** 2), bounds=(ytop - rv, ytop + 0.5), method="bounded")
    yc = float(r.x)
    rms = float(np.sqrt(np.mean(res_yc(yc) ** 2)))
    # free circle (centre and radius) on the same points, for the radius check
    q = least_squares(
        lambda q: np.hypot(u[arc] - q[0], y[arc] - q[1]) - q[2], [out_sign * rv, yc, rv]
    ).x
    return {"yc": yc, "rms_um": rms * 1e3, "n": int(arc.sum()), "R_free": float(abs(q[2])),
            "yc_free": float(q[1]), "u": u, "y": y, "arc": arc, "line": c}


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    t0 = time.time()
    bmp, rois, frames = B.load(case)
    cal, _, _ = calibrate_dark(bmp, rois, frames)
    st = F.load_settings(ROOT / "field_kit" / "settings.json", bmp)
    files = F.frame_files(bmp, st)
    fit = M.fit(rois, 2700, dict(M.DEFAULT_INSET_MM))
    rows = np.arange(2, TOP_ROWS)
    out_sign = {"Vane_D": -1.0, "Vane_S": 1.0}
    res, example = [], None
    for k, f in enumerate(frames):
        img = F.read_frame(files[f], st).astype(float)
        rec = [f + 1]
        for v in ("Vane_D", "Vane_S"):
            mp = rois[v][f]
            top = mp[mp[:, 1] < TOP_ROWS + 60]
            cg = np.polyfit(top[:, 1], top[:, 0], 3 if len(top) > 6 else 1)
            e = edge_rows(img, lambda r, cg=cg: np.polyval(cg, r), SIGN[v], rows)
            pts = cal.level(e)  # mm, y up
            r = fit_side(pts, out_sign[v])
            if r is None:
                rec += [np.nan] * 5
                continue
            # the same point through the manual 9-DOF camera: world y of the fitted centre
            xc = np.polyval(r["line"], r["yc"]) + out_sign[v] * (R_MM + D_MM)
            c_, s_ = np.cos(cal.tilt), np.sin(cal.tilt)
            px = np.array([xc, -r["yc"]]) / cal.s  # back to px (undo level: inverse rotation)
            px = np.array([c_ * px[0] + s_ * px[1], -s_ * px[0] + c_ * px[1]])
            yw = fit.camera.to_world(px[None])[0, 1]
            rec += [r["yc"], r["rms_um"], r["R_free"], yw, r["n"]]
            if k == 0:
                example = example or {}
                example[v] = r
        res.append(rec)
    a = np.array(res, float)

    out = R.new_dir(case, R.name("vane_fillet", len(frames), "dark0.3"))
    F._write_table(
        out / "fillet_centre",
        "Per frame: discharge / suction root-fillet centre height in the levelled image (mm, y up, "
        "radius R + d = 2.2 mm tangent to the visible flank), fit RMS (um), free-circle radius "
        "(mm), the height the manual 9-DOF camera gives the same point (mm, CAD 35.885), points",
        ["frame", "yc_D_mm", "rms_D_um", "Rfree_D_mm", "yworld_D_mm", "n_D",
         "yc_S_mm", "rms_S_um", "Rfree_S_mm", "yworld_S_mm", "n_S"],
        a.tolist(),
    )
    plt = F._pyplot()
    plt.rcParams["font.size"] = 11
    fig, ax = plt.subplots(figsize=(6.2, 3.6))
    fr = a[:, 0]
    for j, lab, col in ((1, "토출 쪽 필렛", "#c0392b"), (6, "흡입 쪽 필렛", "#1f6fb4")):
        ax.plot(fr, (a[:, j] - np.nanmean(a[:, j])) * 1e3, "o-", ms=3, lw=0.8, color=col, label=lab)
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("프레임 번호")
    ax.set_ylabel("필렛 중심 높이 − 평균 (µm)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, frameon=False)
    fig.tight_layout()
    fig.savefig(out / "fillet_centre_per_frame.png", dpi=170)
    plt.close(fig)
    if example:
        fig, ax = plt.subplots(figsize=(5.6, 4.2))
        for v, col in (("Vane_D", "#c0392b"), ("Vane_S", "#1f6fb4")):
            r = example[v]
            ax.plot(r["u"] * 1e3, r["y"], ".", ms=2, color=col)
            yy = np.linspace(r["yc"], r["y"].max(), 100)
            rv = R_MM + D_MM
            xx = out_sign[v] * (rv - np.sqrt(np.clip(rv**2 - (yy - r["yc"]) ** 2, 0, None)))
            ax.plot(xx * 1e3, yy, "k-", lw=1)
        ax.set_xlabel("보이는 측면에서 바깥쪽 거리 (µm, 토출 −, 흡입 +)")
        ax.set_ylabel("수평 맞춘 영상 높이 y (mm)")
        fig.tight_layout()
        fig.savefig(out / "fillet_fit_frame1.png", dpi=170)
        plt.close(fig)
        F._write_table(
            out / "fillet_fit_frame1",
            "Frame 1: edge points as horizontal offset from the visible flank (um) and levelled height "
            "(mm); side 0 = discharge, 1 = suction; arc 1 = used for the fillet",
            ["side", "u_um", "y_mm", "arc"],
            [[0 if v == "Vane_D" else 1, float(u * 1e3), float(y), int(ar)]
             for v in ("Vane_D", "Vane_S")
             for u, y, ar in zip(example[v]["u"], example[v]["y"], example[v]["arc"], strict=True)],
        )

    print(f"{len(frames)} frames; scale {cal.s * 1e3:.3f} um/px, tilt {np.degrees(cal.tilt):+.3f} deg")
    for j, lab in ((1, "discharge"), (6, "suction")):
        yc = a[:, j]
        print(f"  {lab:9s}: y_c {np.nanmean(yc):.4f} mm, frame SD {np.nanstd(yc) * 1e3:.1f} um, fit RMS "
              f"{np.nanmedian(a[:, j + 1]):.1f} um, free R {np.nanmedian(a[:, j + 2]):.3f} mm "
              f"(expected {R_MM + D_MM:.1f}), points {np.nanmedian(a[:, j + 4]):.0f}; "
              f"9-DOF camera puts it at y = {np.nanmean(a[:, j + 3]):.3f} mm (CAD {YC_MM})")
    diff = a[:, 1] - a[:, 6]
    print(f"  discharge - suction: {np.nanmean(diff) * 1e3:+.1f} um (SD {np.nanstd(diff) * 1e3:.1f}); "
          f"mean of both, frame SD {np.nanstd(0.5 * (a[:, 1] + a[:, 6])) * 1e3:.1f} um")
    R.record(
        out,
        "vane_fillet",
        t0,
        {"rpm": 2700},
        frames=len(frames),
        scale_um=cal.s * 1e3,
        note=f"베인 뿌리 필렛 높이: 토출 SD {np.nanstd(a[:, 1]) * 1e3:.0f} um, 흡입 SD "
        f"{np.nanstd(a[:, 6]) * 1e3:.0f} um; 9 DOF 카메라 y {np.nanmean(a[:, [4, 9]]):.3f} mm (CAD 35.885)",
    )
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
