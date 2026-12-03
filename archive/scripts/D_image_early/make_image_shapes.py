"""Measured part shapes for the field kit, from the 44-frame manual (blue) contours.

    python scripts/make_image_shapes.py ["field_kit/results/Pressure condition 2/2700 RPM"] [out.json]

The CAD shapes put the curved clearance below zero (bush arcs 50-80 um larger and the groove
arcs different from the drawing; bush flats bowed 0.1 mm while the CAD flat is straight). This
writes the image mean instead, as TRUE contours (the visible boundary moved 0.1 mm outward: C0.1),
in each body's frame -- bush: origin at its arc centre, flat vertical, x positive into the body
on the suction side (mirrored for discharge); groove: its two side arcs (suction / discharge),
radius and centre offset from the one-circle centre. Scale and tilt from the dark-edge vane
calibration. Used by bench/pipeline/shapes.py (setting ``shape_file``). Also a figure (shapes vs
CAD) with its Tecplot .dat, logged in runs.txt.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

import dataclasses  # noqa: E402

import blue_contour_analysis as B  # noqa: E402
from make_blue_contour_decks import calibrate_dark  # noqa: E402

from bench import field as F  # noqa: E402
from bench import runs as R  # noqa: E402
from bench.truth import OUTLINES  # noqa: E402

C01 = 0.1  # visible boundary -> true contour


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else next(
            p
            for p in (
                ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM",
                ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM",
            )
            if p.exists()
        )
    )
    dest = Path(argv[1]) if len(argv) > 1 else ROOT / "field_kit" / "shapes" / "r22_image_mean.json"
    t0 = time.time()
    bmp, rois, frames = B.load(case)
    cal_man = B.calibrate(rois, frames)
    cal, _, _ = calibrate_dark(bmp, rois, frames)
    cal = dataclasses.replace(cal, a=cal_man.a, flank=cal_man.flank)
    gs = B.groove_sides(rois, frames, cal)
    shape = {
        "source": f"{case.name}: {len(frames)} manual frames, image mean (scripts/make_image_shapes.py)",
        "scale_um_per_px": cal.s * 1e3,
        "visible_to_true_mm": C01,
        "groove": {},
    }
    for key in ("BS", "BD"):
        side = gs["side"][key]
        shape["groove"][key] = {
            "R": side["R"] - C01,  # hole: the visible boundary lies outside the true one
            "dx": side["centre"][0],
            "dy": side["centre"][1],
        }
    curves = []
    for key in ("BS", "BD"):
        b = B.bush_shape(rois, frames, cal, key)
        sn = B.shape_numbers(b, rois, frames, cal)
        cu, cv = b.centre
        fx = B._smooth(*b.flat_mean, 4)
        v = np.linspace(b.flat_mean[0][0], b.flat_mean[0][-1], 61)
        x_flat = fx(v) - C01 - cu  # true flat: 0.1 toward the vane (smaller u)
        phi = b.arc_mean[0]
        shape[key] = {
            "R": b.radius + C01,
            "flat_y": (v - cv).tolist(),
            "flat_x": x_flat.tolist(),
            "arc_phi_deg": [float(np.degrees(phi[0])), float(np.degrees(phi[-1]))],
            "rms_um": float(
                np.sqrt(
                    np.mean(
                        np.concatenate([np.hypot(*(p - b.centre).T) - b.radius for p in b.arc]) ** 2
                    )
                )
                * 1e3
            ),
            "flat_sagitta_um": float(sn["sagitta_um"]),
        }
        curves.append((key, v - cv, x_flat, b.radius + C01, phi))
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(shape, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")

    out = R.new_dir(case, R.name("shape_mean", len(frames), "manual"))
    plt = F._pyplot()
    plt.rcParams["font.size"] = 11
    fig, ax = plt.subplots(figsize=(6.4, 5.4))
    tab = []
    for key, y, x, r, phi in curves:
        sgn = 1.0 if key == "BS" else -1.0
        col = "#1f6fb4" if key == "BS" else "#c0392b"
        pp = np.linspace(phi[0], phi[-1], 100)
        ax.plot(
            sgn * x,
            y,
            "-",
            color=col,
            lw=1.5,
            label=f"{'흡입' if key == 'BS' else '토출'} 부시 (영상 평균)",
        )
        ax.plot(sgn * r * np.cos(pp), r * np.sin(pp), "-", color=col, lw=1.5)
        o = OUTLINES[key]
        ax.plot(*o.T, "--", color="0.5", lw=0.8, label="CAD" if key == "BS" else None)
        tab += [
            [0 if key == "BS" else 1, 0, float(sgn * a), float(b_)]
            for a, b_ in zip(x, y, strict=True)
        ]
        tab += [
            [0 if key == "BS" else 1, 1, float(sgn * r * np.cos(q)), float(r * np.sin(q))]
            for q in pp
        ]
    for key, g in shape["groove"].items():
        sgn = 1.0 if key == "BS" else -1.0
        a = np.radians(np.linspace(-60, 60, 100))
        ax.plot(
            g["dx"] + sgn * g["R"] * np.cos(a),
            g["dy"] + g["R"] * np.sin(a),
            "-",
            color="#2c3e50",
            lw=1.0,
            label="그루브 (영상 평균)" if key == "BS" else None,
        )
        tab += [
            [
                2 if key == "BS" else 3,
                1,
                float(g["dx"] + sgn * g["R"] * np.cos(q)),
                float(g["dy"] + g["R"] * np.sin(q)),
            ]
            for q in a
        ]
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm, 그루브 중심 기준)")
    ax.set_ylabel("y (mm)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "shapes_vs_cad.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "shapes_vs_cad",
        "True contours from the image mean (visible + 0.1 mm), body frames: part 0 suction bush, "
        "1 discharge bush, 2 / 3 groove suction / discharge arc; kind 0 flat, 1 arc (mm)",
        ["part", "kind", "x_mm", "y_mm"],
        tab,
    )
    print(
        json.dumps(
            {
                k: (
                    v
                    if k not in ("BS", "BD")
                    else {kk: vv for kk, vv in v.items() if kk not in ("flat_y", "flat_x")}
                )
                for k, v in shape.items()
            },
            indent=1,
            ensure_ascii=False,
        )
    )
    R.record(
        out,
        "shape_mean",
        t0,
        {"rpm": 2700},
        frames=len(frames),
        scale_um=cal.s * 1e3,
        note=f"영상 평균 형상 -> {dest.name}",
    )
    print(f"wrote {dest} and {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
