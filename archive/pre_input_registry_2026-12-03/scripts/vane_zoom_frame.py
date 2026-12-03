"""Close-up images of the vane flanks of one frame around the manual flank lines.

    python scripts/vane_zoom_frame.py ["field_kit/results/Pressure condition 2/2700 RPM"] [frame, 1-based]

Raw pixels (nearest neighbour, no brightness change). Per flank: the whole straight part as a
strip +-W px around the manual line, stretched across so the edge structure is visible, and
square close-ups at three heights. The manual line is drawn dashed. Each PNG has a Tecplot .dat
of the pixels shown.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

import blue_contour_analysis as B  # noqa: E402
from vane_fit_frame import FLANKS, fit_frame  # noqa: E402

from bench import field as F  # noqa: E402
from bench import runs as R  # noqa: E402

W = 25  # px either side of the manual line
ZOOM_ROWS = (250, 550, 900)
ZOOM_H = 50  # rows in a close-up


def _dat(path, title, img, c0, r0):
    rr, cc = np.mgrid[: img.shape[0], : img.shape[1]]
    F._write_table(
        path,
        title,
        ["col_px", "row_px", "brightness"],
        np.c_[(cc + c0).ravel(), (rr + r0).ravel(), img.ravel()].tolist(),
    )


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    nr = int(argv[1]) if len(argv) > 1 else 1
    t0 = time.time()
    bmp, rois, frames = B.load(case)
    f = frames[nr - 1]
    man = fit_frame(rois, f)
    s = F.load_settings(ROOT / "field_kit" / "settings.json", bmp)
    img = F.read_frame(F.frame_files(bmp, s)[f], s)
    out = R.new_dir(case, R.name("vane_zoom", 1, f"frame{nr}"))
    plt = F._pyplot()
    plt.rcParams["font.size"] = 11
    for v, (lab, col) in FLANKS.items():
        k = man["keep"][v]
        r0, r1 = int(k[:, 1].min()), int(k[:, 1].max())
        mid = man["a"][v] + man["b"] * 0.5 * (r0 + r1)
        c0 = int(round(mid)) - W
        crop = img[r0 : r1 + 1, c0 : c0 + 2 * W + 1]
        rows = np.arange(r0, r1 + 1)
        fig, ax = plt.subplots(figsize=(4.2, 7.0))
        ax.imshow(crop, cmap="gray", vmin=0, vmax=255, aspect=0.12, interpolation="nearest",
                  extent=(c0 - 0.5, c0 + 2 * W + 0.5, r1 + 0.5, r0 - 0.5))
        ax.plot(man["a"][v] + man["b"] * rows, rows, "--", color=col, lw=0.9)
        ax.set_xlabel("영상 가로 위치 (px)")
        ax.set_ylabel("영상 세로 위치 (px)")
        ax.set_title(f"{lab}, 가로 {1 / 0.12:.0f}배 늘림", fontsize=11)
        fig.tight_layout()
        fig.savefig(out / f"strip_{v}.png", dpi=170)
        plt.close(fig)
        _dat(out / f"strip_{v}", f"Frame {nr}, {v}: raw pixels +-{W} px around the manual line",
             crop, c0, r0)
        for rz in ZOOM_ROWS:
            ra = max(r0, rz - ZOOM_H // 2)
            cz = int(round(man["a"][v] + man["b"] * rz)) - W
            z = img[ra : ra + ZOOM_H, cz : cz + 2 * W + 1]
            zr = np.arange(ra, ra + ZOOM_H)
            fig, ax = plt.subplots(figsize=(5.0, 5.0))
            ax.imshow(z, cmap="gray", vmin=0, vmax=255, interpolation="nearest",
                      extent=(cz - 0.5, cz + 2 * W + 0.5, ra + ZOOM_H - 0.5, ra - 0.5))
            ax.plot(man["a"][v] + man["b"] * zr, zr, "--", color=col, lw=0.9)
            ax.set_xlabel("영상 가로 위치 (px)")
            ax.set_ylabel("영상 세로 위치 (px)")
            ax.set_title(f"{lab}, 세로 {ra}–{ra + ZOOM_H - 1} px", fontsize=11)
            fig.tight_layout()
            fig.savefig(out / f"zoom_{v}_row{rz}.png", dpi=170)
            plt.close(fig)
            _dat(out / f"zoom_{v}_row{rz}", f"Frame {nr}, {v}: raw pixels around row {rz}", z, cz, ra)
    R.record(out, "vane_zoom", t0, {"rpm": 2700}, frames=1,
             note=f"프레임 {nr} 베인 측면 확대 (원본 픽셀, 수동 직선 ±{W} px)")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
