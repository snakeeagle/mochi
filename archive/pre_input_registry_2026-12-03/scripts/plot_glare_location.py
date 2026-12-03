"""Where the synthetic bench puts the saturated glare disc in the observation window.

``PYTHONPATH=src:. python scripts/plot_glare_location.py`` writes
``results/bench/figs/glare_location.png`` and ``results/data/bench/glare_location.dat``.
The disc follows ``bench.sensor.disturbances``: radius R sqrt(f), centre shifted from the
window centre by (-0.35, +0.2) R (1 - sqrt f), fixed in the image (does not move with the
bodies). Bodies are drawn on the 1800 rpm orbit; pieces every 30 deg plus theta = 90 deg.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Circle, Polygon  # noqa: E402

from bench import truth as T  # noqa: E402
from bench.render import Camera  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FRACS = (0.1, 0.3, 0.6)
STYLE = {0.1: ("#d62728", "-"), 0.3: ("#d62728", "--"), 0.6: ("#d62728", ":")}
COL = {"BS": "#1f5bd8", "BD": "#e8400c", "C": "#555555", "F": "#888888"}


def glare_disc(cam: Camera, f: float) -> tuple[float, float, float]:
    r = cam.window_r * np.sqrt(f)
    k = 1 - np.sqrt(f)
    return cam.window_x - 0.35 * cam.window_r * k, cam.window_y + 0.2 * cam.window_r * k, r


def main() -> int:
    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    cam = Camera()
    frames = T.orbit_frames(5.0)
    fig, ax = plt.subplots(figsize=(8.6, 6.4))
    t = np.linspace(0, 2 * np.pi, 400)
    ax.plot(cam.window_x + cam.window_r * np.cos(t), cam.window_y + cam.window_r * np.sin(t),
            color="black", lw=1.6, label="관측창 (지름 22 mm)")  # fmt: skip
    ax.plot(T.R_CYL * np.cos(t), T.R_CYL * np.sin(t), color="#aaaaaa", lw=0.8, label="실린더 내경")
    ax.add_patch(Polygon(T.OUTLINES["F"], closed=True, fc="#eeeeee", ec=COL["F"], lw=0.8, label="베인 $F$"))
    j90 = 18  # theta = 90 deg
    f90 = frames[j90]
    ax.add_patch(Polygon(f90.poses["C"].to_world(T.OUTLINES["C"]), closed=True, fc="none",
                         ec=COL["C"], lw=0.8, label=r"로터 $C$ ($\theta$ = 90°)"))  # fmt: skip
    for b, name in (("BS", "흡입 부시 $B_S$"), ("BD", "토출 부시 $B_D$")):
        for j in range(0, len(frames), 6):
            ax.add_patch(Polygon(frames[j].poses[b].to_world(T.OUTLINES[b]), closed=True,
                                 fc="none", ec=COL[b], lw=0.5, alpha=0.35))  # fmt: skip
        ax.add_patch(Polygon(f90.poses[b].to_world(T.OUTLINES[b]), closed=True, fc=COL[b],
                             alpha=0.25, ec=COL[b], lw=1.2,
                             label=f"{name} ($\\theta$ = 90°, 옅은 선: 30° 간격)"))  # fmt: skip
    zones = []
    for f in FRACS:
        cx, cy, r = glare_disc(cam, f)
        col, ls = STYLE[f]
        ax.add_patch(Circle((cx, cy), r, fc=col if f == 0.1 else "none", alpha=0.18 if f == 0.1 else 1,
                            ec="none" if f == 0.1 else col, lw=1.4, ls=ls))  # fmt: skip
        if f == 0.1:
            ax.add_patch(Circle((cx, cy), r, fc="none", ec=col, lw=1.4, ls=ls))
        ax.plot([], [], color=col, ls=ls, lw=1.4,
                label=f"글레어 {f * 100:.0f} % (중심 ({cx:.2f}, {cy:.2f}) mm, 반지름 {r:.2f} mm)")  # fmt: skip
        ax.plot(cx, cy, "+", color=col, ms=8)
        zones.append(point_zone(f"glare {f:g} circle", [cx + r * np.cos(t), cy + r * np.sin(t)]))
    for b in ("BS", "BD"):
        xy = np.array([[fr.poses[b].tx, fr.poses[b].ty] for fr in frames])
        zones.append(point_zone(f"{b} reference point O_p over the cycle", [xy[:, 0], xy[:, 1]]))
    zones.append(point_zone("window", [cam.window_x + cam.window_r * np.cos(t),
                                      cam.window_y + cam.window_r * np.sin(t)]))  # fmt: skip
    ax.set_aspect("equal")
    ax.set_xlim(cam.window_x - 12, cam.window_x + 12)
    ax.set_ylim(cam.window_y - 12, cam.window_y + 12)
    ax.set_xlabel("$x$ (mm)")
    ax.set_ylabel("$y$ (mm)")
    # legend text holds Hangul next to math: name the Hangul font for it (as make_deck_gifs_v4)
    ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False,
              prop={"family": "Malgun Gothic", "size": 9})  # fmt: skip
    fig.tight_layout()
    out = ROOT / "results" / "bench" / "figs" / "glare_location.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    write_dat(ROOT / "results" / "data" / "bench" / "glare_location.dat", ["x_mm", "y_mm"], zones,
              title="Synthetic bench glare discs (world-fixed) and piece tracks, 1800 rpm orbit")  # fmt: skip
    print(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
