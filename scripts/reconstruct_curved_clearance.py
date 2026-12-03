"""Rebuild the OUT piece curved clearance at one crank angle from what a vane-fixed window can see.

Rigid-body relations of the model itself (PHYSICS.md 3.3, rotor_bush_dynamics):

    flat gap    h_f(s)  = (flat_offset - vane_half) - x_p + s * phi_p        (OUT piece)
    curved gap  h_c(b)  = (R_g - R_p) - (e_x cos b + e_y sin b),  e = O_p - O_h

So the flat gap fixes ``x_p`` (and ``phi_p`` from its slope), the hole centre fixes ``O_h``,
and the only remaining unknown is ``y_p`` -- the piece's position along the vane -- which is
read off the visible end of its flat face. Two reconstructions are written: with ``y_p``
(complete) and without it (``e_y := 0``, hole centre + flat gap alone).

Usage::

    python scripts/reconstruct_curved_clearance.py --theta 180   # cache: results/cache/
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common import frames  # noqa: E402
from mochi.common.geometry import (  # noqa: E402
    MM,
    RotaryGeometry,
    SwingBush,
)
from mochi.film9.animation import (  # noqa: E402
    _frame_state,
    frame_at_angle,
    load_orbit_cache,
)
from mochi.film9.io import (  # noqa: E402
    physics_fingerprint,
    point_zone,
    read_physics_stamp,
    write_dat,
)

CAV_DIR = ROOT / "results" / "data" / "cavitation"
FIG_DIR = ROOT / "results" / "reconstruction"
DAT_DIR = ROOT / "results" / "data" / "reconstruction"


def read_zone(path: Path, strand: int, theta_deg: float) -> dict[str, np.ndarray]:
    names: list[str] = []
    best: tuple[float, list[list[float]]] | None = None
    current: list[list[float]] | None = None
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("VARIABLES"):
                names = [p for p in line.split('"')[1::2]]
            elif line.startswith("ZONE"):
                current = None
                if f"STRANDID={strand}," in line or line.rstrip().endswith(f"STRANDID={strand}"):
                    time = float(line.partition("SOLUTIONTIME=")[2])
                    gap = abs((time - theta_deg + 180.0) % 360.0 - 180.0)
                    if best is None or gap < best[0]:
                        current = []
                        best = (gap, current)
            elif current is not None and line.strip():
                current.append([float(v) for v in line.split()])
    if best is None:
        raise ValueError(f"no strand {strand} zone in {path}")
    rows = np.array(best[1])
    return {name: rows[:, k] for k, name in enumerate(names)}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", default="results/cache/orbit_window.npz")
    parser.add_argument("--theta", type=float, default=180.0)
    args = parser.parse_args(argv)

    geometry = RotaryGeometry.default()
    bush = SwingBush()
    data = load_orbit_cache(args.cache)
    now = physics_fingerprint()
    if data.stale:
        raise SystemExit(f"{args.cache}: physics {data.fingerprint}, current {now}")
    for name in ("cavitation_flat_out.dat", "cavitation_curved_out.dat"):
        stamp = read_physics_stamp(CAV_DIR / name)
        if stamp != now:
            raise SystemExit(
                f"{name}: physics {stamp}, current {now}; rerun export_cavitation_study"
            )

    j = frame_at_angle(data, args.theta)
    s = _frame_state(geometry, data, j)
    theta = s["theta_deg"]
    o_g = np.asarray(s["groove"]) * 1e3
    o_p = np.asarray(s["out_op"]) * 1e3

    flat = read_zone(CAV_DIR / "cavitation_flat_out.dat", 3, theta)
    wet = flat["wetted"] > 0.5
    slope, h0 = np.polyfit(flat["s_mm"][wet], flat["h_gap_um"][wet], 1)
    phi_p = slope * 1e-3
    x_p = (bush.flat_offset_m - 0.5 * geometry.vane_width_m) / MM * 1e3 - h0
    y_p = o_p[1]
    e_x = x_p - o_g[0]
    e_y = y_p - o_g[1]
    gap = (geometry.cutout_radius_m - bush.piece_outer_radius_m) * 1e6

    curved = read_zone(CAV_DIR / "cavitation_curved_out.dat", 3, theta)
    mouthpos = curved["beta_mouthpos_deg"]
    h_true = curved["h_gap_um"]
    on_land = h_true != 0.0
    beta = frames.face_centre_angle(-1.0, phi_p) - np.radians(mouthpos)
    h_full = frames.curved_gap(beta, e_x, e_y, gap)
    h_xonly = gap - e_x * np.cos(beta)

    err_full = np.abs(h_full - h_true)[on_land]
    err_xonly = np.abs(h_xonly - h_true)[on_land]
    print(f"theta = {theta:.2f} deg (frame {j}), physics {now}")
    print(f"  observed  hole centre O_h = ({o_g[0]:+.2f}, {o_g[1]:+.2f}) um (x, y)")
    print(f"  observed  flat gap at flat centre h_f(0) = {h0:.3f} um, slope {slope:+.4e} um/mm")
    print(f"  observed  piece flat-face position y_p = {y_p:+.2f} um")
    print(f"  inferred  x_p = {x_p:+.2f} um, phi_p = {phi_p:+.3e} rad")
    print(
        f"  inferred  e = O_p - O_h = ({e_x:+.2f}, {e_y:+.2f}) um, |e| = {np.hypot(e_x, e_y):.2f}"
    )
    print(f"  orbit     e = ({(o_p - o_g)[0]:+.2f}, {(o_p - o_g)[1]:+.2f}) um")
    print(
        f"  land: {on_land.sum()} points, true gap {h_true[on_land].min():.2f} .. "
        f"{h_true[on_land].max():.2f} um"
    )
    rms_full = np.sqrt((err_full**2).mean())
    rms_xonly = np.sqrt((err_xonly**2).mean())
    print(f"  full reconstruction   max |err| = {err_full.max():.3f} um, rms {rms_full:.3f}")
    print(f"  e_y := 0 (x only)     max |err| = {err_xonly.max():.2f} um, rms {rms_xonly:.2f}")

    tag = f"out_theta{round(theta) % 360}"
    DAT_DIR.mkdir(parents=True, exist_ok=True)
    zone = point_zone(
        f"OUT curved gap reconstruction theta={theta:.1f}deg",
        [mouthpos, np.degrees(beta), on_land.astype(float), h_true, h_full, h_xonly],
        solution_time=theta,
    )
    write_dat(
        DAT_DIR / f"curved_clearance_{tag}.dat",
        [
            "beta_mouthpos_deg",
            "beta_world_deg",
            "on_land",
            "h_true_um",
            "h_recon_um",
            "h_recon_xonly_um",
        ],
        [zone],
        title=(
            f"OUT curved gap at theta={theta:.2f} deg: solver vs reconstruction from O_h="
            f"({o_g[0]:.2f},{o_g[1]:.2f}) um, h_f(0)={h0:.3f} um, y_p={y_p:.2f} um"
        ),
    )

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from mochi.film9.animation import _set_korean_font

    _set_korean_font()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8.2, 5.2), dpi=130)
    land = mouthpos[on_land]
    order = np.argsort(land)
    ax.plot(
        land[order],
        h_true[on_land][order],
        color="#111",
        lw=2.2,
        label="솔버 (cavitation_curved_out, 랜드 위)",
    )
    ax.plot(
        land[order],
        h_full[on_land][order],
        "o",
        color="#2166ac",
        ms=4,
        mfc="none",
        mew=1.2,
        label="재건: O_h + 평면 간극 + y_p",
    )
    ax.plot(
        land[order],
        h_xonly[on_land][order],
        "--",
        color="#e8752a",
        lw=1.6,
        label="재건: O_h + 평면 간극만 (e_y = 0)",
    )
    ax.axhline(0.0, color="#999", lw=0.8)
    ax.set_xlabel("beta_mouthpos (deg, + 챔버 쪽)")
    ax.set_ylabel("곡면 간극 h (µm)")
    ax.set_title(f"OUT 조각 곡면 간극 재건 — θ = {theta:.1f}°", fontsize=11, fontweight="bold")
    ax.grid(True, color="#eef0f3")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.06), ncol=1, fontsize=9, framealpha=0.9)
    ax.text(
        0.02,
        0.04,
        f"e = ({e_x:+.1f}, {e_y:+.1f}) µm\n최대 오차 {err_full.max():.3f} µm (완전) / "
        f"{err_xonly.max():.1f} µm (e_y=0)",
        transform=ax.transAxes,
        fontsize=8.5,
        va="bottom",
        ha="left",
        color="#333",
        bbox={"facecolor": "white", "edgecolor": "#aaa", "alpha": 0.9},
    )
    fig.tight_layout()
    fig.savefig(FIG_DIR / f"curved_clearance_{tag}.png")
    plt.close(fig)
    print(f"wrote {DAT_DIR / f'curved_clearance_{tag}.dat'}")
    print(f"wrote {FIG_DIR / f'curved_clearance_{tag}.png'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
