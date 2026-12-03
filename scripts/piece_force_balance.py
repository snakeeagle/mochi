"""Per-piece force balance along the vane (world y) over one revolution.

Every term is taken from the production integration through ``film_probe`` (the ``forces``
block), so the columns are exactly what the piece equation of motion summed; the balance
closes to ``m_p * accel`` by construction and that residual is printed as a check.

Output::

    results/data/bush_film/piece_force_balance_{in,out}.dat   all components, x and y
    results/bush_film/piece_force_balance_y_{in,out}.png      y components vs crank angle

Usage::

    python scripts/piece_force_balance.py [--samples 180]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.geometry import RotaryGeometry  # noqa: E402
from mochi.film9.dynamics import integrate_rotor_bush_orbit  # noqa: E402
from mochi.film9.io import (  # noqa: E402
    PRODUCTION,
    physics_fingerprint,
    point_zone,
    write_dat,
)

DAT_DIR = ROOT / "results" / "data" / "bush_film"
FIG_DIR = ROOT / "results" / "bush_film"

COMPONENTS = (
    ("gas", "가스 스트립 (크랭크 쪽−챔버)"),
    ("curved_film", "곡면 유막"),
    ("curved_asperity", "곡면 접촉 (G-T)"),
    ("curved_shear", "곡면 Couette 전단"),
    ("curved_boundary", "곡면 경계마찰"),
    ("flat_film", "평면 유막 법선"),
    ("flat_asperity", "평면 접촉 법선"),
    ("flat_tangential", "평면 전단+경계마찰"),
)


def collect(samples: int) -> list[dict]:
    geometry = RotaryGeometry.default()
    records: list[dict] = []
    integrate_rotor_bush_orbit(
        geometry,
        trace=build_cycle_trace(geometry),
        film_probe=records.append,
        **{**PRODUCTION, "samples": samples},
    )
    return records


def table(records: list[dict], side: float) -> dict[str, np.ndarray]:
    mine = sorted(
        (r for r in records if r["side"] == side),
        key=lambda r: float(np.degrees(r["theta_rad"]) % 360.0),
    )
    seen: set[str] = set()
    rows = []
    for r in mine:
        theta = float(np.degrees(r["theta_rad"]) % 360.0)
        stamp = f"{theta:.9g}"
        if stamp in seen:
            continue
        seen.add(stamp)
        f = r["forces"]
        row = {"theta_deg": theta}
        for key, _ in COMPONENTS:
            row[f"{key}_x_n"], row[f"{key}_y_n"] = f[key]
        row["inertia_x_n"] = f["mass_kg"] * f["accel"][0]
        row["inertia_y_n"] = f["mass_kg"] * f["accel"][1]
        row["e_x_um"] = (f["position"][0] - f["groove"][0]) * 1e6
        row["e_y_um"] = (f["position"][1] - f["groove"][1]) * 1e6
        row["v_y_mm_s"] = f["velocity"][1] * 1e3
        rows.append(row)
    return {k: np.array([row[k] for row in rows]) for k in rows[0]}


def summarise(name: str, t: dict[str, np.ndarray]) -> None:
    ys = np.column_stack([t[f"{k}_y_n"] for k, _ in COMPONENTS])
    residual = ys.sum(axis=1) - t["inertia_y_n"]
    print(f"\n{name} piece, y (along the vane, + toward the chamber)  [N]")
    print(f"  closure |sum F_y - m a_y| max = {np.abs(residual).max():.3e} N")
    header = "  theta  " + " ".join(f"{k[:11]:>11}" for k, _ in COMPONENTS) + "      m*a      e_y"
    print(header)
    for target in range(0, 360, 30):
        j = int(np.argmin(np.abs(t["theta_deg"] - target)))
        vals = " ".join(f"{ys[j, i]:+11.1f}" for i in range(ys.shape[1]))
        print(
            f"  {t['theta_deg'][j]:5.0f}  {vals} {t['inertia_y_n'][j]:+8.2f} {t['e_y_um'][j]:+8.1f}"
        )
    print("  mean   " + " ".join(f"{ys[:, i].mean():+11.1f}" for i in range(ys.shape[1])))
    print("  |max|  " + " ".join(f"{np.abs(ys[:, i]).max():11.1f}" for i in range(ys.shape[1])))
    push = ys[:, 0]
    print(
        f"  gas_y > 0 (toward the chamber) at {np.mean(push > 0) * 100:.0f} % of angles; "
        f"gas_y mean {push.mean():+.1f} N"
    )


def export(name: str, t: dict[str, np.ndarray]) -> None:
    DAT_DIR.mkdir(parents=True, exist_ok=True)
    names = list(t)
    write_dat(
        DAT_DIR / f"piece_force_balance_{name}.dat",
        names,
        [point_zone(f"{name.upper()} piece force balance", [t[k] for k in names])],
        title=f"{name.upper()} piece: every force in its equation of motion, world x/y",
    )


def figure(name: str, t: dict[str, np.ndarray]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from mochi.film9.animation import _set_korean_font

    _set_korean_font()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(9.0, 5.4), dpi=130)
    colors = [
        "#c0392b",
        "#2166ac",
        "#111111",
        "#7b3294",
        "#e8752a",
        "#5aae61",
        "#1b7837",
        "#8a8f98",
    ]
    for (key, label), color in zip(COMPONENTS, colors, strict=True):
        y = t[f"{key}_y_n"]
        if np.abs(y).max() < 0.5:
            continue
        ax.plot(t["theta_deg"], y, color=color, lw=1.6, label=label)
    ax.plot(t["theta_deg"], t["inertia_y_n"], ":", color="#444", lw=1.2, label="관성 m·a_y")
    ax.axhline(0.0, color="#999", lw=0.8)
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel("크랭크각 θ (deg)")
    ax.set_ylabel("베인 방향 힘 F_y (N, + 챔버 쪽)")
    ax.set_title(
        f"{name.upper()} 조각 y 힘 균형 (조각 운동방정식의 항 그대로)",
        fontsize=11,
        fontweight="bold",
    )
    ax.grid(True, color="#eef0f3")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.06), ncol=3, fontsize=8.5, framealpha=0.9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / f"piece_force_balance_y_{name}.png")
    plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--samples", type=int, default=180)
    args = parser.parse_args(argv)
    print(f"physics {physics_fingerprint()}; integrating ({args.samples} samples) ...", flush=True)
    records = collect(args.samples)
    for name, side in (("in", 1.0), ("out", -1.0)):
        t = table(records, side)
        summarise(name.upper(), t)
        export(name, t)
        figure(name, t)
        print(f"  wrote {DAT_DIR / f'piece_force_balance_{name}.dat'}")
        print(f"  wrote {FIG_DIR / f'piece_force_balance_y_{name}.png'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
