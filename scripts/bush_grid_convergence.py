"""Grid convergence of the curved bush film in ``n_beta`` (R22 rig, production orbit).

Only the two bush films have a spatial grid (``docs/friction_convergence.md``); this study
refines the curved one, ``n_beta``, in a doubling sequence with everything else at
:data:`mochi.film9.io.PRODUCTION`. Each level is one production orbit with a ``film_probe``, so the
film/asperity split is re-derived from the exact arguments the solver saw -- the same path as
``scripts/measure_load_sharing.py``.

Two steps, so the levels can run as parallel processes:

    python scripts/bush_grid_convergence.py run --n-beta 121 --out results/convergence/n_beta
    python scripts/bush_grid_convergence.py report --out results/convergence/n_beta

``report`` writes, per quantity, a Tecplot ``.dat`` and one black grid-count vs relative-error
figure (error against the finest grid, ``docs/plotting_conventions.md`` section 4), plus a
summary table with the Richardson-extrapolated limit from the three finest levels.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys
import time
from math import log

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from measure_load_sharing import forces_at  # noqa: E402

from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.contact import AsperityParams  # noqa: E402
from mochi.common.geometry import RotaryGeometry  # noqa: E402
from mochi.film9.dynamics import integrate_rotor_bush_orbit  # noqa: E402
from mochi.film9.io import PRODUCTION, physics_fingerprint, point_zone, write_dat  # noqa: E402

#: (key, figure label, unit, file stem). The label is mathtext for the figure title.
QUANTITIES = (
    (
        "out_min_sep_um",
        r"OUT curved film: minimum separation $h_\mathrm{min}$",
        "µm",
        "out_min_sep",
    ),
    ("in_min_sep_um", r"IN curved film: minimum separation $h_\mathrm{min}$", "µm", "in_min_sep"),
    (
        "out_boundary_fraction",
        r"OUT curved film: fraction of cycle with $\Lambda < 1$",
        "-",
        "out_boundary_fraction",
    ),
    ("out_asp_share", r"OUT curved film: asperity load share", "-", "out_asp_share"),
    ("in_asp_share", r"IN curved film: asperity load share", "-", "in_asp_share"),
    (
        "curved_friction_w",
        r"Curved film friction power $P_\mathrm{curved}$",
        "W",
        "curved_friction",
    ),
    ("bush_friction_w", r"Total bush friction power $P_\mathrm{bush}$", "W", "bush_friction"),
)


def run_level(n_beta: int, out: pathlib.Path) -> pathlib.Path:
    """One production orbit at ``n_beta``; writes ``level_<n_beta>.json``."""

    geometry = RotaryGeometry.default()
    records: list[dict] = []
    started = time.perf_counter()
    orbit = integrate_rotor_bush_orbit(
        geometry,
        trace=build_cycle_trace(geometry),
        film_probe=records.append,
        **{**PRODUCTION, "n_beta": n_beta},
    )
    wall = time.perf_counter() - started

    # The probe is used for the film/asperity load split only. Its arc ``min_separation_m`` is
    # taken over the NARROWED wetted arc and saturates at the closure threshold (0.05 um) once
    # the surfaces close, so separations and Lambda come from the orbit's TRUE per-sample gap
    # over the whole land (``*_curved_separation_m``), the number the contact model reads.
    asperity = AsperityParams()
    sigma = asperity.roughness_m
    per_piece: dict[str, dict[str, list[float]]] = {
        p: {"film": [], "asp": []} for p in ("IN", "OUT")
    }
    for state in records:
        piece = "IN" if state["side"] > 0.0 else "OUT"
        got = forces_at(state, asperity)
        per_piece[piece]["film"].append(got["curved_film_n"])
        per_piece[piece]["asp"].append(got["curved_asp_n"])

    def share(piece: str) -> float:
        film = float(np.sum(per_piece[piece]["film"]))
        asp = float(np.sum(per_piece[piece]["asp"]))
        return asp / (film + asp) if film + asp > 0.0 else 0.0

    out_sep = np.asarray(orbit.out_curved_separation_m)
    in_sep = np.asarray(orbit.in_curved_separation_m)
    out_lam = out_sep / sigma
    row = {
        "n_beta": n_beta,
        "wall_s": wall,
        "fingerprint": physics_fingerprint(),
        "samples_probed": len(records),
        "crank_angle_deg": list(np.degrees(np.asarray(orbit.crank_angle_rad))),
        "out_sep_um_per_sample": list(out_sep * 1e6),
        "in_sep_um_per_sample": list(in_sep * 1e6),
        "out_min_sep_um": float(np.min(out_sep)) * 1e6,
        "in_min_sep_um": float(np.min(in_sep)) * 1e6,
        "out_boundary_fraction": float(np.mean(out_lam < 1.0)),
        "out_asp_share": share("OUT"),
        "in_asp_share": share("IN"),
        "curved_friction_w": float(orbit.curved_friction_power_w),
        "bush_friction_w": float(orbit.bush_friction_power_w),
        "orbit_min_curved_separation_um": float(orbit.minimum_curved_separation_m) * 1e6,
    }
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"level_{n_beta}.json"
    path.write_text(json.dumps(row, indent=2), encoding="utf-8")
    print(f"n_beta={n_beta}: {wall:.0f} s, OUT h_min {row['out_min_sep_um']:.4f} um -> {path}")
    return path


def richardson(values: list[float]) -> dict:
    """Observed order and h->0 limit from the three finest levels (grid ratio 2).

    ``values`` is ordered coarse -> fine. A non-monotone triple has no meaningful order;
    that is reported rather than papered over.
    """

    f3, f2, f1 = values[-3], values[-2], values[-1]
    d_coarse, d_fine = f2 - f3, f1 - f2
    if d_fine == 0.0:
        return {"monotone": True, "order": float("inf"), "limit": f1}
    if d_coarse == 0.0 or d_coarse * d_fine < 0.0:
        return {"monotone": False, "order": float("nan"), "limit": float("nan")}
    order = log(abs(d_coarse / d_fine)) / log(2.0)
    if order <= 0.0:
        return {"monotone": True, "order": order, "limit": float("nan")}
    return {"monotone": True, "order": order, "limit": f1 + d_fine / (2.0**order - 1.0)}


def report(out: pathlib.Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"

    rows = sorted(
        (json.loads(p.read_text(encoding="utf-8")) for p in out.glob("level_*.json")),
        key=lambda r: r["n_beta"],
    )
    if len(rows) < 3:
        raise SystemExit(f"need >= 3 levels in {out}, found {len(rows)}")
    prints = {r["fingerprint"] for r in rows}
    if len(prints) != 1:
        raise SystemExit(f"levels come from different physics: {sorted(prints)}")

    grid = np.array([r["n_beta"] for r in rows], dtype=float)
    lines = [
        f"n_beta grid convergence, R22 rig, production orbit (physics {prints.pop()})",
        f"levels: {', '.join(str(int(g)) for g in grid)}; wall s: "
        + ", ".join(f"{r['wall_s']:.0f}" for r in rows),
        "relative error = |v - v_finest| / |v_finest|; limit = Richardson on the 3 finest",
        "",
    ]
    for key, label, unit, stem in QUANTITIES:
        values = [r[key] for r in rows]
        finest = values[-1]
        rel = [abs(v - finest) / abs(finest) if finest != 0.0 else float("nan") for v in values]
        rich = richardson(values)
        write_dat(
            out / f"{stem}.dat",
            ["n_beta", f"value [{unit}]", "rel_err_vs_finest"],
            [point_zone(stem, [grid, np.array(values), np.array(rel)])],
            title=f"n_beta convergence: {stem}",
        )

        fig, ax = plt.subplots(figsize=(5.2, 3.8))
        coarse = slice(0, len(grid) - 1)  # the finest point is 0 by construction
        xs, ys = grid[coarse], np.array(rel)[coarse]
        ax.loglog(xs, ys, "k-o", ms=5, lw=1.2)
        for i, (x, y) in enumerate(zip(xs, ys, strict=True)):
            if y <= 0.0:
                continue
            # Put the label where neither adjacent segment runs (plotting_conventions 3).
            came_up = i > 0 and y > ys[i - 1]
            goes_up = i < len(ys) - 1 and ys[i + 1] > y
            has_prev, has_next = i > 0, i < len(ys) - 1
            if has_prev and has_next and came_up == goes_up:
                offset, ha = ((-6, 6), "right") if goes_up else ((6, 6), "left")
            elif (has_prev and came_up) or (has_next and not goes_up):
                offset, ha = (0, 8), "center"  # peak, or one segment below
            else:
                offset, ha = (0, -15), "center"  # trough, or one segment above
            ax.annotate(
                (f"{100 * y:.0f} %" if 100 * y >= 10 else f"{100 * y:.2g} %"),
                (x, y),
                textcoords="offset points",
                xytext=offset,
                ha=ha,
                fontsize=9,
            )
        ax.set_xticks(grid[coarse])
        ax.set_xticklabels([str(int(g)) for g in grid[coarse]])
        ax.minorticks_off()
        ax.set_xlabel(r"curved-film grid points $N_\beta$")
        ax.set_ylabel(f"relative error vs $N_\\beta$ = {int(grid[-1])}")
        ax.set_title(label, fontsize=10)
        ax.margins(x=0.15, y=0.3)
        fig.tight_layout()
        fig.savefig(out / f"{stem}.png", dpi=150)
        plt.close(fig)

        lines.append(f"{key} [{unit}]")
        lines.append(
            "  " + "  ".join(f"{int(g)}: {v:.6g}" for g, v in zip(grid, values, strict=True))
        )
        lines.append(
            "  rel err vs finest: "
            + "  ".join(f"{int(g)}: {100 * e:.3g}%" for g, e in zip(grid, rel, strict=True))
        )
        if rich["monotone"]:
            lines.append(f"  Richardson: order {rich['order']:.3g}, limit {rich['limit']:.6g}")
        else:
            lines.append("  Richardson: three finest levels are not monotone -- no order/limit")
        lines.append("")
    for piece in ("out", "in"):
        write_dat(
            out / f"{piece}_separation_vs_theta.dat",
            ["theta [deg]", f"{piece.upper()} curved true separation [um]"],
            [
                point_zone(
                    f"n_beta_{r['n_beta']}",
                    [np.array(r["crank_angle_deg"]), np.array(r[f"{piece}_sep_um_per_sample"])],
                )
                for r in rows
            ],
            title=f"{piece.upper()} curved-film true separation vs crank angle, per n_beta",
        )
    text = "\n".join(lines)
    (out / "summary.txt").write_text(text, encoding="utf-8")
    print(text)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="one grid level")
    r.add_argument("--n-beta", type=int, required=True)
    r.add_argument("--out", type=pathlib.Path, required=True)
    s = sub.add_parser("report", help="collect levels, extrapolate, export")
    s.add_argument("--out", type=pathlib.Path, required=True)
    args = parser.parse_args()
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")  # cp949 console vs "µ"
    if args.cmd == "run":
        run_level(args.n_beta, args.out)
    else:
        report(args.out)


if __name__ == "__main__":
    main()
