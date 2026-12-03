"""How the bush load splits between the oil film and asperity contact, by lubrication regime.

Greenwood-Tripp contact and the Reynolds film share the load: the total force on a piece is
``F_film + F_asperity``. Which one dominates is set by the **film parameter**

    Lambda = h / sigma            (Tallian's specific film thickness)

with the usual reading: ``Lambda < 1`` boundary, ``1-3`` mixed, ``> 3`` full film. Greenwood-
Tripp itself collapses over that range -- its ``F_{5/2}(H)`` fit falls by ~1760x between
Lambda = 1 and 3 and is identically zero at Lambda = 4 -- so the split is a strong function of
Lambda rather than a slowly varying one.

This script measures the split the coupled orbit actually produces, per film and per Lambda
band, so a change to the piece equations of motion can be judged on whether it moved the
**regime**, not just the friction total.

The states come from a ``film_probe`` on the production integration, so every force here is
re-derived from the exact arguments the solver saw -- no re-deriving the pose, no sign slips.

    python scripts/measure_load_sharing.py [--samples 180] [--json out.json]

Reading the output: bands are quoted with the share of crank angles that land in them, the
cycle-mean film and asperity force **within that band**, and the load-weighted asperity share.
A band with no angles is omitted. Bush loss carries a few-percent trajectory noise floor (see
CHANGES.md on the cycle-average endpoint fix), so treat sub-percent moves between runs as
noise, not signal.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys
from math import hypot

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.contact import AsperityParams  # noqa: E402
from mochi.common.geometry import RotaryGeometry  # noqa: E402
from mochi.film9.dynamics import (  # noqa: E402
    _curved_asperity_contact,
    _curved_film_on_piece,
    _flat_asperity_contact,
    _flat_film_on_piece,
    integrate_rotor_bush_orbit,
)
from mochi.film9.io import PRODUCTION, physics_fingerprint  # noqa: E402

#: Lambda band edges. The 1 / 3 boundaries are Tallian's; 2 splits the wide mixed band so a
#: shift inside it is visible rather than averaged away.
BANDS = ((-np.inf, 1.0), (1.0, 2.0), (2.0, 3.0), (3.0, np.inf))
BAND_NAMES = ("<1 boundary", "1-2 mixed", "2-3 mixed", ">3 full film")


def collect_states(samples: int) -> list[dict]:
    """Run the production orbit once, capturing the film-solver inputs per sampled angle.

    The configuration comes from :data:`mochi.film9.io.PRODUCTION` rather than being spelt
    out here, so this cannot quietly drift away from what the other measurements run.
    """

    geometry = RotaryGeometry.default()
    records: list[dict] = []
    integrate_rotor_bush_orbit(
        geometry,
        trace=build_cycle_trace(geometry),
        film_probe=records.append,
        **{**PRODUCTION, "samples": samples},
    )
    return records


def forces_at(state: dict, asperity: AsperityParams) -> dict:
    """Film and asperity force for both of this piece's films, at one crank angle.

    Returns magnitudes in newtons plus the **true** (pre-floor) separation of each film, which
    is what sets Lambda. The film force is the solved Reynolds reaction; the asperity force is
    Greenwood-Tripp on the same surfaces over the same interval -- the two describe one
    surface pair, which is what makes the ratio meaningful.
    """

    c, f = state["curved"], state["flat"]

    arc = _curved_film_on_piece(
        c["ecc_x"],
        c["ecc_y"],
        c["ecc_dot_x"],
        c["ecc_dot_y"],
        c["entrainment"],
        c["beta_start"],
        c["beta_end"],
        c["radius"],
        c["height"],
        c["gap"],
        c["n_beta"],
        shear_speed=c["shear_speed"],
        pressure_start_pa=c["pressure_start_pa"],
        pressure_end_pa=c["pressure_end_pa"],
        cavitation_pressure_pa=c["cavitation_pressure_pa"],
    )
    asp_cx, asp_cy, _load = _curved_asperity_contact(
        c["ecc_x"],
        c["ecc_y"],
        c["beta_start"],
        c["beta_end"],
        c["radius"],
        c["height"],
        c["gap"],
        asperity,
        c["n_beta"],
    )

    slider = _flat_film_on_piece(
        f["approach"],
        f["tilt"],
        f["approach_rate"],
        f["tilt_rate"],
        f["slide_speed"],
        f["length"],
        f["height"],
        f["clearance"],
        f["n_s"],
        pressure_start_pa=f["pressure_start_pa"],
        pressure_end_pa=f["pressure_end_pa"],
        cavitation_pressure_pa=f["cavitation_pressure_pa"],
        pad_centre=f.get("pad_centre", 0.0),  # records before 2026-12-03: none (pad-local s)
    )
    asp_flat, _moment = _flat_asperity_contact(
        f["approach"],
        f["tilt"],
        f["clearance"],
        asperity,
        f["length"],
        f["height"],
        f["n_s"],
        pad_centre=f.get("pad_centre", 0.0),
    )

    return {
        "curved_film_n": hypot(arc.force_x_n, arc.force_y_n),
        "curved_asp_n": hypot(asp_cx, asp_cy),
        "curved_sep_m": arc.min_separation_m,
        "flat_film_n": abs(slider.normal_force_n),
        "flat_asp_n": abs(asp_flat),
        "flat_sep_m": slider.min_separation_m,
    }


def tabulate(records: list[dict], asperity: AsperityParams) -> dict:
    """Bin every (film, piece) by Lambda and sum the two load paths in each band."""

    sigma = asperity.roughness_m
    rows: dict[tuple[str, str], list[tuple[float, float, float]]] = {}
    for state in records:
        piece = "IN" if state["side"] > 0.0 else "OUT"
        got = forces_at(state, asperity)
        for film in ("curved", "flat"):
            rows.setdefault((film, piece), []).append(
                (
                    got[f"{film}_sep_m"] / sigma,
                    got[f"{film}_film_n"],
                    got[f"{film}_asp_n"],
                )
            )

    out: dict = {"sigma_m": sigma, "films": {}}
    for key, samples in sorted(rows.items()):
        lam = np.array([s[0] for s in samples])
        f_film = np.array([s[1] for s in samples])
        f_asp = np.array([s[2] for s in samples])
        total = f_film.sum() + f_asp.sum()
        bands = []
        for (lo, hi), name in zip(BANDS, BAND_NAMES, strict=True):
            sel = (lam >= lo) & (lam < hi)
            if not sel.any():
                continue
            band_film, band_asp = f_film[sel].mean(), f_asp[sel].mean()
            denom = band_film + band_asp
            bands.append(
                {
                    "band": name,
                    "angle_fraction": float(sel.mean()),
                    "mean_film_n": float(band_film),
                    "mean_asp_n": float(band_asp),
                    "asp_share": float(band_asp / denom) if denom > 0.0 else 0.0,
                    "load_fraction": float((f_film[sel].sum() + f_asp[sel].sum()) / total)
                    if total > 0.0
                    else 0.0,
                }
            )
        out["films"]["_".join(key)] = {
            "lambda_min": float(lam.min()),
            "lambda_median": float(np.median(lam)),
            "lambda_max": float(lam.max()),
            "mean_film_n": float(f_film.mean()),
            "mean_asp_n": float(f_asp.mean()),
            "asp_share": float(f_asp.sum() / total) if total > 0.0 else 0.0,
            "bands": bands,
        }
    return out


def render(table: dict) -> str:
    """One block per film, bands inside it, plus a whole-cycle row."""

    lines = [
        f"sigma = {table['sigma_m'] * 1e6:.3f} um     "
        f"Lambda = (true separation) / sigma,  asperity share = F_asp / (F_film + F_asp)",
        "",
        f"{'film':7}{'piece':6}{'Lambda band':>14}{'angles':>9}{'F_film(N)':>11}"
        f"{'F_asp(N)':>10}{'asp share':>11}{'of load':>9}",
        "-" * 77,
    ]
    for name, block in table["films"].items():
        film, piece = name.split("_")
        for i, band in enumerate(block["bands"]):
            lines.append(
                f"{film if i == 0 else '':7}{piece if i == 0 else '':6}"
                f"{band['band']:>14}{100 * band['angle_fraction']:8.1f}%"
                f"{band['mean_film_n']:11.1f}{band['mean_asp_n']:10.1f}"
                f"{100 * band['asp_share']:10.1f}%{100 * band['load_fraction']:8.1f}%"
            )
        lines.append(
            f"{'':13}{'CYCLE':>14}{'':9}{block['mean_film_n']:11.1f}"
            f"{block['mean_asp_n']:10.1f}{100 * block['asp_share']:10.1f}%"
            f"{'':9}   Lambda {block['lambda_min']:.2f} .. {block['lambda_max']:.2f}"
            f"  (median {block['lambda_median']:.2f})"
        )
        lines.append("")
    return "\n".join(lines)


#: Boundary -> full film, dark to light. Ordered with BAND_NAMES.
_BAND_COLORS = ("#8c2d1e", "#c0392b", "#e08a5a", "#2166ac")


def render_figure(table: dict, path: pathlib.Path) -> pathlib.Path:
    """Plot how each bush film splits its cycle across the lubrication regimes.

    The Lambda binning has been measured for a while and reported only as a table; this is the
    first figure of it. It answers what the friction total cannot: a piece can lose the same
    watts with the load on the oil or on the asperities, and only the split says which.

    Stacked by **fraction of the cycle** rather than by load, with the asperity share written
    inside each band. Height then reads as "how much of the revolution this film spends in this
    regime" and the number as "how much of the load the asperities carry while it is there" --
    two different quantities that one stacked-load bar would blur together.

    Lambda here is the film's own separation at each crank angle, so the median under each
    label is a median over angles, not over the grid points of an arc. On the curved films
    those differ by more than an order of magnitude: the wide side of an eccentric arc sits at
    Lambda ~ 68 while the minimum is at ~0.7, and only the minimum sets the regime.
    """

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    films = list(table["films"])
    fig, ax = plt.subplots(figsize=(9.4, 5.6), dpi=140)
    ax.set_axisbelow(True)
    ax.grid(True, axis="y", color="#e2e5ea", lw=0.7)

    for x, key in enumerate(films):
        by_band = {b["band"]: b for b in table["films"][key]["bands"]}
        bottom = 0.0
        for name, color in zip(BAND_NAMES, _BAND_COLORS, strict=True):
            band = by_band.get(name)
            if band is None:
                continue
            height = band["angle_fraction"]
            ax.bar(
                x,
                height,
                bottom=bottom,
                width=0.62,
                color=color,
                edgecolor="white",
                lw=0.8,
                zorder=2,
                label=name if x == 0 else None,
            )
            # Only where the segment can hold the text: a label spilling out of its own bar is
            # worse than no label (results/ plotting convention).
            if height > 0.075:
                ax.text(
                    x,
                    bottom + 0.5 * height,
                    f"{band['asp_share']:.0%}",
                    ha="center",
                    va="center",
                    fontsize=9.5,
                    color="white",
                    zorder=3,
                )
            bottom += height

    labels = []
    for key in films:
        median = table["films"][key]["lambda_median"]
        labels.append(key.replace("_", " ") + "\n" + rf"median $\Lambda$ = {median:.2f}")
    ax.set_xticks(range(len(films)))
    ax.set_xticklabels(labels, fontsize=10)
    ax.set_ylim(0.0, 1.0)
    ax.set_ylabel("fraction of the cycle spent in the band")
    ax.set_title(
        "Bush films by lubrication regime\n"
        "bar height = share of cycle,  number inside = asperity share of the load",
        fontsize=11.5,
    )
    sigma_um = table["sigma_m"] * 1e6
    ax.legend(
        title=rf"$\Lambda = h/\sigma$   ($\sigma$ = {sigma_um:.3f} um)",
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        frameon=False,
        fontsize=9.5,
    )
    ax.text(
        1.01,
        0.02,
        f"physics {table.get('fingerprint', 'unstamped')}",
        transform=ax.transAxes,
        fontsize=8,
        color="#8a8f98",
    )
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)
    return path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=180, help="crank angles per cycle")
    parser.add_argument("--json", type=pathlib.Path, help="also write the raw table here")
    parser.add_argument(
        "--png", type=pathlib.Path, help="also plot the regime split to this path"
    )
    args = parser.parse_args()

    records = collect_states(args.samples)
    table = tabulate(records, AsperityParams())
    # Stamped for the same reason the orbit caches are: a load-sharing table quoted next to
    # scalars from a different physics revision is worse than no table.
    table["fingerprint"] = physics_fingerprint()
    print(render(table))
    print(f"physics fingerprint {table['fingerprint']}")
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(table, indent=2), encoding="utf-8")
        print(f"wrote {args.json}")
    if args.png:
        print(f"wrote {render_figure(table, args.png)}")


if __name__ == "__main__":
    main()
