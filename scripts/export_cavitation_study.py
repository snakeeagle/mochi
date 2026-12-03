"""Export the cavitation-floor before/after as Tecplot pressure fields.

The 2026-08 review changed *how the cavitation floor is set* on the two bush films, and the
argument for it is a statement about the pressure field: with the clamp disabled under a gas
boundary the total **absolute** pressure ran to -11.6 MPa, which no lubricant can carry. That
is easier to see than to read, so this script writes the field itself.

Three treatments are solved **at the same kinematic state**, so the comparison isolates the
cavitation floor and nothing else:

``no_clamp``
    no cavitation limit at all (``cavitation_pressure_pa`` pushed to -1e12). For the **flat**
    film this is literally the bug as shipped: the clamp was switched off whenever end
    pressures were imposed. For the **curved** film it is a counterfactual, because that film
    had no gas boundary at all until the same revision that fixed the clamp -- it is exported
    because it shows what carrying the mistake into the new boundary would have cost.
``gumbel_0``
    classic Gumbel applied to the total field, floored at the 4.0 MPa crank side the piece is
    immersed in. Textbook Gumbel is written as "clamp at zero" because textbooks
    non-dimensionalise the ambient to zero -- that zero is the ambient, not a vacuum.
``connected``
    the rule adopted -- a film cannot fall below the lowest pressure it is connected to,
    ``min(0, p_chamber - p_bore)``.

The states come from a ``film_probe`` on the production integration, so the arguments handed
to the film solvers are exactly the ones the coupled orbit used; the fields are re-solved
through the same ``_flat_film_on_piece`` / ``_curved_film_on_piece`` wrappers (same clamps,
same grids), with only the cavitation floor changed.

This is a *fixed-state* comparison, not three converged orbits. It answers "what does the
floor do to the pressure field", not "where would the machine settle" -- the converged-orbit
answer is the loss trajectory in docs/bush_film_revision_2026-08.md section 6.

Each field is written over the **whole piece boundary**, not just the stretch the film is
solved on. The axis is therefore fixed for every crank angle -- the piece's 106.11 deg
cylindrical face, or its 11.940 mm straight flat -- and the wetted stretch is carried as a
``wetted`` flag instead. That is what makes the sealing land visibly *slide* along the beta
axis over the cycle: the land is cut in the rotor and turns with its +-10.37 deg swing while
the piece stays with the vane. Off the film the face meets gas, and the prescribed pressure
there is written in the same column, so each plot shows the complete load on the piece.

``h_film_um`` is meaningful only where ``wetted = 1``. Off the film there is no opposing
surface -- the groove is open, or the flat overhangs the vane's tip round -- so a gap is not
defined and the column is zero. Blank on ``wetted`` rather than reading it as a thin film.

Output (``results/data/cavitation/``), one file per film and piece, each holding three
transient strands (one per treatment) with SOLUTIONTIME = crank angle in degrees::

    cavitation_flat_in.dat     p(s) across the IN piece flat
    cavitation_flat_out.dat    p(s) across the OUT piece flat
    cavitation_curved_in.dat   p(beta) across the IN piece cylindrical face
    cavitation_curved_out.dat  p(beta) across the OUT piece cylindrical face

Usage::

    python scripts/export_cavitation_study.py
    python scripts/export_cavitation_study.py --samples 72
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common import frames  # noqa: E402
from mochi.common.chamber import RECESS_PRESSURE_PA, build_cycle_trace  # noqa: E402
from mochi.common.contact import DEFAULT_ASPERITY  # noqa: E402
from mochi.common.films import full_flat_contact_length_m  # noqa: E402
from mochi.common.geometry import (  # noqa: E402
    RotaryGeometry,
    SwingBush,
)
from mochi.film9.dynamics import (  # noqa: E402
    _curved_film_on_piece,
    _flat_film_on_piece,
    integrate_rotor_bush_orbit,
)
from mochi.film9.io import (  # noqa: E402
    PRODUCTION,
    point_zone,
    write_dat,
)

OUT_DIR = ROOT / "results" / "data" / "cavitation"

#: key, STRANDID, zone label, and how the floor is derived from the recorded one.
#: The three floors, as a bracket rather than a menu: no clamp at all, the highest defensible
#: floor (the crank side), and whatever production is set to. Strand 3 reads the recorded value
#: from the probe, so it always shows the shipped choice -- currently the constant zero of
#: BUSH_CAVITATION_PRESSURE_PA, previously the crank-angle-varying min(crank side, chamber). Its
#: label is written from that recorded value at export time for the same reason.
TREATMENTS = (
    ("no_clamp", 1, "no cavitation clamp", lambda recorded: -1.0e12),
    ("gumbel_0", 2, "Gumbel floor at the crank side", lambda recorded: RECESS_PRESSURE_PA),
    ("production", 3, "production floor", lambda recorded: recorded),
)

BUSH = SwingBush()
HALF_ARC_RAD = BUSH.half_arc_rad()  # piece cylindrical face, +-53.05 deg
FULL_FLAT_M = full_flat_contact_length_m(BUSH)  # 11.940 mm straight flat, fillet to fillet

#: Points used to draw each prescribed-gas stretch. The pressure is constant there, so two
#: would do; a few more keep the line visible when the stretch is nearly closed (the chamber-side
#: opening strip narrows to 1.16 deg at one end of the rotor swing).
GAS_POINTS = 21

#: Of those, how many go on the CONTACT stretch -- between the land edge and where the film
#: starts, once the surfaces have closed onto the land. It has to be sampled deliberately: it
#: is ~0.7 deg of a 106 deg face, so points spread evenly over the gas strip land in it
#: essentially never, and a field that only shows contact when a point happens to fall inside
#: reads "no contact" almost always. Where nothing has closed the stretch is zero-length and
#: these points coincide, which draws nothing.
CONTACT_POINTS = 5

#: Composite summit roughness, taken from the contact model rather than written down here so
#: the two cannot disagree. It sets the film parameter column below; ``results/data/cavitation/
#: README.txt`` quotes the value, because a Lambda column is meaningless without it.
SIGMA_M = DEFAULT_ASPERITY.roughness_m

VARIABLES = {
    "flat": ["s_mm", "p_abs_MPa", "h_film_um", "wetted", "h_gap_um", "lambda_"],
    "curved": [
        "beta_mouthpos_deg",  # piece-local, +toward the chamber, SAME on both pieces
        "beta_ccw_land_deg",  # world CCW about the land centre (legacy; ends swap IN/OUT)
        "p_abs_MPa",
        "h_film_um",
        "wetted",
        # The TRUE gap and its film parameter, over the whole sealing land -- including the
        # stretch the film has closed onto, where h_film_um is zero because there is no film
        # to report. This is where the solved film and the real surfaces differ, and it is a
        # continuous field rather than a flag, so no grid point has to land inside the (~0.7
        # deg) contact stretch for it to show. Zero off the land, where an open groove leaves
        # nothing to measure a gap from.
        "h_gap_um",
        "lambda_",
    ],
}


def collect_states(samples: int) -> list[dict]:
    """Run the production orbit once, capturing the film-solver inputs per sampled angle."""

    geometry = RotaryGeometry.default()
    records: list[dict] = []
    integrate_rotor_bush_orbit(
        geometry,
        trace=build_cycle_trace(geometry),
        film_probe=records.append,
        # From the one place the configuration is written down, so this export cannot
        # drift away from the orbit the measurements and results/ are taken on.
        **{**PRODUCTION, "samples": samples},
    )
    return records


def flat_field(
    state: dict, floor: float, side: float
) -> tuple[list, np.ndarray, np.ndarray, np.ndarray]:
    """Re-solve the flat pad at this state under ``floor``, on the **whole flat**.

    Returns ``([s_mm], h_film_um, pressure_pa, wetted)`` -- the leading list holds the
    coordinate columns so flat and curved share one shape (the curved pad has two).

    The axis spans the full 11.940 mm straight flat at every crank angle, so the wetted
    stretch can be seen to move along it. Near BDC the bottom of the flat overhangs the
    vane's tip round and stops carrying a film; that stretch is written at the crank side
    pressure it faces, and marked ``wetted = 0``.

    ``h_film_um`` is meaningful **only where wetted**. Off the pad there is no opposing
    surface at all, so a gap is not defined there -- the column is zero and must be blanked
    on ``wetted``, not read as a thin film.
    """

    film = _flat_film_on_piece(
        state["approach"],
        state["tilt"],
        state["approach_rate"],
        state["tilt_rate"],
        state["slide_speed"],
        state["length"],
        state["height"],
        state["clearance"],
        state["n_s"],
        pressure_start_pa=state["pressure_start_pa"],
        pressure_end_pa=state["pressure_end_pa"],
        cavitation_pressure_pa=floor,
        return_field=True,
        pad_centre=state.get("pad_centre", 0.0),  # records before 2026-12-03: none (pad-local s)
    )
    # s from the middle of the 11.940 mm straight, +s to the chamber-side opening. Records since
    # 2026-12-03
    # carry ``pad_centre`` and the solver already returns that coordinate; older ones were
    # centred on the WETTED pad and are shifted here.
    dry = max(FULL_FLAT_M - state["length"], 0.0)
    half = 0.5 * FULL_FLAT_M
    position = film.position_m + (0.0 if "pad_centre" in state else 0.5 * dry)
    # The dry stretch is at the low-y (crank side) end on both pieces, and the film's boundary
    # condition at that end is already the crank-side pressure -- so the two join continuously.
    dry_s = np.linspace(-half, -half + dry, GAS_POINTS)
    # The true gap over the pad, and its film parameter -- built from the pad geometry
    # rather than from film.film_m so it is the real separation whatever the solver did
    # to keep its own field open. The curved field has carried both columns; the flat one
    # did not, so the lubrication regime could be read off two of the four bush films.
    h_gap = np.concatenate(
        [
            np.zeros(GAS_POINTS),
            (state["clearance"] - state["approach"]) + film.position_m * state["tilt"],
        ]
    )
    return (
        [np.concatenate([dry_s, position]) * 1e3],
        np.concatenate([np.zeros(GAS_POINTS), film.film_m * 1e6]),
        np.concatenate(
            [np.full(GAS_POINTS, state["pressure_start_pa"]), film.pressure_pa]
        ),
        [
            np.concatenate([np.zeros(GAS_POINTS), np.ones(film.position_m.size)]),
            h_gap * 1e6,
            h_gap / SIGMA_M,
        ],
    )


def curved_field(
    state: dict, floor: float, side: float
) -> tuple[list, np.ndarray, np.ndarray, np.ndarray]:
    """Re-solve the groove arc at this state under ``floor``, on the **whole piece face**.

    Returns ``([beta_mouthpos_deg, beta_ccw_land_deg], h_film_um, pressure_pa, wetted)``.
    The two angle columns differ in *handedness*, which matters because the pieces are
    mirror images -- see results/data/cavitation/README.txt.

    The axis spans the piece's full 106.11 deg cylindrical face at every crank angle. The
    film occupies only the sealing land intersected with that face, and the land turns with
    the rotor while the piece does not -- so the wetted band **slides along this axis** over
    the cycle, between 84.18 and 86.50 deg wide. Beyond it the rotor groove is open and the
    face meets gas: the chamber-side strip at its chamber, the channel strip at the crank side.
    Those are the film's own end pressures, so the field is continuous across the band edges --
    where it is not, the cavitation floor has overridden an end value, which is exactly what
    treatment 2 does at the chamber end.

    ``h_film_um`` is meaningful **only where wetted**. Off the land there is no groove wall
    to be a gap from, so the column is zero there and must be blanked on ``wetted``.
    """

    film = _curved_film_on_piece(
        state["ecc_x"],
        state["ecc_y"],
        state["ecc_dot_x"],
        state["ecc_dot_y"],
        state["entrainment"],
        state["beta_start"],
        state["beta_end"],
        state["radius"],
        state["height"],
        state["gap"],
        state["n_beta"],
        shear_speed=state["shear_speed"],
        pressure_start_pa=state["pressure_start_pa"],
        pressure_end_pa=state["pressure_end_pa"],
        cavitation_pressure_pa=floor,
        return_field=True,
    )
    centre = state["piece_center"]
    # Each side splits: gas out to the land edge, then the contact stretch in to where the
    # film actually starts. Splitting rather than spreading is what makes contact visible.
    gas_n = GAS_POINTS - CONTACT_POINTS
    lead = np.concatenate(
        [
            np.linspace(centre - HALF_ARC_RAD, state["land_start"], gas_n, endpoint=False),
            np.linspace(state["land_start"], state["beta_start"], CONTACT_POINTS),
        ]
    )
    trail = np.concatenate(
        [
            np.linspace(state["beta_end"], state["land_end"], CONTACT_POINTS, endpoint=False),
            np.linspace(state["land_end"], centre + HALF_ARC_RAD, gas_n),
        ]
    )
    beta = np.concatenate([lead, film.beta_rad, trail])
    pressure = np.concatenate(
        [
            np.full(GAS_POINTS, state["pressure_start_pa"]),
            film.pressure_pa,
            np.full(GAS_POINTS, state["pressure_end_pa"]),
        ]
    )
    h_film = np.concatenate(
        [np.zeros(GAS_POINTS), film.film_m * 1e6, np.zeros(GAS_POINTS)]
    )
    wetted = np.concatenate(
        [np.zeros(GAS_POINTS), np.ones(film.beta_rad.size), np.zeros(GAS_POINTS)]
    )
    # Piece-local, chamber-side opening-positive: identical on both pieces (OUT therefore runs
    # clockwise in the world frame -- unavoidable, the pieces are mirrored).
    mouthpos = side * np.degrees(beta - centre)
    # World counter-clockwise about the land centre: the legacy column. Same handedness on
    # both pieces, so its two ENDS mean opposite things between IN and OUT.
    # The LAND centre, not the film's -- this legacy axis is referenced to the sealing land,
    # which does not move when the film narrows onto a contact.
    land_centre = 0.5 * (state["land_start"] + state["land_end"])
    ccw = np.degrees(beta - land_centre)
    # World-ascending beta runs backwards along the chamber-side opening-positive axis on the OUT
    # piece, so reverse. Sorting instead would be wrong: the band edges carry two points at the same
    # angle (the gas value and the film value, kept so a discontinuity there stays visible),
    # and a stable sort interleaves that pair rather than reversing it.
    # ``wetted = 0`` now has two causes and this grid cannot separate them. Beyond the land the
    # groove is open and the face meets gas; between the land edge and the film start the land
    # is there but the surfaces have closed onto it (docs 6.10). A column marking the second
    # was tried and removed: the contact stretch is ~0.7 deg of a 106 deg face, so the 21-point
    # gas sampling lands in it essentially never, and the column came out all-zero -- which
    # reads as "contact never happens" and is worse than not having it. The extent is reported
    # as a scalar instead (``minimum_curved_separation_m`` against the solved film's minimum).
    # The true gap over the land, film or not: h = gap - (e_x cos beta + e_y sin beta), the
    # same expression the contact integrates. Off the land the groove is open and there is no
    # wall to be a gap from, so it is zeroed there like h_film_um.
    on_land = (beta >= state["land_start"]) & (beta <= state["land_end"])
    h_gap = np.where(
        on_land,
        frames.curved_gap(beta, state["ecc_x"], state["ecc_y"], state["gap"]),
        0.0,
    )
    lam = h_gap / SIGMA_M
    if side < 0.0:
        mouthpos, ccw = mouthpos[::-1], ccw[::-1]
        h_film, pressure, wetted = h_film[::-1], pressure[::-1], wetted[::-1]
        h_gap, lam = h_gap[::-1], lam[::-1]
    return [mouthpos, ccw], h_film, pressure, [wetted, h_gap * 1e6, lam]


def build_zones(records: list[dict], kind: str, side: float) -> list:
    """One zone per (treatment, crank angle); the zones of a treatment share a STRANDID."""

    solver = flat_field if kind == "flat" else curved_field
    mine = [r for r in records if r["side"] == side]
    # The sampled revolution starts mid-cycle, so sort by wrapped crank angle: Tecplot plays a
    # strand in file order, and the repo's .dat convention is ascending SOLUTIONTIME.
    mine.sort(key=lambda r: float(np.degrees(r["theta_rad"]) % 360.0))
    zones = []
    for _key, strand, label, floor_of in TREATMENTS:
        seen: set[str] = set()
        for record in mine:
            angle = float(np.degrees(record["theta_rad"]) % 360.0)
            stamp = f"{angle:.9g}"
            if stamp in seen:  # duplicate wrap point; keep one zone per angle
                continue
            seen.add(stamp)
            state = record[kind]
            coords, h_film_um, pressure_pa, extras = solver(
                state, floor_of(state["cavitation_pressure_pa"]), side
            )
            zones.append(
                point_zone(
                    f"{label} theta={angle:.1f}deg",
                    [*coords, pressure_pa / 1e6, h_film_um, *extras],
                    strand_id=strand,
                    solution_time=angle,
                )
            )
    return zones


def report_summary(records: list[dict]) -> None:
    """Summarise what each floor does: how impossible the field gets, and how often."""

    print("")
    print("per-treatment summary (absolute pressure):")
    for kind, solver in (("flat", flat_field), ("curved", curved_field)):
        for _key, _strand, label, floor_of in TREATMENTS:
            worst, worst_theta, impossible, total = np.inf, 0.0, 0, 0
            for record in records:
                state = record[kind]
                floor = floor_of(state["cavitation_pressure_pa"])
                p_abs = float(np.min(solver(state, floor, record["side"])[2]))
                total += 1
                if p_abs < 0.0:
                    impossible += 1
                if p_abs < worst:
                    worst, worst_theta = p_abs, record["theta_rad"]
            angle = np.degrees(worst_theta) % 360.0
            print(
                f"  {kind:7} {label:34} min {worst / 1e6:10.2f} MPa "
                f"(theta {angle:5.1f} deg)  impossible at {impossible:3d}/{total} states"
            )
    print("  a lubricant cannot be pulled below its vapour pressure, so any negative")
    print("  absolute pressure marks a state the model must not be allowed to occupy.")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Export the cavitation-floor pressure study.")
    parser.add_argument("--samples", type=int, default=180)
    args = parser.parse_args(argv)

    print(f"integrating the coupled orbit ({args.samples} samples) ...", flush=True)
    records = collect_states(args.samples)
    print(f"  captured {len(records)} piece-states", flush=True)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for kind in ("flat", "curved"):
        for name, side in (("in", 1.0), ("out", -1.0)):
            zones = build_zones(records, kind, side)
            path = write_dat(
                OUT_DIR / f"cavitation_{kind}_{name}.dat",
                VARIABLES[kind],
                zones,
                title=(
                    f"{name.upper()} piece {kind} film pressure under three cavitation floors "
                    f"(strand 1 = no clamp, 2 = Gumbel at the crank side, 3 = production floor)"
                ),
            )
            print(f"  wrote {path.relative_to(ROOT)}  ({len(zones)} zones)", flush=True)

    report_summary(records)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
