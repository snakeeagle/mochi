"""Compressor friction under each candidate cavitation floor, on converged orbits.

The Gumbel floor is a modelling choice, not a measurement, and four candidates have been on
the table (`docs/bush_film_revision_2026-08.md` 6.8):

    0 MPa absolute        the shipped choice, matching Tanaka 2002 on this same bush/blade pair
    min(crank side, chamber)  the superseded rule -- the lowest pressure the film is connected to
    4.0 MPa (crank side)      clamp at the crank-side boundary
    none                  keep the negative lobe

Everything else is held at the production configuration, so the only thing varying is the
floor. Earlier comparisons of these were made at **fixed states**, which cannot show how the
floor changes the trajectory the piece settles into; these are converged orbits.

Caching, resume and stale-cache detection come from :mod:`mochi.film9.io` -- see there for
why each exists. One case is several minutes, so run them one at a time::

    python scripts/measure_cavitation_floors.py --only 1     # ... 2, 3, 4
    python scripts/measure_cavitation_floors.py              # table once all are cached
"""

from __future__ import annotations

import argparse
import io
import pathlib
import sys

import numpy as np

# The labels are Korean; on a cp949 console the default encoder mangles them.
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", line_buffering=True)

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from mochi.common.chamber import RECESS_PRESSURE_PA  # noqa: E402
from mochi.film9.io import (  # noqa: E402
    CaseSpec,
    compare,
    point_zone,
    render_table,
    run_cases,
    write_dat,
)

#: ``None`` selects the superseded crank-angle-varying rule; a float is an absolute constant.
#: ``-1e12`` is "no clamp" -- far below anything the field reaches, so the maximum never binds.
CASES = (
    CaseSpec("0 MPa 절대 (생산)", {"cavitation_pressure_pa": 0.0}),
    CaseSpec("min(크랭크 쪽, 챔버)", {"cavitation_pressure_pa": None}),
    CaseSpec("4.0 MPa (크랭크 쪽)", {"cavitation_pressure_pa": RECESS_PRESSURE_PA}),
    CaseSpec("클램프 없음", {"cavitation_pressure_pa": -1.0e12}),
)

OUT_DIR = pathlib.Path(__file__).resolve().parents[1] / "results" / "data" / "orbit"
CACHE = OUT_DIR / "loss_by_cavitation_floor.json"
DAT = OUT_DIR / "loss_by_cavitation_floor.dat"


def export(rows: list[dict]) -> None:
    """Tecplot point zone, one row per floor."""

    floors = []
    for case in CASES:
        floor = case.overrides["cavitation_pressure_pa"]
        # "no clamp" has no meaningful floor; NaN keeps it off a floor axis instead of
        # dragging one out to -1e6 MPa.
        floors.append(float("nan") if floor is None or floor < -1.0 else floor / 1e6)
    channels = [k for k in rows[0] if k not in ("label", "fingerprint")]
    write_dat(
        DAT,
        ["case", "floor_mpa", *channels],
        [
            point_zone(
                "loss by cavitation floor",
                [
                    np.arange(1.0, len(rows) + 1.0),
                    np.array(floors),
                    *(np.array([r[key] for r in rows]) for key in channels),
                ],
            )
        ],
        title=(
            "Compressor friction by cavitation floor, production physics otherwise "
            "(case 1 = 0 MPa abs, 2 = min(crank side,chamber), 3 = 4.0 MPa, 4 = no clamp)"
        ),
    )
    print(f"wrote {DAT}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", type=int, help="run just this case (1-based)")
    args = parser.parse_args()

    rows = run_cases(CASES, CACHE, only=args.only)
    if len(rows) == len(CASES):
        export(rows)
    print()
    print(render_table(rows))
    print()
    print(compare(rows))


if __name__ == "__main__":
    main()
