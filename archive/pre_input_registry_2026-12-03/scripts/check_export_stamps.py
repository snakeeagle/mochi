"""Report which exported .dat files were written by a superseded model.

Every .dat under ``results/`` carries a ``DATASETAUXDATA physics="..."`` digest of the source
that produced it (``mochi.film9.io.write_dat``). This compares those against the physics loaded
now and names the files that no longer match, so a figure or a Tecplot layout built on stale
data can be told apart from one built on current data -- which by eye it cannot.

Exits non-zero when anything is stale, so it can gate a release of results.

Usage::

    python scripts/check_export_stamps.py            # results/data
    python scripts/check_export_stamps.py some/dir
"""

from __future__ import annotations

import argparse
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.film9.io import physics_fingerprint, stale_exports  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "directory", nargs="?", default=str(ROOT / "results" / "data"),
        help="directory to scan recursively (default: results/data)",
    )
    args = parser.parse_args(argv)

    directory = pathlib.Path(args.directory)
    if not directory.exists():
        print(f"{directory} does not exist -- nothing exported yet.")
        return 0

    current = physics_fingerprint()
    stale = stale_exports(directory)
    total = sum(1 for _ in directory.rglob("*.dat"))
    print(f"physics now: {current}")
    print(f"{total - len(stale)}/{total} exported .dat files match it.")
    if not stale:
        return 0

    print("\nstale (regenerate before quoting):")
    for path, stamp in stale:
        print(f"  {stamp:>12}  {path.relative_to(directory)}  <- {_producer(path)}")
    return 1


#: Which script writes what. Named per file rather than printed as a blanket list, because
#: ``generate_results.py --data-only`` does NOT cover everything under results/data -- the
#: cavitation floors and the cavitation fields have their own runs, and finding that out by
#: running the wrong one costs minutes of integration.
_PRODUCERS: tuple[tuple[str, str], ...] = (
    ("cavitation/cavitation_", "python scripts/export_cavitation_study.py --samples 180"),
    ("orbit/loss_by_cavitation_floor", "python scripts/measure_cavitation_floors.py"),
    ("orbit/", "python scripts/generate_results.py --data-only"),
    ("validation/reynolds_", "python scripts/generate_results.py --data-only"),
)


def _producer(path: pathlib.Path) -> str:
    """The command that rewrites this file, or a note that nothing in the tree does."""

    key = path.as_posix()
    for suffix, command in _PRODUCERS:
        if suffix in key:
            return command
    # Said plainly rather than guessed at. `validation/reference_bush_film.dat` is the live
    # example: it mixes J08's digitised measurement with model output, and no script in
    # scripts/ writes it, so its model columns cannot be brought up to date at all. That is
    # worth seeing rather than papering over with a command that would not work.
    return "no script in scripts/ writes this -- check before trusting its model columns"


if __name__ == "__main__":
    raise SystemExit(main())
