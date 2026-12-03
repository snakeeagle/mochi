"""The plate depths between the diagnosis runs, for the jet-direction map (2026-11-09).

    PYTHONPATH=src python scripts/jet_direction_runs.py [--workers 10]

Runs ``fluctuation_diag.run_one`` unchanged (base label: grid 162 / 242 from the grid
convergence test, rtol 1e-5, 4 spin-up + 10 analysed revolutions, 720 samples per revolution,
end flows of all four films) for delta = 20, 30, 40, 60, 70, 80, 90 um under SEER A and the
product pressure. The runs go to ``results/jet_direction/runs`` instead of
``results/fluctuation_diag/runs`` so that the diagnosis tables, which read every file in their
folder, stay as they are. Resumes: a run with the current physics fingerprint is skipped.
"""

from __future__ import annotations

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]

import fluctuation_diag as fd  # noqa: E402  (also caps the BLAS threads per process)

OUT = ROOT / "results" / "jet_direction"
RUNS = OUT / "runs"
DIGS = (20, 30, 40, 60, 70, 80, 90)


def _one(name: str) -> str:
    fd.RUNS = RUNS  # spawned workers import fd afresh: redirect in the worker itself
    t0 = time.perf_counter()
    line = fd.run_one(name)
    return f"{line} (wall {time.perf_counter() - t0:.0f} s)"


def names() -> list[str]:
    # deepest first: they take longest
    return [f"{c}_dig{d:03d}_base" for d in sorted(DIGS, reverse=True) for c in fd.CONDITIONS]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=10)
    args = parser.parse_args()
    RUNS.mkdir(parents=True, exist_ok=True)
    log = OUT / "run_log.txt"
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = {pool.submit(_one, n): n for n in names()}
        for job in as_completed(jobs):
            try:
                line = job.result()
            except Exception as err:  # keep going
                line = f"{jobs[job]}: FAILED {type(err).__name__}: {err}"
            stamped = f"{time.strftime('%H:%M:%S')} {line}"
            print(stamped, flush=True)
            with open(log, "a", encoding="utf-8") as handle:
                handle.write(stamped + "\n")


if __name__ == "__main__":
    main()
