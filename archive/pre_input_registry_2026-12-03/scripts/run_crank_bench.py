"""Crank angle from the roller geometry instead of an encoder: accuracy on the 1800 rpm orbit.

``PYTHONPATH=src:. python scripts/run_crank_bench.py [workers]`` runs four noise seeds without
ripple, three with a 0.5 deg once-per-revolution speed ripple, and the same four seeds with the
encoder angle through today's chain (the like-for-like reference); cached per case in
``results/bench/cache/crank/``. ``python scripts/crank_bench_report.py`` writes the tables.
"""

from __future__ import annotations

import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

from bench.evaluate import crank_bench_case  # noqa: E402

CASES = (
    [(s, 0.0, "frame") for s in (1, 2, 3, 4)]
    + [(s, 0.5, "frame") for s in (1, 2, 3)]
    + [(s, 0.0, "encoder") for s in (1, 2, 3, 4)]
)


def main(argv: list[str]) -> int:
    workers = int(argv[0]) if argv else 8
    with ProcessPoolExecutor(workers) as pool:
        futs = {pool.submit(crank_bench_case, *c): c for c in CASES}
        for f in as_completed(futs):
            c = futs[f]
            try:
                r = f.result()
                print(f"{c}: {r.get('_seconds', 'cached')}", flush=True)
            except Exception as exc:  # report and keep the other cases going
                print(f"{c}: FAILED {exc!r}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
