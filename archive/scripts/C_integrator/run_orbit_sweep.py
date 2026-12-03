"""9-DOF sensitivity of the 1800 rpm orbit to one imaging condition at a time.

``PYTHONPATH=src:. python scripts/run_orbit_sweep.py [workers]`` runs every case of
``bench.evaluate.ORBIT_SWEEPS`` (cached per case in ``results/bench/cache/orbit_sweep/``),
then ``python -m bench.orbit_sweep_report`` writes the table and the .dat.
"""

from __future__ import annotations

import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

from bench.evaluate import ORBIT_BASE, ORBIT_SWEEPS, orbit_sweep_case  # noqa: E402


def cases() -> list[tuple[str, float]]:
    # the base condition is run once, under its own name
    out = [("scale", ORBIT_BASE["scale"])]
    for var, values in ORBIT_SWEEPS.items():
        out += [(var, v) for v in values if v != ORBIT_BASE[var]]
    return out


def main(argv: list[str]) -> int:
    workers = int(argv[0]) if argv else 8
    todo = cases()
    with ProcessPoolExecutor(workers) as pool:
        futs = {pool.submit(orbit_sweep_case, v, x): (v, x) for v, x in todo}
        for f in as_completed(futs):
            v, x = futs[f]
            try:
                r = f.result()
                print(f"{v}={x:g}: {r['_seconds'] if '_seconds' in r else 'cached'}", flush=True)
            except Exception as exc:  # report and keep the other cases going
                print(f"{v}={x:g}: FAILED {exc!r}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
