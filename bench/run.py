"""Run the bench: ``PYTHONPATH=src python -m bench.run [experiment ...]``."""

from __future__ import annotations

import sys

from bench.evaluate import run_all, write_summary


def main(argv: list[str]) -> int:
    results = run_all(argv or None)
    if any(k.startswith("sweep_") for k in results):
        print(f"wrote {write_summary(results)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
