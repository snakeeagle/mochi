"""Field-kit self test: run the field analysis on the bundled synthetic recording and compare
with its known answer (``sample_truth.csv``, written by scripts/build_field_kit.py --sample).

    python -m bench.field_check SAMPLE_DIR TRUTH_CSV OUTPUT_DIR
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np

from bench.field import DOF_LABELS, GAPS, run


def _read(path: Path) -> dict[str, np.ndarray]:
    with Path(path).open(encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def main(argv: list[str]) -> int:
    if len(argv) < 3:
        print(__doc__)
        return 2
    out = run(Path(argv[0]), Path(argv[2]), None)
    truth = _read(Path(argv[1]))
    dof = _read(out / "dof_9.csv")
    gap = _read(out / "clearance_4.csv")
    dth = (dof["theta_deg"] - truth["theta_deg"] + 180.0) % 360.0 - 180.0
    lines = ["", "self test against the known answer (RMS over the frames)"]
    lines.append(f"  crank angle      {np.sqrt(np.mean(dth**2)):.4f} deg")
    for name, _ in DOF_LABELS:
        unit = "urad" if name.endswith("urad") else "um"
        lines.append(f"  {name:<16} {np.sqrt(np.mean((dof[name] - truth[name]) ** 2)):.3f} {unit}")
    for k in GAPS:
        meas = gap[f"{k[:-3]}_meas_um"]
        lines.append(f"  {k:<16} {np.sqrt(np.mean((meas - truth[k]) ** 2)):.3f} um")
    ok = np.sqrt(np.mean(dth**2)) < 0.5
    lines.append("RESULT: " + ("OK" if ok else "CHECK -- crank angle off by more than 0.5 deg"))
    text = "\n".join(lines)
    print(text)
    (out / "self_test.txt").write_text(text + "\n", encoding="utf-8")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
