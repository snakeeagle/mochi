"""Periodicity check for the clearance sweep: rerun a case with more revolutions.

The study runs the production 4 revolutions. With a dug bush the pieces rattle, so this
reruns a case with ``--revolutions`` (default 8) and compares the last revolution with the
4-revolution result: if the orbit is periodic the two agree.

Writes ``results/clearance_study/periodicity/<case>_<n>rev.npz`` and prints the differences.
Usage: ``PYTHONPATH=src python scripts/check_clearance_periodicity.py seer_a_3600rpm_dig100``
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import fields, replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import run_clearance_study as rcs  # noqa: E402

from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.geometry import RotaryGeometry, SwingBush  # noqa: E402
from mochi.common.rigid_body import BUSH_PIECE_MASS_KG  # noqa: E402
from mochi.film9.dynamics import integrate_rotor_bush_orbit  # noqa: E402

OUT = ROOT / "results" / "clearance_study" / "periodicity"
COMPARE = [
    "in_curved_separation_m",
    "out_curved_separation_m",
    "in_piece_x_m",
    "in_piece_y_m",
    "rotor_attitude_deviation_rad",
]


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("--revolutions", type=int, default=8)
    args = ap.parse_args(argv)
    key, rpm, dig = rcs.all_cases()[args.case]
    cond = rcs.CONDITIONS[key]
    geometry = replace(RotaryGeometry.default(), frequency_hz=rpm / 60.0)
    bush = rcs.dug_bush(dig)
    mass = BUSH_PIECE_MASS_KG * rcs.piece_area_m2(bush) / rcs.piece_area_m2(SwingBush())
    settings = {**rcs.SETTINGS, "revolutions": args.revolutions}  # the study's film grids
    orbit = integrate_rotor_bush_orbit(
        geometry,
        trace=build_cycle_trace(geometry, bush=bush),
        bush=bush,
        piece_mass_kg=mass,
        recess_pressure_pa=cond.recess_pa,
        suction_port_pressure_pa=cond.suction_pa,
        discharge_port_pressure_pa=cond.discharge_pa,
        polytropic_exponent=cond.polytropic_exponent,
        **settings,
    )
    OUT.mkdir(parents=True, exist_ok=True)
    rec = {
        f.name: np.asarray(getattr(orbit, f.name), dtype=float)
        for f in fields(orbit)
        if not isinstance(getattr(orbit, f.name), dict) and getattr(orbit, f.name) is not None
    }
    np.savez(OUT / f"{args.case}_{args.revolutions}rev.npz", **rec)

    ref = np.load(rcs.OUT / args.case / "orbit.npz")
    result = {"case": args.case, "revolutions": args.revolutions}
    for name in COMPARE:
        a, b = np.asarray(ref[name]), rec[name]
        result[name] = {
            "max_abs_diff": float(np.max(np.abs(a - b))),
            "range_4rev": float(np.ptp(a)),
        }
    for name in (
        "bush_friction_power_w",
        "curved_friction_power_w",
        "flat_friction_power_w",
        "curved_poiseuille_friction_power_w",
    ):
        result[name] = {"4rev": float(ref[name]), f"{args.revolutions}rev": float(rec[name])}
    text = json.dumps(result, indent=1)
    (OUT / f"{args.case}_{args.revolutions}rev.json").write_text(text, encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
