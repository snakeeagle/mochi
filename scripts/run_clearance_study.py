"""R22 rig cases and the bush-clearance (dig-depth) sweep, 2026-11-03.

Two pressure conditions measured on the R22 rig, each at the speeds that have stable footage,
with the drawing bush; then, at 3600 rpm, the bush contour offset inward by a dig depth
``Delta_p`` = 10 ... 100 um in 10 um steps (curved face and flat face both, fillet centres
fixed), piece mass scaled by the remaining area. See CLEARANCE_STUDY.md.

Pressures (user, 2026-11-03; all gauge readings + 1 atm, crank side as given):

* SEER A: 5.73 / 16.06 kgf/cm^2G -> 6.763 / 17.093 kgf/cm^2A, crank-side pressure 16 kgf/cm^2G =
17.033 A, polytropic n = 1.10 (R22, 10 K superheat).
* Pressure condition 2 (product pressure, "pressure stable" footage only): 5.73 / 22.92
  kgf/cm^2G -> 6.763 / 23.953 kgf/cm^2A, crank-side pressure 4.0 MPa abs, n = 1.09 (R22, 10 K
  superheat).

Each case writes ``results/clearance_study/cases/<case>/``: ``orbit.npz`` (every field,
fingerprinted), ``prediction.csv`` / ``prediction.dat`` (per crank angle, the columns of
``scripts/predict_speed_sweep.py``) and ``meta.json``. A case whose ``meta.json`` carries the
current physics fingerprint is skipped.

Usage::

    PYTHONPATH=src python scripts/run_clearance_study.py --list
    PYTHONPATH=src python scripts/run_clearance_study.py --workers 8     # every case
    PYTHONPATH=src python scripts/run_clearance_study.py seer_a_3600rpm_dig000
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, fields, replace
from math import atan2, pi, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import predict_speed_sweep as pss  # noqa: E402

from mochi.common import inputs, preflight  # noqa: E402
from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.geometry import MM, RotaryGeometry, SwingBush  # noqa: E402
from mochi.common.rigid_body import BUSH_PIECE_MASS_KG  # noqa: E402
from mochi.film9.dynamics import integrate_rotor_bush_orbit  # noqa: E402
from mochi.film9.io import PRODUCTION, physics_fingerprint, point_zone, write_dat  # noqa: E402

OUT = ROOT / "results" / "clearance_study" / "cases"
#: The cases this study runs; their values are in inputs/cases/<key>.toml (since 2026-12-03).
CONDITION_KEYS = ("seer_a", "pc2")


@dataclass(frozen=True)
class Condition:
    """One study case as read from ``inputs/cases/`` (the shape older scripts import)."""

    label: str
    suction_pa: float
    discharge_pa: float
    recess_pa: float
    polytropic_exponent: float
    speeds_rpm: tuple[int, ...]


def conditions() -> dict[str, Condition]:
    """The study cases from the input registry, keyed as before."""

    out = {}
    for key in CONDITION_KEYS:
        case = inputs.current().case(key)
        out[key] = Condition(
            case.label,
            case.suction_pa,
            case.discharge_pa,
            case.recess_pa,
            case.polytropic_exponent,
            case.speeds_rpm,
        )
    return out


CONDITIONS = conditions()
SWEEP_RPM = 3600
DIGS_UM = tuple(range(0, 101, 10))
#: Film grids of the study (user 2026-11-03): flat 162 / curved 242 nodes, twice the production
#: 81 / 121 (inputs/numerics.toml [clearance_study]). The grid study on Pressure condition 2 at
#: 100 um dig (CLEARANCE_STUDY.md 6.6) puts the converging end flows within ~2-3 % and the bush
#: loss within ~3 % there; run time does not depend on the grid. The first run at 81 / 121 is
#: kept in results/clearance_study_ns081_nb121/.
GRID = {
    "n_s": inputs.current().numerics.clearance_study.n_s,
    "n_beta": inputs.current().numerics.clearance_study.n_beta,
}
SETTINGS = {**PRODUCTION, **GRID}


def dug_bush(dig_um: float) -> SwingBush:
    """Drawing bush with its whole contour offset inward by ``dig_um``.

    Curved radius and fillet radius shrink by the dig, the flat moves away from the piece
    centre by it; the fillet centres -- hence the arc span and the straight-flat length --
    stay where they are.
    """

    base = SwingBush()
    d = dig_um * 1.0e-6
    return replace(
        base,
        piece_outer_radius_m=base.piece_outer_radius_m - d,
        flat_offset_m=base.flat_offset_m + d,
        fillet_radius_m=base.fillet_radius_m - d,
    )


def piece_area_m2(bush: SwingBush, n: int = 4000) -> float:
    """Exact-to-sampling area of one piece (segment with two rounded corners)."""

    r, f, d = bush.piece_outer_radius_m, bush.fillet_radius_m, bush.flat_offset_m
    yc = sqrt((r - f) ** 2 - (d + f) ** 2)
    phi_t = atan2(yc, d + f)
    pts = [(d + f + f * np.cos(a), -yc + f * np.sin(a)) for a in np.linspace(pi, 2 * pi - phi_t, n)]
    pts += [(r * np.cos(a), r * np.sin(a)) for a in np.linspace(-phi_t, phi_t, n)]
    pts += [(d + f + f * np.cos(a), yc + f * np.sin(a)) for a in np.linspace(phi_t, pi, n)]
    xy = np.asarray(pts)
    x, y = xy[:, 0], xy[:, 1]
    return 0.5 * abs(float(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1))))


def all_cases() -> dict[str, tuple[str, int, int]]:
    cases: dict[str, tuple[str, int, int]] = {}
    for key, cond in CONDITIONS.items():
        for rpm in cond.speeds_rpm:
            cases[f"{key}_{rpm}rpm_dig000"] = (key, rpm, 0)
        for dig in DIGS_UM[1:]:
            cases[f"{key}_{SWEEP_RPM}rpm_dig{dig:03d}"] = (key, SWEEP_RPM, dig)
    return cases


def _case_is_current(meta: dict, cond: Condition) -> bool:
    """The cached case still has today's case values (the fingerprint does not cover a case).

    Since 2026-12-03 ``meta.json`` carries the ``inputs`` stamp; older ones have the four case
    values written out, which is enough to tell.
    """

    if "inputs" in meta:
        return preflight.stamp_status(meta["inputs"])[0] == "ok"
    pairs = (
        ("suction_pa", cond.suction_pa),
        ("discharge_pa", cond.discharge_pa),
        ("recess_pa", cond.recess_pa),
        ("polytropic_exponent", cond.polytropic_exponent),
    )
    return all(k in meta and not inputs.differences({k: meta[k]}, {k: v}) for k, v in pairs)


def run_case(name: str) -> str:
    key, rpm, dig = all_cases()[name]
    cond = CONDITIONS[key]
    folder = OUT / name
    fingerprint = physics_fingerprint()
    meta_path = folder / "meta.json"
    if meta_path.exists():
        old = json.loads(meta_path.read_text(encoding="utf-8"))
        if (
            old.get("fingerprint") == fingerprint
            and old.get("settings") == SETTINGS
            and _case_is_current(old, cond)
        ):
            return f"{name}: cached"

    geometry = replace(RotaryGeometry.default(), frequency_hz=rpm / 60.0)
    bush = dug_bush(dig)
    mass_ratio = piece_area_m2(bush) / piece_area_m2(SwingBush())
    piece_mass = BUSH_PIECE_MASS_KG * mass_ratio
    started = time.perf_counter()
    orbit = integrate_rotor_bush_orbit(
        geometry,
        trace=build_cycle_trace(geometry, bush=bush),
        bush=bush,
        piece_mass_kg=piece_mass,
        recess_pressure_pa=cond.recess_pa,
        suction_port_pressure_pa=cond.suction_pa,
        discharge_port_pressure_pa=cond.discharge_pa,
        polytropic_exponent=cond.polytropic_exponent,
        inputs_declared=inputs.resolve(key) if dig == 0 else None,
        declare_reason=(
            f"판 깊이 δ = {dig} µm: 부시 윤곽을 안쪽으로, 조각 질량을 남은 면적 비로 "
            "(CLEARANCE_STUDY.md)"
            if dig
            else None
        ),
        label=f"run_clearance_study {name}",
        **SETTINGS,
    )
    wall = time.perf_counter() - started

    folder.mkdir(parents=True, exist_ok=True)
    record: dict[str, object] = {}
    for item in fields(orbit):
        value = getattr(orbit, item.name)
        if isinstance(value, dict) or value is None:
            continue
        record[item.name] = np.asarray(value, dtype=float)
    for ch, values in (orbit.sample_channels or {}).items():
        record[f"ch_{ch}"] = np.asarray(values, dtype=float)
    record.update(rpm=float(rpm), dig_um=float(dig), fingerprint=fingerprint, wall_s=wall)
    np.savez(folder / "orbit.npz", **record)

    data = pss.table(geometry, orbit)
    data = data[np.argsort(data[:, 0])]
    header = (
        f"# {cond.label}, {rpm} rpm, bush dug {dig} um, physics {fingerprint}; last of "
        f"{SETTINGS['revolutions']} revolutions, film grids n_s {SETTINGS['n_s']} / n_beta "
        f"{SETTINGS['n_beta']}; suction {cond.suction_pa / 1e6:.4f} / "
        f"discharge {cond.discharge_pa / 1e6:.4f} / crank side {cond.recess_pa / 1e6:.4f} MPa abs; "
        f"contact = separation < {pss.CONTACT_LAMBDA:g} sigma\n"
    )
    with open(folder / "prediction.csv", "w", newline="", encoding="utf-8") as handle:
        handle.write(header)
        writer = csv.writer(handle)
        writer.writerow(pss.COLUMNS)
        writer.writerows([[f"{v:.6g}" for v in row] for row in data])
    write_dat(
        folder / "prediction.dat",
        pss.COLUMNS,
        [point_zone(name, [data[:, k] for k in range(data.shape[1])])],
        title=f"{cond.label} {rpm} rpm, bush dug {dig} um, film grids n_s {SETTINGS['n_s']} / "
        f"n_beta {SETTINGS['n_beta']}",
    )
    meta = {
        "case": name,
        "condition": key,
        "condition_label": cond.label,
        "rpm": rpm,
        "dig_um": dig,
        "suction_pa": cond.suction_pa,
        "discharge_pa": cond.discharge_pa,
        "recess_pa": cond.recess_pa,
        "polytropic_exponent": cond.polytropic_exponent,
        "piece_outer_radius_mm": bush.piece_outer_radius_m / MM,
        "flat_offset_mm": bush.flat_offset_m / MM,
        "fillet_radius_mm": bush.fillet_radius_m / MM,
        "piece_mass_g": piece_mass * 1e3,
        "mass_ratio": mass_ratio,
        "settings": SETTINGS,
        "fingerprint": fingerprint,
        "inputs": orbit.inputs_stamp,
        "wall_s": wall,
        "bush_friction_w": orbit.bush_friction_power_w,
        "curved_friction_w": orbit.curved_friction_power_w,
        "flat_friction_w": orbit.flat_friction_power_w,
        "seal_friction_w": orbit.seal_contact_friction_power_w,
        "journal_friction_w": getattr(orbit, "journal_friction_power_w", float("nan")),
    }
    meta_path.write_text(json.dumps(meta, indent=1), encoding="utf-8")
    return f"{name}: {wall:.0f} s, bush {orbit.bush_friction_power_w:.2f} W"


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("cases", nargs="*", help="case names (default: all)")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--list", action="store_true")
    args = parser.parse_args(argv)
    cases = all_cases()
    if args.list:
        for name, (key, rpm, dig) in cases.items():
            print(f"{name:28s} {CONDITIONS[key].label:22s} {rpm:5d} rpm  dig {dig:3d} um")
        print(f"{len(cases)} cases")
        return 0
    names = args.cases or list(cases)
    # the longest-running (largest dig, highest speed) first keeps the pool busy to the end
    names.sort(key=lambda n: (-cases[n][1], -cases[n][2]))
    if args.workers <= 1:
        for name in names:
            print(run_case(name), flush=True)
        return 0
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(run_case, n): n for n in names}
        for fut in as_completed(futures):
            try:
                print(fut.result(), flush=True)
            except Exception as exc:  # report and keep the others running
                print(f"{futures[fut]}: FAILED {type(exc).__name__}: {exc}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
