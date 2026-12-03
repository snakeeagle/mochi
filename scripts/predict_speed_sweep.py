"""Pre-test prediction at several crank speeds: the production orbit, one speed per call.

Each call integrates the production configuration (``mochi.film9.io.PRODUCTION``) at one shaft
frequency and writes the last revolution three ways:

* ``results/cache/speed_sweep/orbit_<rpm>rpm.npz`` -- every field, stamped with the physics
  fingerprint (the figure script reads this);
* ``results/data/speed_sweep/prediction_<rpm>rpm.csv`` -- per crank angle, for the stage-5
  comparison and the synthetic bench (SWING_BUSH_PPT_SPEC.md R5);
* ``results/data/speed_sweep/prediction_<rpm>rpm.dat`` -- the same columns as Tecplot.

The chamber pressure trace is the port-timed rule on crank angle, so it is the same at every
speed; only the dynamics see the speed. Contact is reported the way the model defines it: the
Greenwood-Tripp pressure is non-zero once the true separation is below 4 sigma.

Usage::

    python scripts/predict_speed_sweep.py 1800
"""

from __future__ import annotations

import csv
import sys
import time
from dataclasses import fields, replace
from math import atan2, degrees, hypot
from pathlib import Path
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common import frames  # noqa: E402
from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.geometry import RotaryGeometry, prescribed_state  # noqa: E402
from mochi.film9.dynamics import integrate_rotor_bush_orbit  # noqa: E402
from mochi.film9.io import PRODUCTION, physics_fingerprint, point_zone, write_dat  # noqa: E402

CACHE = ROOT / "results" / "cache" / "speed_sweep"
DATA = ROOT / "results" / "data" / "speed_sweep"
ROUGHNESS_M = 0.53e-6  # the production roughness (integrate_rotor_bush_orbit default)
CONTACT_LAMBDA = 4.0  # F_5/2(Lambda) is zero from Lambda = 4 (films.py, contact.py)

COLUMNS = [
    "theta_deg",
    "in_ecx_um",
    "in_ecy_um",
    "in_ec_um",
    "in_ec_dir_deg",
    "in_attitude_deg",
    "out_ecx_um",
    "out_ecy_um",
    "out_ec_um",
    "out_ec_dir_deg",
    "out_attitude_deg",
    "in_curved_sep_um",
    "in_flat_sep_um",
    "out_curved_sep_um",
    "out_flat_sep_um",
    "in_curved_contact",
    "in_flat_contact",
    "out_curved_contact",
    "out_flat_contact",
    "rotor_ejx_um",
    "rotor_ejy_um",
    "rotor_dphi_deg",
]


def groove_centres(geometry: RotaryGeometry, orbit) -> np.ndarray:
    """O_h at each sample from the rotor state: O_b = O_c + e_c, O_h = O_b + l_g n_hat."""

    e, lever = geometry.eccentricity_m, geometry.cutout_offset_m
    out = []
    for theta, ex, ey, dphi in zip(
        orbit.crank_angle_rad,
        orbit.eccentricity_x_m,
        orbit.eccentricity_y_m,
        orbit.rotor_attitude_deviation_rad,
        strict=True,
    ):
        phi = prescribed_state(geometry, theta).rotor_orientation_rad + dphi
        pin = frames.crank_pin_position(e, theta)
        bore = frames.BodyState(pin[0] + ex, pin[1] + ey, phi, 0.0, 0.0, 0.0)
        out.append(frames.groove_centre(bore, lever)[0])
    return np.asarray(out)


def table(geometry: RotaryGeometry, orbit) -> np.ndarray:
    og = groove_centres(geometry, orbit)
    um, deg = 1.0e6, degrees
    rows = []
    for j, theta in enumerate(orbit.crank_angle_rad):
        row = [deg(theta) % 360.0]
        for side in ("in", "out"):
            px = getattr(orbit, f"{side}_piece_x_m")[j] - og[j, 0]
            py = getattr(orbit, f"{side}_piece_y_m")[j] - og[j, 1]
            att = getattr(orbit, f"{side}_piece_attitude_rad")[j]
            row += [px * um, py * um, hypot(px, py) * um, deg(atan2(py, px)), deg(att)]
        seps = [
            orbit.in_curved_separation_m[j],
            orbit.in_flat_separation_m[j],
            orbit.out_curved_separation_m[j],
            orbit.out_flat_separation_m[j],
        ]
        row += [s * um for s in seps]
        row += [1.0 if s < CONTACT_LAMBDA * ROUGHNESS_M else 0.0 for s in seps]
        row += [
            orbit.eccentricity_x_m[j] * um,
            orbit.eccentricity_y_m[j] * um,
            deg(orbit.rotor_attitude_deviation_rad[j]),
        ]
        rows.append(row)
    return np.asarray(rows)


def write_tables(rpm: int, geometry: RotaryGeometry, orbit, fingerprint: str) -> None:
    data = table(geometry, orbit)
    data = data[np.argsort(data[:, 0])]
    DATA.mkdir(parents=True, exist_ok=True)
    with open(DATA / f"prediction_{rpm}rpm.csv", "w", newline="", encoding="utf-8") as handle:
        handle.write(
            f"# production orbit at {rpm} rpm, physics {fingerprint}, last of "
            f"{PRODUCTION['revolutions']} revolutions, suction 0.82 / discharge 3.24 / crank side "
            f"4.0 MPa abs, contact = separation < {CONTACT_LAMBDA:g} sigma "
            f"({CONTACT_LAMBDA * ROUGHNESS_M * 1e6:.2f} um)\n"
        )
        writer = csv.writer(handle)
        writer.writerow(COLUMNS)
        writer.writerows([[f"{v:.6g}" for v in row] for row in data])
    write_dat(
        DATA / f"prediction_{rpm}rpm.dat",
        COLUMNS,
        [point_zone(f"{rpm} rpm", [data[:, k] for k in range(data.shape[1])])],
        title=f"Production orbit prediction, {rpm} rpm",
    )


def main(argv: list[str]) -> int:
    rpm = int(argv[0])
    geometry = replace(RotaryGeometry.default(), frequency_hz=rpm / 60.0)
    if "--tables-only" in argv:
        # Rewrite the CSV/.dat from the saved orbit without integrating again.
        z = np.load(CACHE / f"orbit_{rpm}rpm.npz")
        orbit = SimpleNamespace(**{k: z[k] for k in z.files})
        write_tables(rpm, geometry, orbit, str(z["fingerprint"]))
        print(f"rewrote tables for {rpm} rpm")
        return 0
    started = time.perf_counter()
    orbit = integrate_rotor_bush_orbit(geometry, trace=build_cycle_trace(geometry), **PRODUCTION)
    wall = time.perf_counter() - started
    fingerprint = physics_fingerprint()

    record: dict[str, object] = {}
    for item in fields(orbit):
        value = getattr(orbit, item.name)
        if isinstance(value, dict) or value is None:
            continue
        record[item.name] = np.asarray(value, dtype=float)
    for name, values in (orbit.sample_channels or {}).items():
        record[f"ch_{name}"] = np.asarray(values, dtype=float)
    record.update(rpm=float(rpm), fingerprint=fingerprint, wall_s=wall)
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez(CACHE / f"orbit_{rpm}rpm.npz", **record)

    write_tables(rpm, geometry, orbit, fingerprint)
    print(
        f"{rpm} rpm: {wall:.0f} s; bush {orbit.bush_friction_power_w:.2f} W, seal "
        f"{orbit.seal_contact_friction_power_w:.2f} W, "
        f"journal {orbit.journal_friction_power_w:.2f} W; "
        f"min curved sep {orbit.minimum_curved_separation_m * 1e6:.3f} um, min flat sep "
        f"{orbit.minimum_flat_separation_m * 1e6:.3f} um"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
