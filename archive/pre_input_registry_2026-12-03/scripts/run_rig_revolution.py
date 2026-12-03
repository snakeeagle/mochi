"""Integrate the reference rig for one revolution, resumably.

The orbit costs hours, almost all of it spent squeezing through the two dead centres, and
the run has twice been stopped mid-flight. So this steps the solver itself rather than
handing the whole span to ``solve_ivp``: it checkpoints ``(t, y)`` to an ``.npz`` every
minute, and ``--resume`` picks the integration back up from the last checkpoint instead of
paying the 90 minutes it takes to reach the first dead centre again.

Usage::

    python scripts/run_rig_revolution.py                # fresh
    python scripts/run_rig_revolution.py --resume       # continue the checkpoint
"""

from __future__ import annotations

import argparse
import pathlib
import sys
import time

sys.path.insert(0, "src")

import numpy as np  # noqa: E402
from scipy.integrate import BDF  # noqa: E402

CHECKPOINT = pathlib.Path("results/validation/rig_revolution_state.npz")
SAMPLES_PATH = pathlib.Path("results/validation/rig_revolution_samples.npz")


def _build():
    """The rig right-hand side, its start state, and the span, without integrating."""

    import mochi.film9.reference as R

    captured = {}
    real = R.solve_ivp

    def grab(rhs, span, y0, **kwargs):
        captured.update(rhs=rhs, span=span, y0=np.asarray(y0, dtype=float), kwargs=kwargs)

        class Stub:
            success = False
            y = np.zeros((18, 1))

        return Stub()

    R.solve_ivp = grab
    try:
        R.integrate_rig_orbit(R.RigGeometry(), revolutions=1, samples=144)
    finally:
        R.solve_ivp = real
    return captured


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--resume", action="store_true", help="continue from the checkpoint")
    parser.add_argument("--report-every", type=float, default=120.0, help="progress seconds")
    args = parser.parse_args(argv)

    import mochi.film9.reference as R

    built = _build()
    rhs, span, kwargs = built["rhs"], built["span"], built["kwargs"]
    omega = R.RigGeometry().reference.angular_speed_rad_s

    t0, y0 = span[0], built["y0"]
    samples_t: list[float] = []
    samples_y: list[np.ndarray] = []
    if args.resume and CHECKPOINT.exists():
        saved = np.load(CHECKPOINT)
        t0, y0 = float(saved["t"]), saved["y"]
        if SAMPLES_PATH.exists():
            prior = np.load(SAMPLES_PATH)
            samples_t = list(prior["t"])
            samples_y = [row for row in prior["y"].T]
        swept = np.degrees(omega * (t0 - span[0]))
        print(f"resuming at swept {swept:.2f} deg (theta {(90 + swept) % 360:.1f})", flush=True)

    solver = BDF(rhs, t0, y0, span[1], rtol=kwargs["rtol"], atol=kwargs["atol"])
    CHECKPOINT.parent.mkdir(parents=True, exist_ok=True)

    started = time.time()
    next_report = args.report_every
    steps = 0
    while solver.status == "running":
        message = solver.step()
        if message is not None:
            print(f"solver stopped: {message}", flush=True)
            break
        steps += 1
        samples_t.append(solver.t)
        samples_y.append(solver.y.copy())
        elapsed = time.time() - started
        if elapsed > next_report:
            swept = np.degrees(omega * (solver.t - span[0]))
            np.savez(CHECKPOINT, t=solver.t, y=solver.y)
            np.savez(SAMPLES_PATH, t=np.array(samples_t), y=np.array(samples_y).T)
            print(
                f"   {elapsed:6.0f} s | swept {swept:7.2f} / 360 deg "
                f"(theta {(90 + swept) % 360:6.1f}) | steps {steps:8d} | nfev {solver.nfev:9d}",
                flush=True,
            )
            next_report += args.report_every

    swept = np.degrees(omega * (solver.t - span[0]))
    np.savez(CHECKPOINT, t=solver.t, y=solver.y)
    np.savez(SAMPLES_PATH, t=np.array(samples_t), y=np.array(samples_y).T)
    print(flush=True)
    print(f"status: {solver.status} | swept {swept:.2f} deg | {time.time() - started:.0f} s",
          flush=True)
    print(f"steps {steps} | nfev {solver.nfev} | njev {solver.njev} | nlu {solver.nlu}",
          flush=True)

    if solver.status == "finished":
        y1 = solver.y
        print(flush=True)
        print("periodicity after one revolution:", flush=True)
        groups = (
            ("roller ecc (um)", slice(0, 2), 1e6, "c_j = 20"),
            ("roller attitude (deg)", slice(2, 3), 180 / np.pi, "swing 10.7"),
            ("suction centre (um)", slice(3, 5), 1e6, "c_seat = 40"),
            ("suction attitude (deg)", slice(5, 6), 180 / np.pi, "tilt ~0.03"),
            ("discharge centre (um)", slice(6, 8), 1e6, "c_seat = 40"),
            ("discharge attitude (deg)", slice(8, 9), 180 / np.pi, "tilt ~0.03"),
        )
        for name, part, scale, reference in groups:
            drift = np.abs((y1[part] - built["y0"][part]) * scale).max()
            print(f"  {name:<24} |diff| = {drift:11.5f}   (vs {reference})", flush=True)
    return 0 if solver.status == "finished" else 1


if __name__ == "__main__":
    raise SystemExit(main())
