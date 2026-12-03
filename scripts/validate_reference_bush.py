"""Sweep the reference-machine (J08) bush-film harness and score it against Fig.8.

The model itself is :mod:`mochi.film9.reference`; this is the command line around it.
It used to be the other way round -- the model lived in this script's body, which is why it
had no test and why its best-fit parameters were printed and then lost.

Usage::

    python scripts/validate_reference_bush.py            # sweep all 16, print the table
    python scripts/validate_reference_bush.py --best     # just the recovered best fit
    python scripts/validate_reference_bush.py --save     # also rewrite refs/fit_roller.npy

``--save`` is opt-in because ``refs/fit_roller.npy`` is the **frozen 2026-08-14 baseline**
every stage of the physics port is measured against, and it is tracked in git. The sweep
takes about 23 s in total.
"""

from __future__ import annotations

import argparse
import pathlib
import sys

sys.path.insert(0, "src")

import numpy as np  # noqa: E402

from mochi.film9.reference import (  # noqa: E402
    BEST_FIT,
    M_R,
    R_BORE,
    load_measurement,
    run_config,
    sweep,
    waveform_metrics,
)

BASELINE_PATH = pathlib.Path("refs/fit_roller.npy")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--best", action="store_true", help="run only the recovered best-fit configuration"
    )
    parser.add_argument(
        "--save", action="store_true", help=f"rewrite {BASELINE_PATH} with the winning waveform"
    )
    args = parser.parse_args(argv)

    angles, hu_m, hl_m = load_measurement()
    print(f"roller m={M_R * 1e3:.1f} g, bore R={R_BORE * 1e3:.1f} mm")
    print(f"measured: h_u ptp {np.ptp(hu_m):.2f} um, h_l ptp {np.ptp(hl_m):.2f} um")
    print()

    if args.best:
        out = run_config(BEST_FIT)
        if out is None:
            print("the best-fit configuration failed to integrate")
            return 1
        hu, hl, excursion = out
        rows = [(waveform_metrics(hu, hl, hu_m, hl_m), BEST_FIT, hu, hl, excursion)]
    else:
        print(
            f"{'C_flat':>7} {'C_seat':>7} {'L_c':>5} {'c_j':>5} | {'RMS':>6} "
            f"{'h_u ptp':>8} {'|e_j| ptp':>10} {'corr_u':>7}"
        )
        print("-" * 70)
        rows = sweep()
        for metrics, config, _, _, excursion in rows:
            print(
                f"{config.flat_clearance_m * 1e6:7.0f} {config.seat_clearance_m * 1e6:7.0f} "
                f"{config.pad_length_m * 1e3:5.1f} {config.journal_clearance_m * 1e6:5.0f} | "
                f"{metrics.rms_combined_um:6.2f} {metrics.peak_to_peak_upper_um:8.2f} "
                f"{excursion:10.2f} {metrics.correlation_upper:7.3f}"
            )

    if not rows:
        print("no configuration integrated")
        return 1

    metrics, config, hu, hl, _ = rows[0]
    print()
    print(
        f"best: C_flat={config.flat_clearance_m * 1e6:.0f} "
        f"C_seat={config.seat_clearance_m * 1e6:.0f} "
        f"L_c={config.pad_length_m * 1e3:.1f}mm "
        f"c_j={config.journal_clearance_m * 1e6:.0f}um"
        f" -> RMS {metrics.rms_combined_um:.2f} um, corr {metrics.correlation_upper:.3f}"
    )

    if args.save:
        np.save(BASELINE_PATH, np.vstack([angles, hu, hl]))
        print(f"wrote {BASELINE_PATH}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
