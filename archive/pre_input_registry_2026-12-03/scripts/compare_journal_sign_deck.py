"""Deck numbers (resulting_file_original p.20-22) across the 2026-10-08/09 journal fixes.

Reads the speed-sweep CSVs and orbit caches for three states -- before both fixes
(``results/pre_journal_fix_2026-10-04/``), after the journal sign fix
(``results/pre_pifilm_fix_2026-10-08/``) and the current ``results/`` (pi-film cut where the
pressure changes sign) -- and computes the same quantities the slides quote:

* p.21 (1800 rpm): span where the OUT curved separation is negative, IN curved separation range,
  range of both flat separations;
* p.22 (each rpm): minimum OUT curved / flat separation, the longest OUT curved run below
  0.53 um (Lambda < 1, as ``make_swing_bush_deck.sweep_rows``), OUT eccentricity range, and the
  friction losses.

Writes ``results/data/journal_sign/deck_numbers.dat`` and prints a table.

Usage::

    python scripts/compare_journal_sign_deck.py
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.film9.io import point_zone, write_dat  # noqa: E402

RPMS = (1800, 3600, 5400, 7200)
PRE_SIGN = ROOT / "results/pre_journal_fix_2026-10-04"
PRE_PIFILM = ROOT / "results/pre_pifilm_fix_2026-10-08"
#: before both fixes / after the 2026-10-08 journal sign fix / after the 2026-10-09 pi-film cut
STATES = {
    "before": (PRE_SIGN / "data_speed_sweep", PRE_SIGN / "cache_speed_sweep"),
    "sign_fix": (PRE_PIFILM / "data_speed_sweep", PRE_PIFILM / "cache_speed_sweep"),
    "pi_film": (ROOT / "results/data/speed_sweep", ROOT / "results/cache/speed_sweep"),
}
ROUGH_UM = 0.53


def _longest_run(theta: np.ndarray, flag: np.ndarray) -> tuple[float, float]:
    runs, start, prev = [], None, None
    for t, f in zip(theta, flag, strict=True):
        if f and start is None:
            start = t
        if not f and start is not None:
            runs.append((start, prev))
            start = None
        prev = t
    if start is not None:
        runs.append((start, prev))
    return max(runs, key=lambda r: r[1] - r[0]) if runs else (np.nan, np.nan)


def numbers(state: str, rpm: int) -> dict[str, float]:
    data_dir, cache_dir = STATES[state]
    with open(data_dir / f"prediction_{rpm}rpm.csv", encoding="utf-8") as handle:
        handle.readline()
        rows = list(csv.DictReader(handle))
    d = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
    z = np.load(cache_dir / f"orbit_{rpm}rpm.npz")
    th = d["theta_deg"]
    pen = _longest_run(th, d["out_curved_sep_um"] < 0.0)
    deep = _longest_run(th, d["out_curved_sep_um"] < ROUGH_UM)
    flats = np.r_[d["in_flat_sep_um"], d["out_flat_sep_um"]]
    return {
        "out_c_min": d["out_curved_sep_um"].min(),
        "in_c_min": d["in_curved_sep_um"].min(),
        "in_c_max": d["in_curved_sep_um"].max(),
        "flat_min": flats.min(),
        "flat_max": flats.max(),
        "pen_start": pen[0],
        "pen_end": pen[1],
        "deep_start": deep[0],
        "deep_end": deep[1],
        "out_ec_min": d["out_ec_um"].min(),
        "out_ec_max": d["out_ec_um"].max(),
        "in_ec_min": d["in_ec_um"].min(),
        "in_ec_max": d["in_ec_um"].max(),
        "attitude_swing_deg": max(np.ptp(d["in_attitude_deg"]), np.ptp(d["out_attitude_deg"])),
        "journal_eps_max": float(
            np.max(np.hypot(z["eccentricity_x_m"], z["eccentricity_y_m"]))
            / z["journal_clearance_m"]
        ),
        "seal_normal_mean_n": float(np.mean(z["seal_normal_force_n"])),
        "seal_normal_max_n": float(np.max(z["seal_normal_force_n"])),
        "bush_w": float(z["bush_friction_power_w"]),
        "seal_w": float(z["seal_contact_friction_power_w"]),
        "journal_w": float(z["journal_friction_power_w"]),
    }


def main() -> int:
    keys = None
    zones = []
    for state in STATES:
        rows = [numbers(state, rpm) for rpm in RPMS]
        keys = list(rows[0])
        cols = [np.array(RPMS, float)] + [np.array([r[k] for r in rows]) for k in keys]
        zones.append(point_zone(f"{state} journal sign fix", cols))
        print(f"--- {state}")
        for rpm, r in zip(RPMS, rows, strict=True):
            loss = r["bush_w"] + r["seal_w"] + r["journal_w"]
            print(
                f"{rpm}: min sep curved/flat {r['out_c_min']:.2f}/{r['flat_min']:.2f} um | "
                f"OUT h<0 {r['pen_start']:.0f}-{r['pen_end']:.0f} deg, Lambda<1 "
                f"{r['deep_start']:.0f}-{r['deep_end']:.0f} deg | OUT ec {r['out_ec_min']:.0f}-"
                f"{r['out_ec_max']:.0f} um | IN curved {r['in_c_min']:.2f}-"
                f"{r['in_c_max']:.2f} um | "
                f"flats {r['flat_min']:.2f}-{r['flat_max']:.2f} um | loss bush {r['bush_w']:.2f} "
                f"seal {r['seal_w']:.2f} journal {r['journal_w']:.2f} = {loss:.2f} W | IN ec "
                f"{r['in_ec_min']:.0f}-{r['in_ec_max']:.0f} um, attitude swing "
                f"{r['attitude_swing_deg']:.4f} deg, journal eps max {r['journal_eps_max']:.2f}, "
                f"seal N mean/max {r['seal_normal_mean_n']:.1f}/{r['seal_normal_max_n']:.0f} N"
            )
    write_dat(
        ROOT / "results" / "data" / "journal_sign" / "deck_numbers.dat",
        ["rpm"] + [f"{k}" for k in keys],
        zones,
        title="resulting_file_original p.20-22 numbers across the journal sign and pi-film fixes",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
