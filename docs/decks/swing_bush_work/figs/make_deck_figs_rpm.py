"""Deck figures, 2026-10-13: the p.23 set (bush position + four film profiles over one
revolution) at 3600, 5400 and 7200 rpm, in the same form as the 1800 rpm slide.

p.23 is drawn from the 1800 rpm production orbit (position: ``make_deck_gifs_v4.position22``;
profiles: ``make_deck_gifs_v3.film22`` reading the production strand of
``results/data/cavitation/cavitation_*.dat``). Those profile files exist only at 1800 rpm, so
this script integrates the production orbit at each speed once with a ``film_probe`` (the same
route as ``scripts/export_cavitation_study.py``: the exact solver inputs, re-solved through
the production film wrappers with the production cavitation floor) and writes

* ``results/cache/speed_sweep_films/orbit_<rpm>rpm.npz`` -- every field of the last revolution
  (as ``scripts/predict_speed_sweep.py``), stamped with the physics fingerprint (the cached ``results/cache/speed_sweep`` orbits are
  left alone: the bench and the field kit read the 1800 rpm one);
* ``results/data/speed_sweep/film_profile/<kind>_<side>_<rpm>rpm.dat`` -- h and p over the
  whole piece face per crank angle (Tecplot strand, SOLUTIONTIME = crank angle);
* ``v6_rpm/<rpm>/{position,curved_in,flat_in,curved_out,flat_out}/*.gif`` + frame PNGs;
* job ``p26``: the speed-sweep slide from the same orbits -- work per cycle and power against
  speed (``scripts/make_stage5_figures.work_power_plots``) and the table of
  ``scripts/make_swing_bush_deck.sweep_rows`` -> ``results/stage5/speed_sweep_current/`` and
  ``results/data/stage5/speed_sweep_current/``.

R22 rig copy (2026-10-21): the same set for the test rig -- R22 at SEER A (6.3 / 15.2 / 16
kgf/cm2A), POE VG32 median at 75 degC -- at 2700, 3600 and 4800 rpm. The frames are taken from
``bench.truth.orbit_frames`` (the field-kit orbits, pieces interpolated relative to the groove
centre so the 2 deg samples do not leave a chord error of ~0.7 um in the gaps).

Usage::

    PYTHONPATH=src;. python docs/decks/swing_bush_work/figs/make_deck_figs_rpm.py run 3600
    PYTHONPATH=src;. python docs/decks/swing_bush_work/figs/make_deck_figs_rpm.py gifs 3600
    PYTHONPATH=src;. python docs/decks/swing_bush_work/figs/make_deck_figs_rpm.py p26
"""

from __future__ import annotations

import sys
import time
from dataclasses import fields, replace
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import make_deck_gifs as base  # noqa: E402
import make_deck_gifs_v3 as v3  # noqa: E402
import make_deck_gifs_v4 as v4  # noqa: E402

ROOT = base.ROOT
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

import export_cavitation_study as cav  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

from mochi.chamber import build_cycle_trace  # noqa: E402
from mochi.dynamics import integrate_rotor_bush_orbit  # noqa: E402
from mochi.geometry import RotaryGeometry  # noqa: E402
from mochi.io import PRODUCTION, physics_fingerprint, point_zone, write_dat  # noqa: E402

CACHE = ROOT / "results" / "cache" / "speed_sweep_films"
DATA = ROOT / "results" / "data" / "speed_sweep" / "film_profile"
OUT = HERE / "v6_rpm"
MM = 1e3
DOF_KEYS = (
    ("eccentricity_x_m", MM),
    ("eccentricity_y_m", MM),
    ("rotor_attitude_deviation_rad", 1.0),
    ("in_piece_x_m", MM),
    ("in_piece_y_m", MM),
    ("in_piece_attitude_rad", 1.0),
    ("out_piece_x_m", MM),
    ("out_piece_y_m", MM),
    ("out_piece_attitude_rad", 1.0),
)
PRODUCTION_FLOOR = [t for t in cav.TREATMENTS if t[0] == "production"]


def run(rpm: int) -> Path:
    """Production orbit at one speed with the film-solver inputs captured, then the profiles."""

    geometry = replace(RotaryGeometry.default(), frequency_hz=rpm / 60.0)
    records: list[dict] = []
    started = time.perf_counter()
    orbit = integrate_rotor_bush_orbit(
        geometry, trace=build_cycle_trace(geometry), film_probe=records.append, **PRODUCTION
    )
    wall = time.perf_counter() - started
    fingerprint = physics_fingerprint()
    CACHE.mkdir(parents=True, exist_ok=True)
    out = CACHE / f"orbit_{rpm}rpm.npz"
    record = {}  # every field, as scripts/predict_speed_sweep.py writes it
    for item in fields(orbit):
        value = getattr(orbit, item.name)
        if not (isinstance(value, dict) or value is None):
            record[item.name] = np.asarray(value, dtype=float)
    for name, values in (orbit.sample_channels or {}).items():
        record[f"ch_{name}"] = np.asarray(values, dtype=float)
    np.savez(out, **record, rpm=float(rpm), fingerprint=fingerprint, wall_s=wall)
    cav.TREATMENTS = tuple(PRODUCTION_FLOOR)  # the shipped floor only (strand 3)
    DATA.mkdir(parents=True, exist_ok=True)
    for kind in ("flat", "curved"):
        for name, side in (("in", 1.0), ("out", -1.0)):
            write_dat(
                DATA / f"{kind}_{name}_{rpm}rpm.dat",
                cav.VARIABLES[kind],
                cav.build_zones(records, kind, side),
                title=f"{name.upper()} piece {kind} film, production floor, {rpm} rpm, physics {fingerprint}",
            )
    print(f"{rpm} rpm: {wall:.0f} s, {len(records)} piece-states, physics {fingerprint}", flush=True)
    return out


def frames(rpm: int, step_deg: float = 5.0) -> list:
    """bench.truth.orbit_frames at ``rpm`` (groove-relative interpolation)."""

    from bench.truth import orbit_frames

    return orbit_frames(step_deg, rpm)


#: p.23 profile colours (make_deck_gifs_v3 palette; importing v4 overwrites v3.COL)
IN_C, OUT_C = "#2b6cb0", "#c05a1a"
#: the curved axis is beta_bush (piece-local, mouth +); the slides define it, so the label is beta
PROFILES = (
    ("curved_in", "beta_mouthpos_deg", r"$\beta$ (deg, 마우스 쪽 +)", IN_C),
    ("flat_in", "s_mm", r"$s$ (mm, 마우스 쪽 +)", IN_C),
    ("curved_out", "beta_mouthpos_deg", r"$\beta$ (deg, 마우스 쪽 +)", OUT_C),
    ("flat_out", "s_mm", r"$s$ (mm, 마우스 쪽 +)", OUT_C),
)


def gifs(rpm: int) -> list[Path]:
    """p.23 form: v4 bush position (true scale) and the v3 film-profile panels."""

    dof = frames(rpm)
    folder = OUT / str(rpm)
    v3.orbit = lambda: dof  # position22 and the profiles walk this orbit
    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    v4.HERE = folder  # position22 writes HERE / "v4_position22"
    out = [v4.position22()]
    base._style()
    for name, xcol, xlabel, colour in PROFILES:
        kind, side = name.split("_")
        zones = v3._read_strand(DATA / f"{kind}_{side}_{rpm}rpm.dat", strand=3)
        times = np.array([t for t, _ in zones])
        allh = np.concatenate([z["h_gap_um"][z["wetted"] > 0.5] for _, z in zones])
        ylo, yhi = min(-1.0, float(np.percentile(allh, 0.5))), float(np.percentile(allh, 99.5)) * 1.05
        xmin = min(float(z[xcol].min()) for _, z in zones)
        xmax = max(float(z[xcol].max()) for _, z in zones)
        paths = []
        for k, f in enumerate(dof):
            j = int(np.argmin(np.abs((times - np.degrees(f.theta) + 180) % 360 - 180)))
            z = zones[j][1]
            wet = z["wetted"] > 0.5
            fig, ax = plt.subplots(figsize=(4.1, 2.35))
            ax.axhline(0.0, color="#000000", lw=0.6)
            ax.plot(z[xcol][wet], z["h_gap_um"][wet], color=colour, lw=1.6)
            ax.set_xlim(xmin, xmax)
            ax.set_ylim(ylo, yhi)
            ax.set_xlabel(xlabel, fontfamily="Malgun Gothic", fontsize=10)
            ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=10)
            ax.tick_params(labelsize=9)
            fig.tight_layout()
            p = base._frame_path(folder / name, k)
            fig.savefig(p, dpi=base.DPI)
            plt.close(fig)
            paths.append(p)
        out.append(base._save_gif(paths, folder / name / f"{name}.gif"))
    return out


RPMS = (2700, 3600, 4800)
P26_FIG = ROOT / "results" / "stage5" / "speed_sweep_current"
P26_DAT = ROOT / "results" / "data" / "stage5" / "speed_sweep_current"
DEEP_UM = 0.53  # Lambda < 1 on the OUT curved film, as make_swing_bush_deck.sweep_rows


def _longest_run(theta_deg: np.ndarray, flag: np.ndarray):
    runs, start, prev = [], None, None
    for t, f in zip(theta_deg, flag, strict=True):
        if f and start is None:
            start = t
        if not f and start is not None:
            runs.append((start, prev))
            start = None
        prev = t
    if start is not None:
        runs.append((start, prev))
    return max(runs, key=lambda r: r[1] - r[0]) if runs else None


def p26() -> list[Path]:
    from types import SimpleNamespace

    import predict_speed_sweep as pss
    from mochi.chamber import indicated_work_j

    geometry = RotaryGeometry.default()
    trace = build_cycle_trace(geometry)
    work, table = [], []
    for rpm in RPMS:
        z = np.load(CACHE / f"orbit_{rpm}rpm.npz")
        f = rpm / 60.0
        wi = indicated_work_j(replace(geometry, frequency_hz=f), trace=trace)
        loss = float(z["bush_friction_power_w"] + z["seal_contact_friction_power_w"] + z["journal_friction_power_w"])
        work.append([rpm, wi.net_work_j, loss / f, wi.power_w, loss])
        d = pss.table(geometry, SimpleNamespace(**{k: z[k] for k in z.files}))
        d = d[np.argsort(d[:, 0])]
        col = {n: d[:, i] for i, n in enumerate(pss.COLUMNS)}
        deep = _longest_run(col["theta_deg"], col["out_curved_sep_um"] < DEEP_UM)
        table.append(
            [
                rpm,
                col["out_curved_sep_um"].min(),
                min(col["in_flat_sep_um"].min(), col["out_flat_sep_um"].min()),
                deep[0] if deep else np.nan,
                deep[1] if deep else np.nan,
                col["out_ec_um"].min(),
                col["out_ec_um"].max(),
                col["in_curved_sep_um"].min(),
                float(z["bush_friction_power_w"]),
                float(z["seal_contact_friction_power_w"]),
                float(z["journal_friction_power_w"]),
            ]
        )
        print(rpm, str(z["fingerprint"]), " ".join(f"{v:.3f}" for v in table[-1][1:]))
    work, table = np.asarray(work), np.asarray(table)
    P26_FIG.mkdir(parents=True, exist_ok=True)
    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 12
    outs = []
    for name, cols, ylabel in (
        ("work_per_cycle_vs_speed", (1, 2), "사이클당 일 (J)"),
        ("power_vs_speed", (3, 4), "동력 (W)"),
    ):
        fig, ax = plt.subplots(figsize=(6.2, 4.0))
        xs = np.arange(len(RPMS))
        ax.bar(xs - 0.18, work[:, cols[0]], 0.36, color="#1f4e79", label="지시 (P–V)")
        ax.bar(xs + 0.18, work[:, cols[1]], 0.36, color="#a93226", label="기계 손실 (마찰 합)")
        for x, a, b in zip(xs, work[:, cols[0]], work[:, cols[1]], strict=True):
            for dx, v in ((-0.18, a), (0.18, b)):
                ax.text(x + dx, v, f"{v:.1f}" if v < 100 else f"{v:.0f}", ha="center", va="bottom", fontsize=10)
        ax.set_xticks(xs, [str(r) for r in RPMS])
        ax.set_xlabel("회전수 (rpm)")
        ax.set_ylabel(ylabel)
        ax.set_ylim(0, work[:, cols].max() * 1.15)
        ax.grid(axis="y", color="#e6e6e6", lw=0.6)
        ax.set_axisbelow(True)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=False, prop={"family": "Malgun Gothic", "size": 12})
        out = P26_FIG / f"{name}.png"
        fig.savefig(out, dpi=150, bbox_inches="tight")
        plt.close(fig)
        outs.append(out)
    write_dat(
        P26_DAT / "work_power_vs_speed.dat",
        ["rpm", "indicated_J_per_cycle", "loss_J_per_cycle", "indicated_W", "loss_W"],
        [point_zone("speed sweep", [work[:, k] for k in range(5)])],
        title=f"Indicated and mechanical-loss work per cycle and power, physics {physics_fingerprint()}",
    )
    write_dat(
        P26_DAT / "speed_sweep_table.dat",
        [
            "rpm",
            "out_curved_sep_min_um",
            "flat_sep_min_um",
            "out_curved_deep_contact_from_deg",
            "out_curved_deep_contact_to_deg",
            "out_ec_min_um",
            "out_ec_max_um",
            "in_curved_sep_min_um",
            "bush_loss_W",
            "seal_loss_W",
            "journal_loss_W",
        ],
        [point_zone("speed sweep", [table[:, k] for k in range(table.shape[1])])],
        title=f"Speed sweep table (deep contact: OUT curved separation < {DEEP_UM} um), physics {physics_fingerprint()}",
    )
    return outs


def main(argv: list[str]) -> int:
    if argv[0] == "p26":
        print(p26())
        return 0
    job, rpms = argv[0], [int(a) for a in argv[1:]]
    for rpm in rpms:
        print(job, rpm, (run if job == "run" else gifs)(rpm), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
