"""Replays a stored run of ``fluctuation_diag.py`` through the solver's own right-hand side.

No integration happens: the stored states are handed to the same ``evaluate`` closure, and the OUT
curved film is solved again at each sample with one input removed at a time. That splits the end
flow of the fluctuation signal into its squeeze part (the piece's velocity) and its pressure part
(the difference between the end pressures). Nothing here enters the solver.

    PYTHONPATH=src python scripts/fluctuation_replay.py seer_a_dig050_base ...
"""

from __future__ import annotations

import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]

import fluctuation_diag as fd  # noqa: E402
import run_clearance_study as rcs  # noqa: E402

import mochi.film9.dynamics as dyn  # noqa: E402
from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.geometry import RotaryGeometry, SwingBush  # noqa: E402

OUT = fd.OUT / "decomposition"


def end_flow(st: dict, **changes) -> float:
    """Mass flow (mg/s) at the chamber end of the curved film, as in ``fd._film_ends``."""

    use = {**st, **changes}
    f = dyn._curved_film_on_piece(
        use["ecc_x"],
        use["ecc_y"],
        use["ecc_dot_x"],
        use["ecc_dot_y"],
        use["entrainment"],
        use["beta_start"],
        use["beta_end"],
        use["radius"],
        use["height"],
        use["gap"],
        use["n_beta"],
        shear_speed=use["shear_speed"],
        pressure_start_pa=use["pressure_start_pa"],
        pressure_end_pa=use["pressure_end_pa"],
        cavitation_pressure_pa=use["cavitation_pressure_pa"],
        return_field=True,
    )
    r = use["radius"]
    x = -r * (f.beta_rad - use["piece_center"])
    order = np.argsort(x)
    xs, h, p = x[order], f.film_m[order], f.pressure_pa[order]
    q_p = -(h**3) / (12.0 * fd.MU) * np.gradient(p, xs)
    q = 0.5 * -r * use["shear_speed"] * h + q_p
    return float(q[-1] * fd.RHO * use["height"] * 1.0e6)


def replay(name: str) -> str:
    condition, dig_text, label = name.rsplit("_", 2)
    dig = int(dig_text.removeprefix("dig"))
    with np.load(fd.RUNS / f"{name}.npz", allow_pickle=True) as z:
        t, y, n_s, n_beta = z["t"], z["y"], int(z["n_s"]), int(z["n_beta"])
    cond = rcs.CONDITIONS[condition]
    geometry = replace(RotaryGeometry.default(), frequency_hz=fd.RPM / 60.0)
    bush = rcs.dug_bush(dig)
    mass = dyn.BUSH_PIECE_MASS_KG * rcs.piece_area_m2(bush) / rcs.piece_area_m2(SwingBush())
    omega = geometry.angular_speed_rad_s
    settings = fd.settings_for(label)
    settings.update(n_s=n_s, n_beta=n_beta)
    rows: list[dict] = []

    def probe(record: dict) -> None:
        if record["side"] > 0:
            return
        st = record["curved"]
        full = end_flow(st)
        no_squeeze = end_flow(st, ecc_dot_x=0.0, ecc_dot_y=0.0)
        mean = 0.5 * (st["pressure_start_pa"] + st["pressure_end_pa"])
        no_dp = end_flow(st, pressure_start_pa=mean, pressure_end_pa=mean)
        rows.append(
            {
                "full": full,
                "squeeze": full - no_squeeze,
                "pressure": full - no_dp,
                "dp_pa": st["pressure_start_pa"] - st["pressure_end_pa"],
                "arc_film": st["beta_end"] - st["beta_start"],
                "arc_land": st["land_end"] - st["land_start"],
                "v_x": st["ecc_dot_x"],
                "v_y": st["ecc_dot_y"],
            }
        )

    def wrapped(rhs, span, y0, method, t_eval, rtol, atol):
        evaluate = rhs.__closure__[rhs.__code__.co_freevars.index("evaluate")].cell_contents
        for j, tj in enumerate(t):
            evaluate(float(omega * tj), y[:, j], want_films=True)
        states = np.tile(np.asarray(y0, dtype=float)[:, None], (1, t_eval.size))
        return SimpleNamespace(success=True, message="", y=states, t=t_eval)

    saved = dyn.solve_ivp
    dyn.solve_ivp = wrapped
    try:
        dyn.integrate_rotor_bush_orbit(
            geometry,
            trace=build_cycle_trace(geometry, bush=bush),
            bush=bush,
            piece_mass_kg=mass,
            recess_pressure_pa=cond.recess_pa,
            suction_port_pressure_pa=cond.suction_pa,
            discharge_port_pressure_pa=cond.discharge_pa,
            polytropic_exponent=cond.polytropic_exponent,
            film_probe=probe,
            **settings,
        )
    except Exception as err:  # the post-processing after the integration cannot use the fake states
        if len(rows) < t.size:
            raise
        message = f" (after replay: {type(err).__name__})"
    else:
        message = ""
    finally:
        dyn.solve_ivp = saved
    rows = rows[: t.size]
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        OUT / f"{name}.npz", t=t, **{k: np.array([r[k] for r in rows]) for k in rows[0]}
    )
    return f"{name}: {len(rows)} samples{message}"


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=3) as pool:
        for line in pool.map(replay, sys.argv[1:]):
            print(line, flush=True)
