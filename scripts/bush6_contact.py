"""Film-less 6-DOF bush contact model: validation and case runs (docs/BUSH_6DOF_CONTACT_MODEL_SPEC.md).

    PYTHONPATH=src python scripts/bush6_contact.py --list
    PYTHONPATH=src python scripts/bush6_contact.py validate          # spec 5, V1-V8
    PYTHONPATH=src python scripts/bush6_contact.py run --workers 8   # every case (4)
    PYTHONPATH=src python scripts/bush6_contact.py run pc2/M1-A      # one case

Each case writes ``results/bush6_contact/<condition>/<case>/``: ``orbit.csv`` + ``orbit.dat``
(0.5 deg, the 7.1 columns), ``nodes_<theta>.csv`` (theta = 0, 45, ..., 315 deg), ``events.csv``
(dynamics) and ``meta.json``. The comparison with the 9-DOF model, the experiment ranking, the
figures and the report are ``scripts/bush6_compare.py``.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, replace
from math import degrees
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import run_clearance_study as rcs  # noqa: E402

from mochi.common import frames  # noqa: E402
from mochi.common.geometry import RotaryGeometry  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402
from mochi.gt7.bush_contact6 import (  # noqa: E402
    LOAD_THRESHOLD_N,
    Bush6Config,
    Bush6Model,
    RollerReplay,
    integrate_dynamic,
    solve_static_frame,
    solve_static_orbit_two_pass,
)

OUT = ROOT / "results" / "bush6_contact"
RPM = 3600
THETAS = np.radians(np.arange(720) * 0.5)
NODE_ANGLES_DEG = tuple(range(0, 360, 45))
CONDITION_KEYS = ("seer_a", "pc2")

#: Cases (spec 4): id -> (roller, solve, config overrides)
BASE_CASES = {
    "M0-A": ("M0", "A", {}),
    "M1-A": ("M1", "A", {}),
    "M1-B": ("M1", "B", {}),
    "M2-B": ("M2", "B", {}),
}
SENSITIVITY = {
    "M1-B_mub0.05": {"mu_b": 0.05},
    "M1-B_mub0.15": {"mu_b": 0.15},
    "M1-B_chi0": {"chi_s_per_m": 0.0},
    "M1-B_chi30": {"chi_s_per_m": 30.0},
    "M1-B_chi3000": {"chi_s_per_m": 3000.0},
    "M1-B_winkler1": {"law": "winkler", "winkler_length_m": 1.0e-3},
    "M1-B_winkler4": {"law": "winkler", "winkler_length_m": 4.0e-3},
    "M1-B_muj0": {"mu_j": 0.0},
    "M1-B_muj0.1": {"mu_j": 0.1},
    "M1-B_nodes61": {"n_beta": 61, "n_s": 41},
    "M1-B_nodes3+2": {"three_two_points": True},
}


def seal_normal_upper_n() -> float:
    """Upper-bound seal normal force for M1-A_Nc_upper: N_c = m_r omega^2 e (spec 2.4)."""

    from mochi.common.journal import ROTOR_MASS_KG

    g = geometry()
    return ROTOR_MASS_KG * g.angular_speed_rad_s**2 * g.eccentricity_m


def all_cases() -> dict[str, tuple[str, str, str, dict]]:
    cases = {}
    for key in CONDITION_KEYS:
        for cid, (roller, solve, over) in BASE_CASES.items():
            cases[f"{key}/{cid}"] = (key, roller, solve, over)
        for cid, over in SENSITIVITY.items():
            cases[f"{key}/{cid}"] = (key, "M1", "B", over)
        # Seal normal force sensitivity (GROOVE_ARC_GAS_FIX 2.4): production N_c = 0; this one
        # case puts the whole centrifugal load on the seal instead of the crank pin.
        cases[f"{key}/M1-A_Nc_upper"] = (key, "M1", "A", {"seal_normal_n": seal_normal_upper_n()})
    return cases


# ---------------------------------------------------------------------------------------------
# Model construction
# ---------------------------------------------------------------------------------------------


def geometry() -> RotaryGeometry:
    # Same construction as run_clearance_study.run_case (3600 rpm).
    return replace(RotaryGeometry.default(), frequency_hz=RPM / 60.0)


def condition_config(key: str, **over) -> Bush6Config:
    cond = rcs.CONDITIONS[key]
    return Bush6Config(
        recess_pressure_pa=cond.recess_pa,
        suction_port_pressure_pa=cond.suction_pa,
        discharge_port_pressure_pa=cond.discharge_pa,
        polytropic_exponent=cond.polytropic_exponent,
        **over,
    )


def gas_grid(key: str) -> tuple:
    path = OUT / "cache" / f"gas_{key}.npz"
    if path.exists():
        z = np.load(path)
        return tuple(z[f"a{i}"] for i in range(6))
    model = Bush6Model(geometry(), condition_config(key))
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(path, **{f"a{i}": a for i, a in enumerate(model.gas_grid)})
    return model.gas_grid


def reference_9dof(key: str) -> dict:
    path = OUT / key / "9dof" / "reference.npz"
    if not path.exists():
        raise FileNotFoundError(f"{path}: run scripts/bush6_reference_9dof.py {key} first")
    return dict(np.load(path))


def replay_for(key: str) -> RollerReplay:
    ref = reference_9dof(key)
    return RollerReplay(
        ref["theta_rad"],
        ref["eccentricity_x_m"],
        ref["eccentricity_y_m"],
        ref["rotor_attitude_deviation_rad"],
        geometry().angular_speed_rad_s,
    )


def build_model(key: str, roller: str, **over) -> Bush6Model:
    cfg = condition_config(key, roller=roller, **over)
    replay = replay_for(key) if roller == "M2" else None
    # sensitivity settings (``over``) are this study's declared overrides (INPUT_REGISTRY_SPEC 6)
    return Bush6Model(
        geometry(),
        cfg,
        replay=replay,
        gas_grid=gas_grid(key),
        inputs_declared=None if over else rcs.inputs.resolve(key),
        declare_reason=f"bush6_contact 민감도: {over}" if over else None,
        label=f"bush6_contact {key} {roller}",
    )


# ---------------------------------------------------------------------------------------------
# Diagnostics (7.1 columns)
# ---------------------------------------------------------------------------------------------


def classify(load: float, xi: float) -> str:
    if not load >= LOAD_THRESHOLD_N:
        return "off"
    if xi > 0.6:
        return "mouth"
    if xi < -0.6:
        return "recess"
    return "face"


def frame_row(model: Bush6Model, theta: float, q, qdot, *, damping: bool) -> tuple[dict, dict]:
    ev = model.evaluate(theta, q, qdot, damping=damping)
    pose = ev["pose"]
    q_ref, _ = model.reference_state(theta)
    dev = np.asarray(q, float) - q_ref
    row: dict[str, object] = {"theta_deg": degrees(theta)}
    row.update(
        dx_in_um=dev[0] * 1e6,
        dy_in_um=dev[1] * 1e6,
        phi_in_mrad=q[2] * 1e3,
        dx_out_um=dev[3] * 1e6,
        dy_out_um=dev[4] * 1e6,
        phi_out_mrad=q[5] * 1e3,
    )
    # dphi_r actually applied (M2: replayed) and the groove-centre deviation O_h - O_h,ref
    phi_ref = _phi_ref(model, theta)
    row["dphi_r_mrad"] = (pose.phi - phi_ref) * 1e3
    pin = frames.crank_pin_position(model.throw, theta)
    groove_ref, _ = frames.groove_centre(
        frames.BodyState(pin[0], pin[1], phi_ref, 0.0, 0.0, 0.0), model.lever
    )
    row["Oh_dx_um"] = (pose.groove[0] - groove_ref[0]) * 1e6
    row["Oh_dy_um"] = (pose.groove[1] - groove_ref[1]) * 1e6
    nodes = {}
    capped = 0
    fric_c = fric_f = 0.0
    for piece, name in zip(ev["pieces"], ("in", "out"), strict=True):
        for face_name, res in (("curved", piece.curved), ("flat", piece.flat)):
            face = f"{name}_{face_name}"
            row[f"N_{face}_n"] = res.load_n
            row[f"xi_{face}"] = res.xi
            row[f"class_{face}"] = classify(res.load_n, res.xi)
            row[f"hmin_{face}_um"] = float(res.h.min()) * 1e6
            capped += int(res.capped)
            nodes[face] = res
        fric_c += piece.curved.power_w
        fric_f += piece.flat.power_w
    rot = ev["rotor"]
    row.update(
        FBx=ev["FB"][0],
        FBy=ev["FB"][1],
        MB=ev["MB"],
        Fjx=rot["journal"][0],
        Fjy=rot["journal"][1],
        Nc=model.seal_normal,
        Mseal=rot["seal"][2],
        Mj=rot["journal"][2],
        Mgas=rot["gas"][2],
        Ir_phiddot_ref=model.i_r * pose.phi_ddot_ref,
        P_fric_curved_w=fric_c,
        P_fric_flat_w=fric_f,
        capped_nodes=capped,
    )
    required = model.i_r * pose.phi_ddot_ref + rot["cm_term"]
    if model.config.roller == "M0":
        # Bush moment the prescribed rotor motion needs (7.1), CM term included.
        row["MB_req"] = required - rot["gas"][2] - rot["seal"][2] - rot["journal"][2]
    if model.config.roller == "M2":
        row["RM_resid"] = model.i_r * (pose.phi_ddot_ref + pose.dphi_ddot) + rot["cm_term"] - rot["moment_sum"]
    return row, {"pieces": ev["pieces"], "nodes": nodes}


def _phi_ref(model: Bush6Model, theta: float) -> float:
    from mochi.common.rigid_body import _reference_attitude

    return _reference_attitude(model.geometry, theta)[0]


def write_table(folder: Path, name: str, rows: list[dict], title: str) -> None:
    cols = list(rows[0].keys())
    for r in rows[1:]:
        for c in r:
            if c not in cols:
                cols.append(c)
    with open(folder / f"{name}.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in rows:
            w.writerow([_fmt(r.get(c, "")) for c in cols])
    num_cols = [c for c in cols if all(isinstance(r.get(c), (int, float, np.floating)) for r in rows)]
    if num_cols:
        write_dat(
            folder / f"{name}.dat",
            num_cols,
            [point_zone(name, [np.array([float(r[c]) for r in rows]) for c in num_cols])],
            title=title,
        )


def _fmt(v):
    if isinstance(v, (float, np.floating)):
        return f"{float(v):.9g}"
    return v


def write_nodes(folder: Path, model: Bush6Model, theta: float, q, qdot, damping: bool) -> None:
    _, extra = frame_row(model, theta, q, qdot, damping=damping)
    rows = []
    for face, res in extra["nodes"].items():
        for i in range(res.coord.size):
            rows.append(
                {
                    "face": face,
                    "coord": "beta_world_rad" if face.endswith("curved") else "s_pad_m",
                    "x": float(res.coord[i]),
                    "h_um": float(res.h[i]) * 1e6,
                    "p_mpa": float(res.p[i]) * 1e-6,
                    "N_n": float(res.normal_n[i]),
                    "ft_n": float(res.friction_n[i]),
                    "slip_m_s": float(res.slip_m_s[i]),
                }
            )
    with open(folder / f"nodes_{int(round(degrees(theta))):03d}.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow({k: _fmt(v) for k, v in r.items()})


# ---------------------------------------------------------------------------------------------
# Case runs
# ---------------------------------------------------------------------------------------------


def initial_static(model: Bush6Model) -> np.ndarray:
    _, v = model.reference_state(0.0)
    frame = solve_static_frame(model, 0.0, v)
    if frame.status == "fail":
        raise RuntimeError(f"no initial quasi-static state: {frame.reason}")
    return frame.q


def run_case(name: str) -> str:
    try:
        return _run_case(name)
    except Exception:
        import traceback

        raise RuntimeError(name + "\n" + traceback.format_exc()) from None


def _run_case(name: str) -> str:
    key, roller, solve, over = all_cases()[name]
    folder = OUT / name
    folder.mkdir(parents=True, exist_ok=True)
    model = build_model(key, roller, **over)
    started = time.perf_counter()
    meta: dict[str, object] = {
        "case": name,
        "condition": key,
        "roller": roller,
        "solve": solve,
        "config": asdict(model.config),
        "inputs": model.inputs_stamp,
        "rpm": RPM,
    }
    rows = []
    if solve == "A":
        # Two passes, friction direction from pass 1's own rates (spec 3.1).
        two = solve_static_orbit_two_pass(model, THETAS)
        pass2, rates = two.frames, two.rates
        q2 = np.array([f.q for f in pass2])
        meta["pass_difference"] = {
            "position_um_max": two.position_diff_um_max,
            "angle_mrad_max": two.angle_diff_mrad_max,
        }
        statuses = [f.status for f in pass2]
        meta["status_counts"] = {s: statuses.count(s) for s in ("ok", "floating", "fail")}
        meta["floating_fraction"] = float(np.mean([s != "ok" for s in statuses]))
        meta["rotor_residual_max_nm"] = float(
            max((abs(f.rotor_residual_nm) for f in pass2 if f.status == "ok"), default=0.0)
        )
        meta["piece_residual_max"] = float(max(f.residual_norm for f in pass2 if f.status == "ok"))
        for j, (theta, frame) in enumerate(zip(THETAS, pass2, strict=True)):
            row, _ = frame_row(model, float(theta), frame.q, rates[j], damping=False)
            row["status"] = frame.status
            row["status_reason"] = frame.reason
            rows.append(row)
        qs, qds, damping = q2, rates, False
    else:
        q0 = initial_static(model)
        _, v0 = model.reference_state(0.0)
        dyn = integrate_dynamic(model, q0, v0, THETAS)
        meta.update(
            revolutions=dyn.revolutions,
            periodic=dyn.periodic,
            period_pos_diff_um=dyn.period_pos_diff_m * 1e6,
            period_ang_diff_mrad=dyn.period_ang_diff_rad * 1e3,
            nfev=dyn.nfev,
        )
        for j, theta in enumerate(THETAS):
            row, _ = frame_row(model, float(theta), dyn.q[j], dyn.qdot[j], damping=True)
            rows.append(row)
        qs, qds, damping = dyn.q, dyn.qdot, True
        with open(folder / "events.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=["theta_deg", "face", "direction", "hdot_m_s"])
            w.writeheader()
            for e in dyn.events:
                w.writerow({k: _fmt(v) for k, v in e.items()})
        meta["events"] = len(dyn.events)
        if dyn.last_revs is not None:
            np.save(folder / "last_revs.npy", dyn.last_revs)
    np.savez(folder / "state.npz", theta=THETAS, q=qs, qdot=qds)
    write_table(folder, "orbit", rows, f"bush6 {name} ({RPM} rpm)")
    for deg in NODE_ANGLES_DEG:
        j = int(round(deg / 0.5))
        write_nodes(folder, model, float(THETAS[j]), qs[j], qds[j], damping)
    meta["capped_frames"] = int(sum(1 for r in rows if r["capped_nodes"] > 0))
    meta["wall_s"] = time.perf_counter() - started
    (folder / "meta.json").write_text(json.dumps(meta, indent=1, default=float), encoding="utf-8")
    return f"{name}: {meta['wall_s']:.0f} s"


# ---------------------------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------------------------


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("command", nargs="?", default="run", choices=("run", "validate"))
    parser.add_argument("cases", nargs="*")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--list", action="store_true")
    args = parser.parse_args(argv)
    cases = all_cases()
    if args.list:
        for name in cases:
            print(name)
        print(len(cases), "cases")
        return 0
    if args.command == "validate":
        import bush6_validate

        return bush6_validate.main()
    for key in CONDITION_KEYS:
        gas_grid(key)
    names = args.cases or list(cases)
    # static (A) first: they are the slowest single runs
    names.sort(key=lambda n: cases[n][2] != "A")  # stable: keeps the given order otherwise
    if args.workers <= 1:
        for name in names:
            print(run_case(name), flush=True)
        return 0
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(run_case, n): n for n in names}
        for fut in as_completed(futures):
            try:
                print(fut.result(), flush=True)
            except Exception as exc:  # noqa: BLE001 -- report and keep the other cases going
                print(f"{futures[fut]}: FAILED {exc!r}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
