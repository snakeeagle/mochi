"""Oil-pocket pumping and pressure on a stored dynamic orbit, against the prescribed motion.

    PYTHONPATH=src python scripts/oil_pocket_dynamic.py [case]      # default pc2_3600rpm_dig000

Takes the orbit of ``results/clearance_study/cases/<case>/orbit.npz`` (the clearance study: film
grid N_s / N_beta = 162 / 242 chosen by the grid-convergence check, CLEARANCE_STUDY.md 6.6) and
repeats the analysis of ``oil_pocket_pumping.py`` with the dynamic positions instead of the
prescribed motion. No new run: post-processing of the stored samples (last revolution, 180
crank angles, 2 deg apart, true theta = omega t).

* V_o: exact 1 um column integral (``Pocket.volume_at``) at each stored sample, with the groove
  centre rebuilt from the journal eccentricity and the rotor attitude deviation, and the IN / OUT
  pieces at their stored centres (piece attitude < 2e-5 rad ignored).
* Outlet (A_o, L_o): the rotor-centre and attitude deviations from the prescribed motion are
  interpolated (periodic, linear) onto the 0.25 deg outlet grid and the channel geometry is
  rebuilt there.
* The prescribed motion is evaluated on the same 180 crank angles and the same outlet grid, so
  the two results differ only by the motion.

Outputs ``results/oil_pocket/dynamic_<case>/``: one plot per file with a Tecplot .dat beside it,
and ``summary.json``.
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from oil_pocket_pumping import OUTLET_STEP_DEG, outlet, pressure_model  # noqa: E402
from oil_pocket_volume import Pocket  # noqa: E402

from mochi.common import frames  # noqa: E402
from mochi.common.films import LUBRICANT_VISCOSITY_PA_S  # noqa: E402
from mochi.common.geometry import RotaryGeometry, prescribed_state  # noqa: E402
from mochi.common.oil import OIL, OIL_TEMPERATURE_C, density_kg_m3  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402

CASES = ROOT / "results" / "clearance_study" / "cases"
OUT_ROOT = ROOT / "results" / "oil_pocket"


def centres(geometry: RotaryGeometry, theta: float, ej, rdev: float):
    """Rotor (bore) centre and groove centre (m) for a journal eccentricity and attitude
    deviation from the prescribed motion (as ``mochi.film9.animation._frame_state``)."""

    st = prescribed_state(geometry, theta)
    phi = st.rotor_orientation_rad + rdev
    pin = np.array(frames.crank_pin_position(geometry.eccentricity_m, theta))
    bore = pin + np.asarray(ej, dtype=float)
    rotor = frames.BodyState(bore[0], bore[1], phi, 0.0, 0.0, 0.0)
    groove = np.array(frames.groove_centre(rotor, geometry.cutout_offset_m)[0])
    return bore, groove


def periodic(th_s: np.ndarray, values: np.ndarray, th: np.ndarray) -> np.ndarray:
    base = float(th_s[0])
    xs = np.mod(th - base, 2.0 * np.pi) + base
    return np.interp(xs, np.append(th_s, base + 2.0 * np.pi), np.append(values, values[0]))


def main(argv: list[str]) -> int:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 13

    case = argv[0] if argv else "pc2_3600rpm_dig000"
    orbit = np.load(CASES / case / "orbit.npz")
    meta = json.loads((CASES / case / "meta.json").read_text(encoding="utf-8"))
    if float(orbit["dig_um"]) != 0.0:
        raise SystemExit("Pocket uses the undug bush outline; this script is for dig 0 cases.")
    out = OUT_ROOT / f"dynamic_{case}"
    out.mkdir(parents=True, exist_ok=True)
    freq = float(orbit["frequency_hz"])
    geometry = replace(RotaryGeometry.default(), frequency_hz=freq)
    omega = 2.0 * np.pi * freq
    rho = density_kg_m3(OIL_TEMPERATURE_C, OIL)
    mu = LUBRICANT_VISCOSITY_PA_S

    order = np.argsort(np.mod(orbit["crank_angle_rad"], 2.0 * np.pi))
    th = np.mod(orbit["crank_angle_rad"], 2.0 * np.pi)[order]
    ej = np.stack([orbit["eccentricity_x_m"], orbit["eccentricity_y_m"]], axis=1)[order]
    rdev = orbit["rotor_attitude_deviation_rad"][order]
    p_in = np.stack([orbit["in_piece_x_m"], orbit["in_piece_y_m"]], axis=1)[order]
    p_out = np.stack([orbit["out_piece_x_m"], orbit["out_piece_y_m"]], axis=1)[order]
    step = np.diff(th)
    assert np.allclose(step, step[0], atol=1e-9), "samples must be uniform in theta"

    for t in (0.3, 2.0, 4.5):  # the rebuild must give the prescribed motion at zero deviation
        rc0, gc0 = centres(geometry, t, (0.0, 0.0), 0.0)
        st0 = prescribed_state(geometry, t)
        assert np.allclose(rc0, st0.rotor_center_m, atol=1e-12)
        assert np.allclose(gc0, st0.cutout_center_m, atol=1e-12)
    pocket = Pocket(geometry)
    deg = np.degrees(th)
    v_dyn, v_pre, d_groove = [], [], []
    for k, t in enumerate(th):
        _, gc = centres(geometry, float(t), ej[k], float(rdev[k]))
        v_dyn.append(pocket.volume_at(gc[0], gc[1], p_in[k], p_out[k])["total"])
        v_pre.append(pocket.volume(float(deg[k]))["total"])
        d_groove.append(gc - np.asarray(prescribed_state(geometry, float(t)).cutout_center_m))
    v_dyn, v_pre, d_groove = np.array(v_dyn), np.array(v_pre), np.array(d_groove)
    # piece offsets from where the prescribed motion would put them
    pre_pieces = np.array([pocket.groove_centre(float(d)) for d in deg])
    din = p_in - (pre_pieces + np.array([pocket.shift, 0.0]))
    dout = p_out - (pre_pieces - np.array([pocket.shift, 0.0]))

    deg_o = np.arange(0.0, 360.0, OUTLET_STEP_DEG)
    th_o = np.radians(deg_o)
    ejx_o, ejy_o, rdev_o = (periodic(th, a, th_o) for a in (ej[:, 0], ej[:, 1], rdev))
    rows_dyn = [
        outlet(geometry, float(t), mu, centres(geometry, float(t), (ejx_o[i], ejy_o[i]), rdev_o[i]))
        for i, t in enumerate(th_o)
    ]
    rows_pre = [outlet(geometry, float(t), mu) for t in th_o]

    res = {
        "dynamic": pressure_model(th, v_dyn, th_o, rows_dyn, omega, rho, mu),
        "prescribed": pressure_model(th, v_pre, th_o, rows_pre, omega, rho, mu),
    }

    def stats(m, v):
        dp, q = m["dp"], m["q"]
        return {
            "V_min_cm3": float(v.min()) * 1e6,
            "V_max_cm3": float(v.max()) * 1e6,
            "theta_V_min_deg": float(deg[v.argmin()]),
            "theta_V_max_deg": float(deg[v.argmax()]),
            "dV_cm3": float(np.ptp(v)) * 1e6,
            "fourier_fit_error_cm3": m["fit_err"] * 1e6,
            "Q_max_cm3_s": float(np.abs(q).max()) * 1e6,
            "Q_mean_abs_cm3_s": float(np.mean(np.abs(q))) * 1e6,
            "A_o_mm2": [float(m["od"]["area"].min()) * 1e6, float(m["od"]["area"].max()) * 1e6],
            "L_o_mm": [float(m["od"]["length"].min()) * 1e3, float(m["od"]["length"].max()) * 1e3],
            "dp_min_kpa": float(dp.min()) / 1e3,
            "dp_max_kpa": float(dp.max()) / 1e3,
            "inertia_max_kpa": float(np.abs(m["inertia"]).max()) / 1e3,
            "loss_max_kpa": float(np.abs(m["loss"]).max()) / 1e3,
            "laminar_max_kpa": float(np.abs(m["lam"]).max()) / 1e3,
            "compressible": m["compressible"],
            "max_compressible_diff_kpa": max(
                c["max_diff_from_incompressible_kpa"] for c in m["compressible"].values()
            ),
            "helmholtz_hz": m["helm"],
        }

    # finite-difference flow on the raw samples: shows anything the 12-harmonic fit filters out
    def q_fd(v):
        return -omega * (np.roll(v, -1) - np.roll(v, 1)) / (2.0 * step[0])

    qd, qp = q_fd(v_dyn), q_fd(v_pre)
    dyn, pre = res["dynamic"], res["prescribed"]
    summary = {
        "case": case,
        "orbit": str((CASES / case / "orbit.npz").relative_to(ROOT)),
        "fingerprint": meta.get("fingerprint"),
        "film_grid": {"n_s": meta["settings"]["n_s"], "n_beta": meta["settings"]["n_beta"]},
        "revolutions": float(orbit["revolutions"]),
        "samples": int(th.size),
        "condition": meta.get("condition_label"),
        "rpm": float(orbit["rpm"]),
        "dig_um": float(orbit["dig_um"]),
        "motion_deviation": {
            "groove_dx_um": [float(d_groove[:, 0].min()) * 1e6, float(d_groove[:, 0].max()) * 1e6],
            "groove_dy_um": [float(d_groove[:, 1].min()) * 1e6, float(d_groove[:, 1].max()) * 1e6],
            "in_piece_offset_um_max": float(np.hypot(*din.T).max()) * 1e6,
            "out_piece_offset_um_max": float(np.hypot(*dout.T).max()) * 1e6,
            "rotor_attitude_deviation_mrad": [float(rdev.min()) * 1e3, float(rdev.max()) * 1e3],
            "journal_eccentricity_um_max": float(np.hypot(*ej.T).max()) * 1e6,
        },
        "V_dyn_minus_pre_mm3": {
            "min": float((v_dyn - v_pre).min()) * 1e9,
            "max": float((v_dyn - v_pre).max()) * 1e9,
            "theta_absmax_deg": float(deg[np.abs(v_dyn - v_pre).argmax()]),
        },
        "Q_fd_raw_cm3_s": {
            "dynamic_max": float(np.abs(qd).max()) * 1e6,
            "prescribed_max": float(np.abs(qp).max()) * 1e6,
            "max_abs_diff": float(np.abs(qd - qp).max()) * 1e6,
            "theta_max_abs_diff_deg": float(deg[np.abs(qd - qp).argmax()]),
        },
        "dynamic": stats(dyn, v_dyn),
        "prescribed_same_samples": stats(pre, v_pre),
        "dp_dyn_minus_pre_kpa_max_abs": float(np.abs(dyn["dp"] - pre["dp"]).max()) / 1e3,
        "Q_dyn_minus_pre_cm3_s_max_abs": float(np.abs(dyn["q"] - pre["q"]).max()) * 1e6,
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")

    def figure(stem, xs, ys, labels, ylabel, styles):
        fig, ax = plt.subplots(figsize=(4.8, 3.0), dpi=200)
        for y, lab, st in zip(ys, labels, styles, strict=True):
            ax.plot(xs, y, st, lw=1.6 if st == "k-" else 1.2, label=lab)
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 90))
        ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
        ax.set_ylabel(ylabel, fontfamily="Malgun Gothic")
        ax.grid(alpha=0.3)
        if len(ys) > 1:
            ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=False,
                      prop={"family": "Malgun Gothic", "size": 10})
        fig.tight_layout()
        fig.savefig(out / f"{stem}.png")
        plt.close(fig)

    xd = np.degrees(dyn["x"])
    labels = ["동역학 ($\\delta$ = 0 µm)", "기준 운동"]
    figure("volume_difference", deg, [(v_dyn - v_pre) * 1e9], [""],
           r"$V_o$ 차이 (동역학 - 기준) (mm³)", ["k-"])
    figure("pumping_flow_compare", xd, [dyn["q"] * 1e6, pre["q"] * 1e6], labels,
           r"펌핑 유량 $Q_o$ (cm³/s)", ["k-", "k--"])
    figure("pocket_pressure_compare", xd, [dyn["dp"] / 1e3, pre["dp"] / 1e3], labels,
           r"$\Delta p_o$ (kPa)", ["k-", "k--"])
    figure("outlet_area_compare", deg_o, [dyn["od"]["area"] * 1e6, pre["od"]["area"] * 1e6],
           labels, r"출구 최소 단면적 $A_o$ (mm²)", ["k-", "k--"])

    write_dat(
        out / "volume_difference.dat",
        ["theta_deg", "V_o_dynamic_cm3", "V_o_prescribed_cm3", "dV_mm3", "Q_fd_dynamic_cm3_s",
         "Q_fd_prescribed_cm3_s", "groove_dx_um", "groove_dy_um"],
        [point_zone("volume", [deg, v_dyn * 1e6, v_pre * 1e6, (v_dyn - v_pre) * 1e9, qd * 1e6,
                               qp * 1e6, d_groove[:, 0] * 1e6, d_groove[:, 1] * 1e6])],
        title=f"Oil pocket volume on the {case} orbit (film grid 162 / 242) vs prescribed motion, "
        "1 um columns, stored samples; Q_fd = central difference on the samples",
    )
    write_dat(
        out / "pumping_flow_compare.dat",
        ["theta_deg", "Q_o_dynamic_cm3_s", "Q_o_prescribed_cm3_s"],
        [point_zone("pumping_flow", [xd, dyn["q"] * 1e6, pre["q"] * 1e6])],
        title=f"Pumping flow, 12-harmonic fit, {case} orbit vs prescribed motion",
    )
    write_dat(
        out / "pocket_pressure_compare.dat",
        ["theta_deg", "dp_dynamic_kPa", "dp_prescribed_kPa", "inertia_dynamic_kPa",
         "loss_dynamic_kPa", "laminar_dynamic_kPa"],
        [point_zone("pocket_pressure", [xd, dyn["dp"] / 1e3, pre["dp"] / 1e3,
                                        dyn["inertia"] / 1e3, dyn["loss"] / 1e3,
                                        dyn["lam"] / 1e3])],
        title=f"Pocket pressure minus crank-space pressure, {case} orbit vs prescribed motion",
    )
    write_dat(
        out / "outlet_area_compare.dat",
        ["theta_deg", "A_o_dynamic_mm2", "A_o_prescribed_mm2", "L_o_dynamic_mm",
         "L_o_prescribed_mm"],
        [point_zone("outlet", [deg_o, dyn["od"]["area"] * 1e6, pre["od"]["area"] * 1e6,
                               dyn["od"]["length"] * 1e3, pre["od"]["length"] * 1e3])],
        title=f"Pocket outlet narrowest area and equivalent length, {case} orbit vs prescribed",
    )
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
