"""Before/after comparison of the 9-DOF seal-friction sign fix (2026-11-23).

Old: ``results/bush6_contact/<cond>/9dof/reference.npz`` (friction +mu N sgn(v) t on the rotor).
New: ``results/seal_sign_fix/<cond>/9dof/reference.npz`` (friction -mu N sgn(v) t, opposing the
slide). Both are 3600 rpm, drawing bush (delta = 0), 720 samples, same solver settings.

Writes ``results/seal_sign_fix/compare.csv|.dat``, ``summary.json`` and one figure per quantity
in ``results/seal_sign_fix/figures/<cond>/`` (each with its .dat).

    PYTHONPATH=src python scripts/seal_sign_fix_compare.py
"""

from __future__ import annotations

import csv
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import bush6_contact as B  # noqa: E402
from bush6_compare import _plt, _save  # noqa: E402

from mochi.common.contact import contact_sliding_speed_m_s  # noqa: E402
from mochi.common.geometry import RotaryGeometry  # noqa: E402

OLD = ROOT / "results" / "bush6_contact"
NEW = ROOT / "results" / "seal_sign_fix"
FACES = ("in_curved", "in_flat", "out_curved", "out_flat")
FACE_KO = {
    "in_curved": "흡입 곡면",
    "in_flat": "흡입 평면",
    "out_curved": "토출 곡면",
    "out_flat": "토출 평면",
}
COND_KO = {"seer_a": "SEER A", "pc2": "제품압력"}
POWERS = (
    "curved_friction_power_w",
    "flat_friction_power_w",
    "journal_friction_power_w",
    "seal_contact_friction_power_w",
)


def load(folder: Path) -> tuple[dict, dict]:
    z = np.load(folder / "reference.npz")
    meta = json.loads((folder / "reference_meta.json").read_text(encoding="utf-8"))
    return {k: z[k] for k in z.files}, meta


def seal_power(ref: dict, geometry: RotaryGeometry) -> np.ndarray:
    """Power the seal friction does on the rotor, F_t v (W); negative = dissipative."""

    rr = geometry.rotor_radius_m
    v = np.array([contact_sliding_speed_m_s(geometry, float(t)) for t in ref["theta_rad"]])
    return ref["ch_seal_moment_nm"] / rr * v  # M_seal = R_r F_t


def compare(key: str, geometry: RotaryGeometry) -> tuple[dict, dict, dict]:
    old, m_old = load(OLD / key / "9dof")
    new, m_new = load(NEW / key / "9dof")
    if not np.allclose(old["theta_rad"], new["theta_rad"]):
        raise RuntimeError(f"{key}: sampling differs")
    s: dict[str, float] = {}

    def both(name, a, b, scale=1.0):
        a, b = np.asarray(a) * scale, np.asarray(b) * scale
        s[f"{name}_old_min"], s[f"{name}_old_max"] = float(a.min()), float(a.max())
        s[f"{name}_new_min"], s[f"{name}_new_max"] = float(b.min()), float(b.max())
        s[f"{name}_old_mean"], s[f"{name}_new_mean"] = float(a.mean()), float(b.mean())
        s[f"{name}_max_abs_diff"] = float(np.max(np.abs(b - a)))

    both(
        "dphi_r_mrad", old["rotor_attitude_deviation_rad"], new["rotor_attitude_deviation_rad"], 1e3
    )
    ec_o = np.hypot(old["eccentricity_x_m"], old["eccentricity_y_m"])
    ec_n = np.hypot(new["eccentricity_x_m"], new["eccentricity_y_m"])
    both("ec_um", ec_o, ec_n, 1e6)
    s["ec_vector_max_abs_diff_um"] = float(
        np.max(
            np.hypot(
                new["eccentricity_x_m"] - old["eccentricity_x_m"],
                new["eccentricity_y_m"] - old["eccentricity_y_m"],
            )
        )
        * 1e6
    )
    for p in ("in", "out"):
        both(f"phi_{p}_mrad", old[f"{p}_piece_attitude_rad"], new[f"{p}_piece_attitude_rad"], 1e3)
        d = np.hypot(
            new[f"{p}_piece_x_m"] - old[f"{p}_piece_x_m"],
            new[f"{p}_piece_y_m"] - old[f"{p}_piece_y_m"],
        )
        s[f"pos_{p}_max_abs_diff_um"] = float(d.max() * 1e6)
    both("seal_moment_nm", old["ch_seal_moment_nm"], new["ch_seal_moment_nm"])
    both("seal_normal_n", old["seal_normal_force_n"], new["seal_normal_force_n"])
    both("gas_moment_nm", old["ch_gas_moment_nm"], new["ch_gas_moment_nm"])
    both("bush_moment_nm", old["ch_bush_curved_moment_nm"], new["ch_bush_curved_moment_nm"])
    jo = np.hypot(old["ch_journal_force_x_n"], old["ch_journal_force_y_n"])
    jn = np.hypot(new["ch_journal_force_x_n"], new["ch_journal_force_y_n"])
    both("journal_force_n", jo, jn)
    p_old, p_new = seal_power(old, geometry), seal_power(new, geometry)
    s["seal_power_on_rotor_old_mean_w"], s["seal_power_on_rotor_new_mean_w"] = (
        float(p_old.mean()),
        float(p_new.mean()),
    )
    s["seal_power_on_rotor_old_frac_positive"] = float(np.mean(p_old > 0))
    s["seal_power_on_rotor_new_frac_positive"] = float(np.mean(p_new > 0))
    for face in FACES:
        sep = f"{face}_separation_m"
        both(f"hmin_{face}_um", old[sep], new[sep], 1e6)
        both(f"N_{face}_n", old[f"{face}_N_n"], new[f"{face}_N_n"])
        both(f"asp_{face}_n", old[f"{face}_asp_n"], new[f"{face}_asp_n"])
        co = np.array(
            [B.classify(n, x) for n, x in zip(old[f"{face}_N_n"], old[f"{face}_xi"], strict=True)]
        )
        cn = np.array(
            [B.classify(n, x) for n, x in zip(new[f"{face}_N_n"], new[f"{face}_xi"], strict=True)]
        )
        s[f"class_{face}_agree_pct"] = float(np.mean(co == cn) * 100)
    for pw in POWERS:
        s[f"{pw}_old"], s[f"{pw}_new"] = float(m_old[pw]), float(m_new[pw])
    s["wall_s_new"] = float(m_new["wall_s"])
    s["new_vs_clearance_cache_max_abs_diff"] = m_new["cache_check_max_abs_diff"]
    s["new_separation_check_m"] = m_new["separation_check_max_abs_diff_m"]
    extra = {"seal_power_old": p_old, "seal_power_new": p_new}
    return s, old, new | extra


def figures(key: str, old: dict, new: dict, geometry: RotaryGeometry) -> None:
    plt = _plt()
    th_raw = np.degrees(old["theta_rad"]) % 360.0
    order = np.argsort(th_raw)  # the orbit starts at the seal-over exit (5.96 deg); plot 0-360
    th = th_raw[order]
    folder = NEW / "figures" / key
    cond = COND_KO[key]

    def line(name, a, b, ylabel, scale=1.0, extra_cols=None):
        a = np.asarray(a)[order]
        b = np.asarray(b)[order]
        fig, ax = plt.subplots(figsize=(6.0, 3.6))
        ax.plot(
            th,
            np.asarray(a) * scale,
            color="#7f7f7f",
            lw=1.6,
            label="수정 전 (마찰이 미끄럼을 도움)",
        )
        ax.plot(
            th,
            np.asarray(b) * scale,
            color="#1f77b4",
            lw=1.6,
            label="수정 후 (마찰이 미끄럼을 막음)",
        )
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 60))
        ax.set_xlabel(r"$\theta$ (°)")
        ax.set_ylabel(ylabel)
        ax.legend(
            loc="lower left", bbox_to_anchor=(0.0, 1.02), ncol=2, borderaxespad=0.0, fontsize=10
        )
        cols = {"theta_deg": th, "old": np.asarray(a) * scale, "new": np.asarray(b) * scale}
        cols.update(extra_cols or {})
        _save(
            fig,
            folder / f"{name}.png",
            cols,
            f"{cond} 3600 rpm 9-DOF, seal-friction sign fix: {name}",
        )

    line(
        "dphi_r",
        old["rotor_attitude_deviation_rad"],
        new["rotor_attitude_deviation_rad"],
        r"$\delta\varphi_r$ (mrad)",
        1e3,
    )
    line(
        "seal_moment",
        old["ch_seal_moment_nm"],
        new["ch_seal_moment_nm"],
        r"$M_\mathrm{seal}$ (N·m, 반시계 +)",
    )
    line(
        "seal_power_on_rotor",
        new["seal_power_old"],
        new["seal_power_new"],
        r"$F_t\,v$ (W, 롤러에 한 일률)",
    )
    line(
        "phi_in",
        old["in_piece_attitude_rad"],
        new["in_piece_attitude_rad"],
        r"$\varphi_\mathrm{in}$ (mrad)",
        1e3,
    )
    line(
        "phi_out",
        old["out_piece_attitude_rad"],
        new["out_piece_attitude_rad"],
        r"$\varphi_\mathrm{out}$ (mrad)",
        1e3,
    )
    line(
        "ec",
        np.hypot(old["eccentricity_x_m"], old["eccentricity_y_m"]),
        np.hypot(new["eccentricity_x_m"], new["eccentricity_y_m"]),
        r"$|\mathbf{e}_c|$ (µm)",
        1e6,
    )
    for face in FACES:
        line(
            f"hmin_{face}",
            old[f"{face}_separation_m"],
            new[f"{face}_separation_m"],
            f"{FACE_KO[face]} 최소 간극 (µm)",
            1e6,
        )
        line(
            f"load_{face}", old[f"{face}_N_n"], new[f"{face}_N_n"], f"{FACE_KO[face]} 초과 하중 (N)"
        )


def write_table(rows: list[dict]) -> None:
    cols = ["condition"] + [
        c for c in rows[0] if c != "condition" and not isinstance(rows[0][c], dict)
    ]
    with open(NEW / "compare.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in rows:
            w.writerow([r[c] if isinstance(r[c], str) else f"{r[c]:.9g}" for c in cols])
    from mochi.film9.io import point_zone, write_dat

    num = [c for c in cols if c != "condition"]
    write_dat(
        NEW / "compare.dat",
        ["case"] + num,
        [
            point_zone(
                "seal_sign_fix",
                [np.arange(len(rows), dtype=float)]
                + [np.array([float(r[c]) for r in rows]) for c in num],
            )
        ],
        title="9-DOF 3600 rpm before/after seal-friction sign fix; case 0 = seer_a, 1 = pc2",
    )


def main() -> int:
    geometry = replace(RotaryGeometry.default(), frequency_hz=60.0)
    rows, summary = [], {}
    for key in ("seer_a", "pc2"):
        s, old, new = compare(key, geometry)
        figures(key, old, new, geometry)
        summary[key] = s
        rows.append({"condition": key} | s)
    write_table(rows)
    (NEW / "summary.json").write_text(
        json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8"
    )
    for key, s in summary.items():
        print(f"== {key}")
        for k, v in s.items():
            print(f"  {k}: {v}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
