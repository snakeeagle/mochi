"""Compare the film-less contact model with the 9-DOF model and the PC2 experiment (spec 6, 7).

    PYTHONPATH=src python scripts/bush6_compare.py            # tables, gap fields, figures
    PYTHONPATH=src python scripts/bush6_compare.py --no-figs  # numbers only

Reads ``results/bush6_contact/<cond>/<case>/{orbit.csv,state.npz,meta.json}`` and
``<cond>/9dof/reference.npz``; writes ``compare_9dof.csv``, ``summary.json``,
``<cond>/gap_field.npz``, ``pc2/exp_compare.csv``, ``pc2/exp_rank.json`` and the figures under
``results/bush6_contact/figures/<topic>/`` (each PNG with its Tecplot ``.dat``).
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import bush6_contact as B  # noqa: E402

from mochi.common import frames, preflight  # noqa: E402
from mochi.common.films import flat_contact_length_m  # noqa: E402
from mochi.common.rigid_body import _reference_attitude, rotor_land_interval  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402
from mochi.gt7.bush_contact6 import FACES, Bush6Model  # noqa: E402

OUT = B.OUT
FIG = OUT / "figures"
THETA_DEG = np.arange(720) * 0.5
MODELS = ("9dof", "M0-A", "M1-A", "M1-B", "M2-B")
STILL_MODELS = ("9dof", "M0-A", "M1-A", "M1-B")
LABEL = {
    "9dof": "유막 9 자유도",
    "M0-A": "M0-A",
    "M1-A": "M1-A",
    "M1-B": "M1-B",
    "M2-B": "M2-B",
    "exp": "실험 (중앙값)",
}
#: sensitivity case labels for figures (symbols, not case ids)
SENS_LABEL = {  # plain words: native chart categories cannot hold subscripts
    "M1-B": "기준", "M1-B_mub0.05": "부시 마찰 0.05", "M1-B_mub0.15": "부시 마찰 0.15",
    "M1-B_chi0": "χ = 0", "M1-B_chi30": "χ = 30", "M1-B_chi3000": "χ = 3000",
    "M1-B_winkler1": "Winkler 1 mm", "M1-B_winkler4": "Winkler 4 mm",
    "M1-B_muj0": "저널 마찰 0", "M1-B_muj0.1": "저널 마찰 0.1",
    "M1-B_nodes61": "절점 61/41", "M1-B_nodes3+2": "절점 3+2",
}
STYLE = {  # spec 9.2
    "9dof": {"color": "#000000", "ls": "-", "lw": 2.4},
    "M0-A": {"color": "#d62728", "ls": ":", "lw": 2.0},
    "M1-A": {"color": "#1f4fbf", "ls": "--", "lw": 1.8},
    "M1-B": {"color": "#2ca02c", "ls": "-", "lw": 1.0},
    "M2-B": {"color": "#7b3fa0", "ls": "-.", "lw": 1.6},
}
FACE_TEX = {
    "in_curved": r"$B_S$ 곡면",
    "in_flat": r"$B_S$ 평면",
    "out_curved": r"$B_D$ 곡면",
    "out_flat": r"$B_D$ 평면",
}
FACE_KO = {"in_curved": "흡입 곡면", "in_flat": "흡입 평면", "out_curved": "토출 곡면", "out_flat": "토출 평면"}
COND_KO = {"seer_a": "SEER A", "pc2": "제품압력"}
CLASSES = ("off", "recess", "face", "mouth")
FOUR_SIGMA_UM = 4 * 0.53
PX_UM = 17.889  # experiment scale (one pixel), spec 6.4 tie rule


# ---------------------------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------------------------


def _periodic_interp(theta_src_deg, values, theta_dst_deg=THETA_DEG):
    src = np.mod(theta_src_deg, 360.0)
    order = np.argsort(src)
    s = src[order]
    v = np.asarray(values, dtype=float)[order]
    ext_t = np.r_[s - 360.0, s, s + 360.0]
    ext_v = np.r_[v, v, v]
    return np.interp(theta_dst_deg, ext_t, ext_v)


def datum_model(key: str) -> Bush6Model:
    return B.build_model(key, "M1")


def load_case(key: str, cid: str) -> dict | None:
    folder = OUT / key / cid
    if not (folder / "orbit.csv").exists():
        return None
    with open(folder / "orbit.csv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    out: dict[str, object] = {"meta": json.loads((folder / "meta.json").read_text(encoding="utf-8"))}
    for col in rows[0]:
        vals = [r[col] for r in rows]
        try:
            out[col] = np.array([float(v) if v != "" else np.nan for v in vals])
        except ValueError:
            out[col] = np.array(vals)
    out["valid"] = (out["status"] == "ok") if "status" in out else np.ones(len(rows), bool)
    st = np.load(folder / "state.npz")
    out["q"] = st["q"]
    return out


def load_9dof(key: str, model: Bush6Model) -> dict:
    ref = B.reference_9dof(key)
    th = np.degrees(ref["theta_rad"])
    out: dict[str, object] = {"meta": json.loads((OUT / key / "9dof" / "reference_meta.json").read_text(encoding="utf-8"))}
    for face in FACES:
        out[f"N_{face}_n"] = _periodic_interp(th, ref[f"{face}_N_n"])
        out[f"xi_{face}"] = _periodic_interp(th, ref[f"{face}_xi"])
        out[f"hmin_{face}_um"] = _periodic_interp(th, ref[f"{face.split('_')[0]}_{face.split('_')[1]}_separation_m"]) * 1e6
        out[f"asp_{face}_n"] = _periodic_interp(th, ref[f"{face}_asp_n"])
        out[f"class_{face}"] = np.array(
            [B.classify(n, x) for n, x in zip(out[f"N_{face}_n"], out[f"xi_{face}"], strict=True)]
        )
    q = np.empty((720, 7))
    for j, name in enumerate(
        ("in_piece_x_m", "in_piece_y_m", "in_piece_attitude_rad", "out_piece_x_m", "out_piece_y_m", "out_piece_attitude_rad", "rotor_attitude_deviation_rad")
    ):
        q[:, j] = _periodic_interp(th, ref[name])
    ec = np.c_[_periodic_interp(th, ref["eccentricity_x_m"]), _periodic_interp(th, ref["eccentricity_y_m"])]
    q_ref = np.array([model.reference_state(np.radians(t))[0] for t in THETA_DEG])
    out.update(
        q=q,
        ec=ec,
        dx_in_um=(q[:, 0] - q_ref[:, 0]) * 1e6,
        dy_in_um=(q[:, 1] - q_ref[:, 1]) * 1e6,
        phi_in_mrad=q[:, 2] * 1e3,
        dx_out_um=(q[:, 3] - q_ref[:, 3]) * 1e6,
        dy_out_um=(q[:, 4] - q_ref[:, 4]) * 1e6,
        phi_out_mrad=q[:, 5] * 1e3,
        dphi_r_mrad=q[:, 6] * 1e3,
        FBx=_periodic_interp(th, ref["ch_bush_reaction_x_n"]),
        FBy=_periodic_interp(th, ref["ch_bush_reaction_y_n"]),
        MB=_periodic_interp(th, ref["ch_bush_curved_moment_nm"]),
        Fjx=_periodic_interp(th, ref["ch_journal_force_x_n"]),
        Fjy=_periodic_interp(th, ref["ch_journal_force_y_n"]),
        Mgas=_periodic_interp(th, ref["ch_gas_moment_nm"]),
        Nc=_periodic_interp(th, ref["seal_normal_force_n"]),
        valid=np.ones(720, bool),
    )
    lever = model.lever
    oh = []
    for j, t in enumerate(np.radians(THETA_DEG)):
        phi_ref = _reference_attitude(model.geometry, t)[0]
        oh.append((ec[j, 0] + lever * (np.cos(phi_ref + q[j, 6]) - np.cos(phi_ref)),
                   ec[j, 1] + lever * (np.sin(phi_ref + q[j, 6]) - np.sin(phi_ref))))
    oh = np.array(oh) * 1e6
    out["Oh_dx_um"], out["Oh_dy_um"] = oh[:, 0], oh[:, 1]
    return out


# ---------------------------------------------------------------------------------------------
# Gap fields h(s, theta) (7.5)
# ---------------------------------------------------------------------------------------------


def common_grids(model: Bush6Model) -> tuple[np.ndarray, np.ndarray]:
    s_curved = model.radius * np.linspace(-model.half_arc, model.half_arc, 121)  # s_c = R_p beta_mp
    s_flat = np.linspace(-model.flat_half, model.flat_half, 81)  # flat centre, + chamber
    return s_curved, s_flat


def gap_profiles(model: Bush6Model, theta: float, q: np.ndarray, groove, phi_rotor) -> dict:
    s_c, s_f = common_grids(model)
    out = {}
    flat_length = flat_contact_length_m(model.geometry, theta, model.bush)
    dry = max(model.full_flat - flat_length, 0.0)
    for k, (side, name) in enumerate(((1.0, "in"), (-1.0, "out"))):
        x, y, phi_k = q[3 * k : 3 * k + 3]
        ex, ey = x - groove[0], y - groove[1]
        centre = frames.face_centre_angle(side, phi_k)
        beta_mp = s_c / model.radius
        beta = centre + side * beta_mp
        lo, hi = rotor_land_interval(phi_rotor, side)
        lo, hi = max(lo, centre - model.half_arc), min(hi, centre + model.half_arc)
        h = frames.curved_gap(beta, ex, ey, model.curved_gap)
        out[f"{name}_curved"] = np.where((beta >= lo - 1e-12) & (beta <= hi + 1e-12), h, np.nan)
        delta = frames.flat_approach(side, x, model.shift)
        gamma = frames.flat_tilt(side, phi_k)
        hf = frames.flat_gap(s_f, model.flat_gap, delta, gamma, 0.0)  # s_f from the flat centre
        out[f"{name}_flat"] = np.where(s_f >= -model.flat_half + dry - 1e-12, hf, np.nan)
    return out


def gap_field_for(model: Bush6Model, key: str, cid: str, data: dict) -> dict[str, np.ndarray]:
    fields = {face: np.empty((720, 121 if face.endswith("curved") else 81)) for face in FACES}
    replay = B.replay_for(key) if cid == "M2-B" else None
    for j, t in enumerate(np.radians(THETA_DEG)):
        q = data["q"][j]
        phi_ref = _reference_attitude(model.geometry, t)[0]
        pin = frames.crank_pin_position(model.throw, t)
        if cid == "9dof":
            ec = data["ec"][j]
            dphi = q[6]
        elif cid == "M2-B":
            val, _, _ = replay(t)
            ec, dphi = val[:2], val[2]
        else:
            ec, dphi = (0.0, 0.0), (q[6] if cid.startswith("M1") else 0.0)
        phi = phi_ref + dphi
        bore = frames.BodyState(pin[0] + ec[0], pin[1] + ec[1], phi, 0.0, 0.0, 0.0)
        groove = frames.groove_centre(bore, model.lever)[0]
        prof = gap_profiles(model, t, q, groove, phi)
        for face in FACES:
            fields[face][j] = prof[face]
    return fields


# ---------------------------------------------------------------------------------------------
# Metrics (6.1, 6.2)
# ---------------------------------------------------------------------------------------------


def transitions(cls: np.ndarray, valid: np.ndarray) -> list[tuple[float, str, str]]:
    idx = np.where(valid)[0]
    if idx.size < 2:
        return []
    out = []
    seq = cls[idx]
    for a in range(idx.size):
        b = (a + 1) % idx.size
        if seq[b] != seq[a]:
            out.append((float(THETA_DEG[idx[b]]), str(seq[a]), str(seq[b])))
    return out


def _circ(a, b):
    d = abs(a - b) % 360.0
    return min(d, 360.0 - d)


def transition_difference(ref: list, mod: list) -> float:
    """Largest distance from a 9-DOF transition to the nearest same-type model transition."""

    if not ref:
        return 0.0 if not mod else float("inf")
    worst = 0.0
    for t, a, b in ref:
        cand = [_circ(t, t2) for t2, a2, b2 in mod if a2 == a and b2 == b]
        worst = max(worst, min(cand) if cand else float("inf"))
    return worst


def face_metrics(ref: dict, mod: dict, face: str) -> dict:
    valid = mod["valid"] & ref["valid"]
    agree = float(np.mean(ref[f"class_{face}"][valid] == mod[f"class_{face}"][valid])) if valid.any() else float("nan")
    tr_ref = transitions(ref[f"class_{face}"], ref["valid"])
    tr_mod = transitions(mod[f"class_{face}"], mod["valid"])
    dtheta = transition_difference(tr_ref, tr_mod)
    n_ref = float(np.mean(ref[f"N_{face}_n"]))
    n_mod = float(np.nanmean(np.where(mod["valid"], mod[f"N_{face}_n"], np.nan)))
    load_diff = abs(n_mod - n_ref) / max(abs(n_ref), 1e-9)
    return {
        "agreement": agree,
        "transition_diff_deg": dtheta,
        "transitions_9dof": len(tr_ref),
        "transitions_model": len(tr_mod),
        "mean_N_9dof": n_ref,
        "mean_N_model": n_mod,
        "load_diff_rel": load_diff,
    }


def verdict(per_face: dict) -> str:
    agrees = [m["agreement"] for m in per_face.values()]
    dths = [m["transition_diff_deg"] for m in per_face.values()]
    if any(a < 0.70 for a in agrees):
        return "쓸 수 없음"
    if all(a >= 0.90 for a in agrees) and all(d <= 5.0 for d in dths):
        return "쓸 수 있음"
    return "부분적"


def face_verdict(m: dict) -> str:
    if m["agreement"] < 0.70:
        return "쓸 수 없음"
    if m["agreement"] >= 0.90 and m["transition_diff_deg"] <= 5.0:
        return "쓸 수 있음"
    return "부분적"


def tilt_metrics(ref: dict, mod: dict) -> dict:
    out = {}
    valid = mod["valid"]
    for name, col in (("phi_s", "phi_in_mrad"), ("phi_d", "phi_out_mrad")):
        a, b = ref[col][valid], mod[col][valid]
        corr = float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 and b.std() > 0 else float("nan")
        rms = float(np.sqrt(np.mean((a - b) ** 2)))
        rng = float(ref[col].max() - ref[col].min())
        out[name] = {"corr": corr, "rms_mrad": rms, "range_9dof_mrad": rng, "pass": corr >= 0.9 and rms <= 0.2 * rng}
    return out


def pair_difference(a: dict, b: dict) -> dict:
    valid = a["valid"] & b["valid"]
    out = {}
    for face in FACES:
        out[face] = {
            "class_agreement": float(np.mean(a[f"class_{face}"][valid] == b[f"class_{face}"][valid])),
            "mean_N_diff_n": float(np.mean(b[f"N_{face}_n"][valid] - a[f"N_{face}_n"][valid])),
        }
    for col in ("phi_in_mrad", "phi_out_mrad", "dphi_r_mrad", "MB"):
        out[col + "_rms_diff"] = float(np.sqrt(np.mean((a[col][valid] - b[col][valid]) ** 2)))
    return out


# ---------------------------------------------------------------------------------------------
# Experiment (6.4)
# ---------------------------------------------------------------------------------------------

EXP_SOURCES = {
    "flat_plate": ROOT / "results" / "chamfer_profile" / "PC2_60Hz_stable_ws_flat_plate" / "data",
    "kit_outer": ROOT / "field_kit" / "results" / "Pressure condition 2" / "60 Hz 3600 RPM" / "압력 안정" / "ten_cycle_bmp" / "measure_331f_edges_C0.1_sides",
    "kit_inner": ROOT / "field_kit" / "results" / "Pressure condition 2" / "60 Hz 3600 RPM" / "압력 안정" / "ten_cycle_bmp" / "ten_cycles_bmp" / "measure_331f_edges_C0.1_sides",
}
BIN_DEG = np.arange(0.0, 360.0, 5.0)


def load_experiment(source: str, model: Bush6Model) -> dict | None:
    folder = EXP_SOURCES[source]
    if not folder.exists():
        return None
    s_c, s_f = common_grids(model)
    out = {}
    for face in FACES:
        dat = folder / f"film_profile_{face}.dat"
        csvp = folder / f"film_profile_{face}.csv"
        if dat.exists():
            a = np.loadtxt(dat, skiprows=3, encoding="utf-8")
        elif csvp.exists():
            a = np.loadtxt(csvp, delimiter=",", skiprows=1, encoding="utf-8-sig")
        else:
            return None
        frames = np.unique(a[:, 0]).astype(int)
        theta = np.empty(frames.size)
        prof = np.full((frames.size, s_c.size if face.endswith("curved") else s_f.size), np.nan)
        for i, f in enumerate(frames):
            sel = a[a[:, 0] == f]
            theta[i] = sel[0, 1]
            x = sel[:, 2]
            h = sel[:, 3]
            ok = np.isfinite(h)
            if ok.sum() < 2:
                continue
            if face.endswith("curved"):
                xs = model.radius * np.radians(x[ok])  # beta_mp (deg) -> s_c
                grid = s_c
            else:
                w = 0.5 * max(model.full_flat - flat_contact_length_m(model.geometry, np.radians(sel[0, 1]), model.bush), 0.0)
                xs = x[ok] * 1e-3 + w  # pad s (wet-centred) -> flat-centre s_f
                grid = s_f
            o = np.argsort(xs)
            xs, hs = xs[o], h[ok][o]
            inside = (grid >= xs[0]) & (grid <= xs[-1])
            prof[i, inside] = np.interp(grid[inside], xs, hs)
        out[face] = {"theta": theta, "profiles": prof * 1e-6}
    return out


def bin_experiment(exp_face: dict, shift_deg: float = 0.0) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    th = np.mod(exp_face["theta"] + shift_deg, 360.0)
    prof = exp_face["profiles"]
    med = np.full((BIN_DEG.size, prof.shape[1]), np.nan)
    q1 = med.copy()
    q3 = med.copy()
    for b, c in enumerate(BIN_DEG):
        d = np.abs((th - c + 180.0) % 360.0 - 180.0)
        sel = prof[d <= 2.5]
        if sel.shape[0] == 0:
            continue
        with np.errstate(all="ignore"):
            import warnings

            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                med[b] = np.nanmedian(sel, axis=0)
                q1[b] = np.nanpercentile(sel, 25, axis=0)
                q3[b] = np.nanpercentile(sel, 75, axis=0)
    return med, q1, q3


def exp_metrics(h_model: np.ndarray, h_exp: np.ndarray, grid: np.ndarray) -> dict:
    """h_model, h_exp: (bins, grid) in m on the same bins/grid."""

    both = np.isfinite(h_model) & np.isfinite(h_exp)
    if both.sum() < 10:
        return {"E_abs_um": np.nan, "E_var_um": np.nan, "r_min": np.nan, "ds_star_mm": np.nan, "level_c_um": np.nan, "E_abs_leveled_um": np.nan}
    hm = np.where(both, h_model, np.nan) * 1e6
    he = np.where(both, h_exp, np.nan) * 1e6
    e_abs = float(np.sqrt(np.nanmean((hm - he) ** 2)))
    e_var = float(np.sqrt(np.nanmean(((hm - np.nanmedian(hm)) - (he - np.nanmedian(he))) ** 2)))
    c = float(np.nanmean(he - hm))
    e_lev = float(np.sqrt(np.nanmean((hm + c - he) ** 2)))
    rows = np.where(both.any(axis=1))[0]
    hmin_m = np.array([np.nanmin(hm[r]) for r in rows])
    hmin_e = np.array([np.nanmin(he[r]) for r in rows])
    s_m = np.array([grid[np.nanargmin(hm[r])] for r in rows])
    s_e = np.array([grid[np.nanargmin(he[r])] for r in rows])
    r = float(np.corrcoef(hmin_m, hmin_e)[0, 1]) if hmin_m.std() > 0 and hmin_e.std() > 0 else float("nan")
    return {
        "E_abs_um": e_abs,
        "E_var_um": e_var,
        "r_min": r,
        "ds_star_mm": float(np.sqrt(np.mean((s_m - s_e) ** 2)) * 1e3),
        "level_c_um": c,
        "E_abs_leveled_um": e_lev,
    }


def rank_face(metrics: dict[str, dict], key: str = "E_var_um") -> dict:
    order = sorted((m for m in metrics if np.isfinite(metrics[m][key])), key=lambda m: metrics[m][key])
    if len(order) < 2:
        return {"order": order, "first": order[0] if order else None, "tie": False}
    tie = metrics[order[1]][key] - metrics[order[0]][key] < PX_UM
    better_r = max(order[:2], key=lambda m: metrics[m]["r_min"] if np.isfinite(metrics[m]["r_min"]) else -9)
    return {"order": order, "first": order[0], "tie": bool(tie), "higher_r_min_of_top2": better_r}


def experiment_compare(model: Bush6Model, fields: dict[str, dict], source: str = "flat_plate") -> dict | None:
    exp = load_experiment(source, model)
    if exp is None:
        return None
    s_c, s_f = common_grids(model)
    bins_idx = (BIN_DEG / 0.5).astype(int)
    result: dict[str, object] = {"source": str(EXP_SOURCES[source]), "faces": {}}
    rows = []
    for face in FACES:
        grid = s_c if face.endswith("curved") else s_f
        per_shift = {}
        for shift in range(-15, 16):
            med, _, _ = bin_experiment(exp[face], float(shift))
            per_shift[shift] = {m: exp_metrics(fields[m][face][bins_idx], med, grid) for m in MODELS if m in fields}
            for m, met in per_shift[shift].items():
                rows.append({"face": face, "model": m, "shift_deg": shift, **met})
        base = per_shift[0]
        ranks = rank_face(base)
        best_shift = {m: min(range(-15, 16), key=lambda s: per_shift[s][m]["E_var_um"] if np.isfinite(per_shift[s][m]["E_var_um"]) else 1e9) for m in base}
        firsts = {s: rank_face(per_shift[s])["first"] for s in per_shift}
        stable = len(set(firsts.values())) == 1
        lev_rank = rank_face(base, "E_abs_leveled_um")
        result["faces"][face] = {
            "metrics": base,
            "rank": ranks,
            "best_shift_deg": best_shift,
            "first_by_shift": firsts,
            "rank_stable_over_shift": stable,
            "rank_leveled": lev_rank["order"],
            "leveled_same_first": lev_rank["first"] == ranks["first"],
        }
    # overall: mean of per-face rank positions
    pos = {m: [] for m in MODELS if m in fields}
    for face in FACES:
        order = result["faces"][face]["rank"]["order"]
        for m in pos:
            pos[m].append(order.index(m) + 1 if m in order else len(order) + 1)
    result["overall_mean_rank"] = {m: float(np.mean(v)) for m, v in pos.items()}
    result["overall_order"] = sorted(pos, key=lambda m: np.mean(pos[m]))
    result["phase_verdict"] = (
        "위상 불확실성 때문에 결론 보류"
        if not all(result["faces"][f]["rank_stable_over_shift"] for f in FACES)
        else "위상 이동 ±15°에서 면별 1위 유지"
    )
    result["_rows"] = rows
    return result


# ---------------------------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------------------------


def _plt():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.family": ["Arial", "Malgun Gothic"],
            "font.size": 13,
            "axes.labelsize": 14,
            "xtick.labelsize": 12,
            "ytick.labelsize": 12,
            "legend.fontsize": 11,
            "legend.frameon": False,
            "axes.linewidth": 1.1,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "mathtext.fontset": "custom",
            "mathtext.rm": "Times New Roman",
            "mathtext.it": "Times New Roman:italic",
            "mathtext.bf": "Times New Roman:bold",
            "mathtext.fallback": "stix",
            "axes.unicode_minus": False,
            "savefig.dpi": 300,
        }
    )
    return plt


KR = "Malgun Gothic"


def fix_mixed_fonts(fig) -> None:
    """Labels mixing Hangul and $...$ are laid out by mathtext as a whole, with no font
    fallback, so they take the Hangul family (math stays Times New Roman via mathtext.*)."""

    import matplotlib.text

    for t in fig.findobj(matplotlib.text.Text):
        s = t.get_text()
        if "$" in s and any("가" <= ch <= "힣" for ch in s):
            t.set_fontfamily(KR)


def _save(fig, path: Path, columns: dict[str, np.ndarray], title: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fix_mixed_fonts(fig)
    fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
    import matplotlib.pyplot as plt

    plt.close(fig)
    names = list(columns)
    write_dat(path.with_suffix(".dat"), names, [point_zone(path.stem, [np.asarray(columns[n], float) for n in names])], title=title)


def _legend_above(ax, ncol=3):
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.02), ncol=ncol, borderaxespad=0.0,
              handlelength=1.8, columnspacing=0.9, fontsize=10)


def _shade_jets(ax):
    ax.axvspan(0, 90, color="#f3d9c6", alpha=0.45, lw=0, zorder=0)
    ax.axvspan(180, 270, color="#cfe0f2", alpha=0.45, lw=0, zorder=0)


def fig_contact_map(key: str, series: dict) -> None:
    plt = _plt()
    from matplotlib.colors import ListedColormap

    rows = []
    labels = []
    for m in MODELS:
        if m not in series:
            continue
        for face in FACES:
            cls = series[m][f"class_{face}"]
            code = np.array([CLASSES.index(c) if c in CLASSES else -1 for c in cls], float)
            code[~series[m]["valid"]] = np.nan
            rows.append(code)
            labels.append(f"{LABEL[m]}  {FACE_KO[face]}")
    img = np.array(rows)
    fig, ax = plt.subplots(figsize=(8.0, 0.24 * len(rows) + 1.4))
    cmap = ListedColormap(["#e6e6e6", "#4c72b0", "#55a868", "#c44e52"])
    cmap.set_bad("#ffffff")
    ax.imshow(np.ma.masked_invalid(img), aspect="auto", cmap=cmap, vmin=-0.5, vmax=3.5, extent=(0, 360, len(rows), 0), interpolation="nearest")
    ax.set_yticks(np.arange(len(rows)) + 0.5)
    ax.set_yticklabels(labels, fontsize=9)
    for k in range(4, len(rows), 4):
        ax.axhline(k, color="black", lw=1.0)
    ax.set_xlabel(r"$\theta$ (°)")
    ax.set_xticks(range(0, 361, 45))
    from matplotlib.patches import Patch

    ax.legend(handles=[Patch(color=c, label=lab) for c, lab in zip(cmap.colors, ("off", "recess", "face", "mouth"), strict=True)],
              loc="lower left", bbox_to_anchor=(0.0, 1.01, 1.0, 0.1), mode="expand", ncol=4, borderaxespad=0.0)
    cols = {"theta_deg": THETA_DEG}
    for lab, r in zip(labels, rows, strict=True):
        cols[lab.replace(" ", "_")] = r
    _save(fig, FIG / "contact_map" / f"contact_map_{key}.png", cols, f"contact class code (0 off, 1 crank side, 2 face, 3 chamber-side opening) {key}")


def fig_lines(path: Path, series: dict, col: str, ylabel: str, models=STILL_MODELS, shade=False, extra=None, hlines=(), title="", scale=1.0):
    plt = _plt()
    fig, ax = plt.subplots(figsize=(4.8, 3.0))
    if shade:
        _shade_jets(ax)
    cols = {"theta_deg": THETA_DEG}
    for m in models:
        if m not in series:
            continue
        y = np.asarray(series[m][col], float) * scale
        if "valid" in series[m]:
            y = np.where(series[m]["valid"], y, np.nan)
        ax.plot(THETA_DEG, y, label=LABEL[m], **STYLE[m])
        cols[m.replace("-", "_")] = y
    for y0, style, text in hlines:
        ax.axhline(y0, **style)
        if text:
            ax.text(361, y0, text, va="center", ha="left", fontsize=10, color=style.get("color", "k"))
    if extra is not None:
        extra(ax, cols)
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 90))
    ax.set_xlabel(r"$\theta$ (°)")
    ax.set_ylabel(ylabel)
    _legend_above(ax, ncol=3)
    _save(fig, path, cols, title or path.stem)


def make_figures(key: str, series: dict, exp_bins: dict | None, sens: dict, fields: dict) -> None:
    fig_contact_map(key, series)
    # tilt
    fig_lines(FIG / "tilt" / f"phi_s_{key}.png", series, "phi_in_mrad", r"$\varphi_s$ (mrad)", models=("9dof", "M1-A", "M1-B", "M2-B"))
    fig_lines(FIG / "tilt" / f"phi_d_{key}.png", series, "phi_out_mrad", r"$\varphi_d$ (mrad)", models=("9dof", "M1-A", "M1-B", "M2-B"))
    # h_min per face (slides 5-8..5-15): 4 models, shading, 0 and 4 sigma lines (+ experiment)
    for face in FACES:
        def extra(ax, cols, face=face):
            if exp_bins is not None:
                hm = exp_bins[face]
                ax.plot(BIN_DEG, hm, "o", ms=4, color="#444444", label=LABEL["exp"], zorder=5)
                cols_exp = np.interp(THETA_DEG, BIN_DEG, hm, period=360)
                cols["exp_median_interp"] = cols_exp

        fig_lines(
            FIG / "hmin" / f"hmin_{face}_{key}.png", series, f"hmin_{face}_um", r"$h_\mathrm{min}$ ($\mu$m)",
            shade=True, extra=extra,
            hlines=((0.0, {"color": "black", "lw": 0.7}, ""), (FOUR_SIGMA_UM, {"color": "#888888", "lw": 1.0, "ls": "-."}, r"$4\sigma$")),
        )
    # roller
    fig_lines(FIG / "roller" / f"dphi_r_{key}.png", series, "dphi_r_mrad", r"$\delta\varphi_r$ (mrad)", models=("9dof", "M0-A", "M1-A", "M1-B"))
    plt = _plt()
    fig, ax = plt.subplots(figsize=(4.8, 3.0))
    cols = {"theta_deg": THETA_DEG}
    ax.plot(THETA_DEG, series["M1-A"]["Mgas"], color="#ff7f0e", lw=1.6, label=r"$M_\mathrm{gas}$")
    ax.plot(THETA_DEG, series["M1-A"]["Ir_phiddot_ref"], color="#8c564b", lw=1.6, ls="--", label=r"$I_r\ddot\varphi_\mathrm{ref}$")
    cols["Mgas"] = series["M1-A"]["Mgas"]
    cols["Ir_phiddot_ref"] = series["M1-A"]["Ir_phiddot_ref"]
    for m in ("9dof", "M0-A", "M1-A"):
        y = np.where(series[m]["valid"], series[m]["MB"], np.nan)
        ax.plot(THETA_DEG, y, label=rf"$M_B$ {LABEL[m]}", **STYLE[m])
        cols[f"MB_{m.replace('-', '_')}"] = y
    if "MB_req" in series["M0-A"]:
        ax.plot(THETA_DEG, series["M0-A"]["MB_req"], color="#d62728", lw=1.0, label=r"$M_{B,\mathrm{req}}$ M0")
        cols["MB_req_M0"] = series["M0-A"]["MB_req"]
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 90))
    ax.set_xlabel(r"$\theta$ (°)")
    ax.set_ylabel(r"모멘트 (N$\cdot$m)")
    _legend_above(ax, ncol=3)
    _save(fig, FIG / "roller" / f"moments_{key}.png", cols, f"rotor moments {key}")
    # 5-3: M0 required vs actual bush moment
    fig, ax = plt.subplots(figsize=(4.8, 3.0))
    m0 = series["M0-A"]
    y_req = m0["MB_req"]
    y_act = np.where(m0["valid"], m0["MB"], np.nan)
    ax.plot(THETA_DEG, y_req, color="black", lw=1.8, label=r"$M_{B,\mathrm{req}}$")
    ax.plot(THETA_DEG, y_act, color="#d62728", ls=":", lw=2.0, label=r"$M_B$ (M0-A 접촉)")
    ax.fill_between(THETA_DEG, y_act, y_req, color="#d62728", alpha=0.15, lw=0, label="빠진 모멘트")
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 90))
    ax.set_xlabel(r"$\theta$ (°)")
    ax.set_ylabel(r"$M_B$ (N$\cdot$m)")
    _legend_above(ax, ncol=3)
    _save(fig, FIG / "slides" / f"M0_MB_req_{key}.png", {"theta_deg": THETA_DEG, "MB_req": y_req, "MB_M0": y_act}, f"M0 required vs contact bush moment {key}")
    # 5-2: face loads M0-A vs M1-A
    for face in FACES:
        fig_lines(FIG / "slides" / f"load_M0_M1_{face}_{key}.png", series, f"N_{face}_n", rf"$N$ {FACE_TEX[face]} (N)", models=("M0-A", "M1-A"))
    # 5-6: groove centre deviation, film 9-DOF vs G-T 7 DOF statics (GROOVE_ARC_GAS_FIX 8)
    if "M1-A" in series:
        groove_deviation_7v9(key, series)
    # 5-7: M2 moment residual
    if "M2-B" in series and "RM_resid" in series["M2-B"]:
        fig, ax = plt.subplots(figsize=(4.8, 3.0))
        ax.plot(THETA_DEG, series["M2-B"]["RM_resid"], color="#7b3fa0", lw=1.6, ls="-.", label=r"$R_M$ (M2-B)")
        ax.plot(THETA_DEG, series["M2-B"]["Mgas"], color="#ff7f0e", lw=1.2, label=r"$M_\mathrm{gas}$")
        ax.axhline(0, color="black", lw=0.6)
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 90))
        ax.set_xlabel(r"$\theta$ (°)")
        ax.set_ylabel(r"모멘트 (N$\cdot$m)")
        _legend_above(ax, ncol=2)
        _save(fig, FIG / "slides" / f"M2_moment_residual_{key}.png", {"theta_deg": THETA_DEG, "RM_resid": series["M2-B"]["RM_resid"], "Mgas": series["M2-B"]["Mgas"]}, f"M2 rotor moment residual {key}")
    # sensitivity bars
    if sens:
        names = list(sens)
        for metric, ylabel, fname in (
            ("min_agreement", "최소 배치 일치율 (%)", "agreement"),
            ("max_transition_diff_deg", "최대 전환각 차 (°)", "transition"),
        ):
            fig, ax = plt.subplots(figsize=(6.0, 3.0))
            vals = np.array([sens[n][metric] for n in names], float)
            if metric == "min_agreement":
                vals = vals * 100
            shown = np.where(np.isfinite(vals), vals, np.nan)
            ax.bar(range(len(names)), np.nan_to_num(shown, nan=0.0), color=["#2ca02c" if n == "M1-B" else "#999999" for n in names])
            for i, v in enumerate(vals):
                if not np.isfinite(v):
                    ax.text(i, 0, "∞", ha="center", va="bottom", fontsize=10)
            ax.set_xticks(range(len(names)))
            ax.set_xticklabels([SENS_LABEL.get(n, n) for n in names], rotation=60, ha="right", fontsize=10)
            ax.set_ylabel(ylabel)
            if metric == "min_agreement":
                ax.axhline(90, color="black", lw=0.8, ls="--")
                ax.axhline(70, color="black", lw=0.8, ls=":")
            else:
                ax.axhline(5, color="black", lw=0.8, ls="--")
                ax.axhline(15, color="black", lw=0.8, ls=":")
            _save(fig, FIG / "sensitivity" / f"{fname}_{key}.png", {"index": np.arange(len(names)), metric: vals}, f"sensitivity {metric} {key}: " + ", ".join(names))


def groove_deviation_metrics(key: str, series: dict) -> dict:
    """Section 8.3 numbers: |Delta O_h|, trajectory difference, dphi_r, film 9-DOF split."""

    nine, seven = series["9dof"], series["M1-A"]
    d9 = np.c_[nine["Oh_dx_um"], nine["Oh_dy_um"]]
    d7 = np.c_[seven["Oh_dx_um"], seven["Oh_dy_um"]]
    ok = np.isfinite(d7).all(axis=1)
    ec = np.asarray(nine["ec"]) * 1e6
    att = d9 - ec  # l_g [n(phi_ref + dphi_r) - n(phi_ref)]
    r9, r7 = nine["dphi_r_mrad"], seven["dphi_r_mrad"]
    both = ok & np.isfinite(r7)
    return {
        "max_abs_dOh_9dof_um": float(np.max(np.hypot(*d9.T))),
        "max_abs_dOh_7dof_um": float(np.nanmax(np.hypot(*d7[ok].T))),
        "traj_diff_rms_um": float(np.sqrt(np.mean(np.sum((d9[ok] - d7[ok]) ** 2, axis=1)))),
        "dphi_r_max_mrad_9dof": float(np.max(np.abs(r9))),
        "dphi_r_rms_mrad_9dof": float(np.sqrt(np.mean(r9**2))),
        "dphi_r_max_mrad_7dof": float(np.nanmax(np.abs(r7))),
        "dphi_r_rms_mrad_7dof": float(np.sqrt(np.nanmean(r7**2))),
        "dphi_r_corr": float(np.corrcoef(r9[both], r7[both])[0, 1]),
        "ec_max_um_9dof": float(np.max(np.hypot(*ec.T))),
        "ec_rms_um_9dof": float(np.sqrt(np.mean(np.sum(ec**2, axis=1)))),
        "attitude_max_um_9dof": float(np.max(np.hypot(*att.T))),
        "attitude_rms_um_9dof": float(np.sqrt(np.mean(np.sum(att**2, axis=1)))),
    }


def groove_deviation_7v9(key: str, series: dict) -> dict:
    """Groove-centre deviation trajectory, two models, equal axes (spec 8.2), + components."""

    plt = _plt()
    nine, seven = series["9dof"], series["M1-A"]
    curves = (("9dof", "유막 9 자유도"), ("M1-A", "G-T 7 자유도 (정역학)"))
    allv = np.concatenate([np.abs(series[m][c]) for m, _ in curves for c in ("Oh_dx_um", "Oh_dy_um")])
    lim = 1.15 * float(np.nanmax(allv))
    fig, ax = plt.subplots(figsize=(3.0, 2.3))
    cols = {"theta_deg": THETA_DEG}
    marks = {0: "o", 90: "s", 180: "^", 270: "D"}
    for m, label in curves:
        x, y = series[m]["Oh_dx_um"], series[m]["Oh_dy_um"]
        st = {"color": STYLE[m]["color"], "ls": STYLE[m]["ls"], "lw": 1.6 if m == "9dof" else 1.5}
        ax.plot(x, y, label=label, **st)
        for deg, mk in marks.items():
            j = int(round(deg / 0.5)) % 720
            ax.plot(x[j], y[j], mk, ms=4.5, color=st["color"], mfc="white" if m == "M1-A" else st["color"], zorder=5)
        cols[f"{m.replace('-', '_')}_dx_um"] = x
        cols[f"{m.replace('-', '_')}_dy_um"] = y
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.axhline(0, color="#bbbbbb", lw=0.5, zorder=0)
    ax.axvline(0, color="#bbbbbb", lw=0.5, zorder=0)
    ax.set_xlabel(r"$\Delta x$ ($\mu$m)", fontsize=12)
    ax.set_ylabel(r"$\Delta y$ ($\mu$m)", fontsize=12)
    ax.tick_params(labelsize=10)
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=9, borderaxespad=0.0, handlelength=1.8)
    ax.text(1.04, 0.30, "○ 0°  □ 90°\n△ 180°  ◇ 270°", transform=ax.transAxes, fontsize=8, va="top", fontfamily=KR)
    _save(fig, FIG / "slides" / f"groove_deviation_7v9_{key}.png", cols, f"groove centre deviation O_h - O_h,ref, film 9-DOF vs G-T 7 statics, {key}")
    # components vs theta (report only): 9-DOF split into e_c and attitude parts, G-T 7
    ec = np.asarray(nine["ec"]) * 1e6
    att = np.c_[nine["Oh_dx_um"], nine["Oh_dy_um"]] - ec
    for comp, idx in (("x", 0), ("y", 1)):
        fig, ax = plt.subplots(figsize=(4.8, 3.0))
        ax.plot(THETA_DEG, nine[f"Oh_d{comp}_um"], color="black", lw=1.8, label="유막 9 자유도 (합)")
        ax.plot(THETA_DEG, ec[:, idx], color="#7f7f7f", lw=1.2, label=r"유막 9: $e_c$ 성분")
        ax.plot(THETA_DEG, att[:, idx], color="#e377c2", lw=1.2, ls="-.", label="유막 9: 자세 성분")
        ax.plot(THETA_DEG, seven[f"Oh_d{comp}_um"], color=STYLE["M1-A"]["color"], ls="--", lw=1.6, label="G-T 7 자유도 (정역학)")
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 90))
        ax.set_xlabel(r"$	heta$ (°)")
        ax.set_ylabel(rf"$\Delta {comp}$ of $O_h$ ($\mu$m)")
        _legend_above(ax, ncol=2)
        _save(fig, FIG / "roller" / f"groove_deviation_components_{comp}_{key}.png",
              {"theta_deg": THETA_DEG, "nine": nine[f"Oh_d{comp}_um"], "nine_ec": ec[:, idx], "nine_attitude": att[:, idx], "gt7_static": seven[f"Oh_d{comp}_um"]},
              f"groove centre deviation {comp} components {key}")
    return groove_deviation_metrics(key, series)


# ---------------------------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------------------------


def main(argv: list[str]) -> int:
    preflight.guard_results([OUT], label="bush6_compare", argv=argv)
    parser = argparse.ArgumentParser()
    parser.add_argument("--no-figs", action="store_true")
    args = parser.parse_args(argv)
    summary: dict[str, object] = {}
    compare_rows = []
    for key in B.CONDITION_KEYS:
        model = datum_model(key)
        series = {"9dof": load_9dof(key, model)}
        for cid in MODELS[1:]:
            d = load_case(key, cid)
            if d is not None:
                series[cid] = d
        cond: dict[str, object] = {"verdicts": {}, "faces": {}, "tilt": {}, "runtime_s": {}, "meta": {}}
        for cid in series:
            if cid == "9dof":
                continue
            per_face = {face: face_metrics(series["9dof"], series[cid], face) for face in FACES}
            cond["faces"][cid] = per_face
            cond["verdicts"][cid] = {"overall": verdict(per_face), **{f: face_verdict(m) for f, m in per_face.items()}}
            cond["tilt"][cid] = tilt_metrics(series["9dof"], series[cid])
            meta = series[cid]["meta"]
            cond["runtime_s"][cid] = meta.get("wall_s")
            cond["meta"][cid] = {k: meta.get(k) for k in ("floating_fraction", "status_counts", "pass_difference", "periodic", "revolutions", "period_pos_diff_um", "period_ang_diff_mrad", "capped_frames", "events", "rotor_residual_max_nm")}
            for face, m in per_face.items():
                compare_rows.append({"condition": key, "model": cid, "face": face, **m})
        # three effects (6.2)
        effects = {}
        for name, a, b in (("roller_moment_path(M0-M1)", "M0-A", "M1-A"), ("roller_simplification(M1-M2)", "M1-B", "M2-B"), ("film_removal(M2-9dof)", "M2-B", "9dof")):
            if a in series and b in series:
                effects[name] = pair_difference(series[a], series[b])
        cond["effects"] = effects
        # sensitivity
        sens = {}
        base = cond["verdicts"].get("M1-B", {}).get("overall")
        for cid in ["M1-B"] + list(B.SENSITIVITY):
            d = series.get(cid) or load_case(key, cid)
            if d is None:
                continue
            pf = {face: face_metrics(series["9dof"], d, face) for face in FACES}
            sens[cid] = {
                "overall": verdict(pf),
                "flips_verdict": verdict(pf) != base,
                "min_agreement": min(m["agreement"] for m in pf.values()),
                "max_transition_diff_deg": max(m["transition_diff_deg"] for m in pf.values()),
                "per_face": {f: face_verdict(m) for f, m in pf.items()},
                "runtime_s": d["meta"].get("wall_s"),
                "periodic": d["meta"].get("periodic"),
            }
        cond["sensitivity"] = sens
        # gap fields
        fields = {}
        for cid in series:
            fields[cid] = gap_field_for(model, key, cid, series[cid])
        s_c, s_f = common_grids(model)
        np.savez(
            OUT / key / "gap_field.npz",
            theta_deg=THETA_DEG,
            s_curved_mm=s_c * 1e3,
            s_flat_mm=s_f * 1e3,
            **{f"{cid.replace('-', '_')}__{face}": fields[cid][face] for cid in fields for face in FACES},
        )
        exp_bins = None
        if key == "pc2":
            exp = experiment_compare(model, fields, "flat_plate")
            if exp is not None:
                rows = exp.pop("_rows")
                with open(OUT / key / "exp_compare.csv", "w", newline="", encoding="utf-8") as fh:
                    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
                    w.writeheader()
                    w.writerows(rows)
                others = {}
                for src in ("kit_outer", "kit_inner"):
                    alt = experiment_compare(model, fields, src)
                    if alt is not None:
                        alt.pop("_rows")
                        others[src] = {
                            "source": alt["source"],
                            "first_per_face": {f: alt["faces"][f]["rank"]["first"] for f in FACES},
                            "overall_order": alt["overall_order"],
                        }
                exp["other_sources"] = others
                (OUT / key / "exp_rank.json").write_text(json.dumps(exp, indent=1, default=float), encoding="utf-8")
                cond["experiment"] = {
                    "source": exp["source"],
                    "first_per_face": {f: exp["faces"][f]["rank"] for f in FACES},
                    "overall_order": exp["overall_order"],
                    "phase_verdict": exp["phase_verdict"],
                    "other_sources": others,
                }
                ef = load_experiment("flat_plate", model)
                exp_bins = {}
                for face in FACES:
                    med, _, _ = bin_experiment(ef[face])
                    with np.errstate(all="ignore"):
                        exp_bins[face] = np.array([np.nanmin(r) * 1e6 if np.isfinite(r).any() else np.nan for r in med])
        if "M1-A" in series:
            cond["groove_deviation"] = groove_deviation_metrics(key, series)
        summary[key] = cond
        if not args.no_figs:
            make_figures(key, series, exp_bins, sens, fields)
    with open(OUT / "compare_9dof.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(compare_rows[0].keys()))
        w.writeheader()
        w.writerows(compare_rows)
    val = OUT / "validation.json"
    summary["validation"] = json.loads(val.read_text(encoding="utf-8")) if val.exists() else None
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, default=float, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: v["verdicts"] for k, v in summary.items() if isinstance(v, dict) and "verdicts" in v}, indent=1, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
