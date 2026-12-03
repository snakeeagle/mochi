"""Before/after the groove-arc gas fix: model results side by side (docs/GROOVE_ARC_GAS_FIX.md 4.4).

    PYTHONPATH=src python scripts/groove_gas_compare.py

Before = ``results/bush6_contact/_archive_pre_groove_fix`` (pre-fix code: groove arc at chamber
gas, steel-steel E' 115 GPa, contact-model N_c = m_r omega^2 e). After = ``results/bush6_contact``
(groove fix + per-pair E' + N_c = 0). The two later changes are separated by their own runs
(``results/mass_cm_update/compare_moduli.csv``, the ``M1-A_Nc_upper`` case).
Writes results/groove_gas_fix/compare.csv and digest.json (the numbers the report quotes).
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

NEW = ROOT / "results" / "bush6_contact"
OLD = NEW / "_archive_pre_groove_fix"
OUT = ROOT / "results" / "groove_gas_fix"
KEYS = ("seer_a", "pc2")
FACES = ("in_curved", "in_flat", "out_curved", "out_flat")
MODELS = ("M0-A", "M1-A", "M1-B", "M2-B")


def orbit(base: Path, key: str, cid: str) -> dict | None:
    p = base / key / cid / "orbit.csv"
    if not p.exists():
        return None
    rows = list(csv.DictReader(open(p, encoding="utf-8")))
    out = {}
    for c in rows[0]:
        try:
            out[c] = np.array([float(r[c]) if r[c] != "" else np.nan for r in rows])
        except ValueError:
            out[c] = np.array([r[c] for r in rows])
    return out


def ref9(base: Path, key: str) -> dict:
    z = np.load(base / key / "9dof" / "reference.npz")
    d = {k: z[k] for k in z.files}
    return d


def sign_runs(theta, values):
    """Crank-angle runs (deg) where sign(values) is + / -."""

    s = np.sign(values)
    runs, start = [], 0
    for i in range(1, len(s) + 1):
        if i == len(s) or s[i] != s[start]:
            runs.append((float(theta[start]), float(theta[i - 1]), "+" if s[start] > 0 else "-"))
            start = i
    return runs


def main() -> int:
    rows, digest = [], {}

    def add(key, model, qty, before, after):
        rows.append({"condition": key, "model": model, "quantity": qty, "before": before, "after": after,
                     "change": (after - before) if isinstance(after, float) and isinstance(before, float) else ""})

    for key in KEYS:
        dg = digest.setdefault(key, {})
        # ---- 9-DOF ----
        r_old, r_new = ref9(OLD, key), ref9(NEW, key)
        th = np.degrees(r_new["theta_rad"])
        for name, f in (
            ("dphi_r_max_mrad", lambda r: float(np.max(np.abs(r["rotor_attitude_deviation_rad"])) * 1e3)),
            ("dphi_r_rms_mrad", lambda r: float(np.sqrt(np.mean(r["rotor_attitude_deviation_rad"] ** 2)) * 1e3)),
            ("Nc_mean_n", lambda r: float(np.mean(r["seal_normal_force_n"]))),
            ("Nc_max_n", lambda r: float(np.max(r["seal_normal_force_n"]))),
            ("eps_j_max", lambda r: float(np.max(np.hypot(r["eccentricity_x_m"], r["eccentricity_y_m"])) / 11.0e-6)),
            ("Fj_max_n", lambda r: float(np.max(np.hypot(r["ch_journal_force_x_n"], r["ch_journal_force_y_n"])))),
            ("Fj_mean_n", lambda r: float(np.mean(np.hypot(r["ch_journal_force_x_n"], r["ch_journal_force_y_n"])))),
            ("Mgas_max_nm", lambda r: float(np.max(r["ch_gas_moment_nm"]))),
            ("MB_max_abs_nm", lambda r: float(np.max(np.abs(r["ch_bush_curved_moment_nm"])))),
        ):
            add(key, "9dof", name, f(r_old), f(r_new))
            dg.setdefault("9dof", {})[name] = (f(r_old), f(r_new))
        for face in FACES:
            a = r_old[f"{face}_separation_m"]
            b = r_new[f"{face}_separation_m"]
            for stat, fn in (("min", np.min), ("median", np.median), ("max", np.max)):
                add(key, "9dof", f"hmin_{face}_{stat}_um", float(fn(a)) * 1e6, float(fn(b)) * 1e6)
                dg["9dof"][f"hmin_{face}_{stat}_um"] = (float(fn(a)) * 1e6, float(fn(b)) * 1e6)
        # ---- contact models ----
        for cid in MODELS + ("M1-A_Nc_upper",):
            o, n = orbit(OLD, key, cid), orbit(NEW, key, cid)
            if n is None:
                continue
            o = o if o is not None else {}
            mdg = dg.setdefault(cid, {})
            for col, stat in (("dphi_r_mrad", "max_abs"), ("dphi_r_mrad", "rms"), ("MB_req", "max_abs"),
                              ("Mgas", "max"), ("Nc", "max"), ("Mseal", "max_abs")):
                if col not in n:
                    continue

                def f(d, col=col, stat=stat):
                    if col not in d:
                        return float("nan")
                    v = d[col]
                    return float({"max_abs": np.nanmax(np.abs(v)), "rms": np.sqrt(np.nanmean(v**2)),
                                  "max": np.nanmax(v)}[stat])

                add(key, cid, f"{col}_{stat}", f(o), f(n))
                mdg[f"{col}_{stat}"] = (f(o), f(n))
            for face in FACES:
                c = f"hmin_{face}_um"
                for stat, fn in (("min", np.nanmin), ("median", np.nanmedian), ("max", np.nanmax)):
                    vo = float(fn(o[c])) if c in o else float("nan")
                    vn = float(fn(n[c]))
                    add(key, cid, f"hmin_{face}_{stat}_um", vo, vn)
                    mdg[f"hmin_{face}_{stat}_um"] = (vo, vn)
            if cid == "M0-A" and "MB_req" in n:
                thn = n["theta_deg"]
                mdg["MB_req_sign_runs"] = {"before": sign_runs(thn, o["MB_req"]) if "MB_req" in o else None,
                                           "after": sign_runs(thn, n["MB_req"])}
                if "MB_req" in o:
                    diff = np.sign(o["MB_req"]) != np.sign(n["MB_req"])
                    mdg["MB_req_sign_changed_deg"] = sign_runs(thn, np.where(diff, 1.0, -1.0))
        # ---- agreement, verdicts, experiment ----
        so = json.load(open(OLD / "summary.json", encoding="utf-8"))[key]
        sn = json.load(open(NEW / "summary.json", encoding="utf-8"))[key]
        for cid in MODELS:
            if cid not in sn["verdicts"]:
                continue
            dg.setdefault("verdict", {})[cid] = (so["verdicts"].get(cid, {}), sn["verdicts"][cid])
            for face in FACES:
                ao = so["faces"].get(cid, {}).get(face, {})
                an = sn["faces"][cid][face]
                add(key, cid, f"agreement_{face}", float(ao.get("agreement", np.nan)), float(an["agreement"]))
                add(key, cid, f"transition_diff_{face}_deg", float(ao.get("transition_diff_deg", np.nan)),
                    float(an["transition_diff_deg"]))
                dg.setdefault("agreement", {}).setdefault(cid, {})[face] = (ao.get("agreement"), an["agreement"],
                                                                            ao.get("transition_diff_deg"), an["transition_diff_deg"])
        # seal normal upper bound (GROOVE_ARC_GAS_FIX 2.4): verdict and differences against M1-A
        import bush6_compare as BC

        up, base = BC.load_case(key, "M1-A_Nc_upper"), BC.load_case(key, "M1-A")
        if up is not None and base is not None:
            ref = BC.load_9dof(key, BC.datum_model(key))
            pf_up = {f: BC.face_metrics(ref, up, f) for f in FACES}
            pf_b = {f: BC.face_metrics(ref, base, f) for f in FACES}
            dg["Nc_upper"] = {
                "verdict": BC.verdict(pf_up),
                "verdict_M1-A": BC.verdict(pf_b),
                "Nc_n": float(np.nanmax(up["Nc"])),
                "Mseal_max_abs_nm": float(np.nanmax(np.abs(up["Mseal"]))),
                "dphi_r_max_diff_mrad": float(np.nanmax(np.abs(up["dphi_r_mrad"])) - np.nanmax(np.abs(base["dphi_r_mrad"]))),
                "dphi_r_rms_diff_mrad": float(np.sqrt(np.nanmean(up["dphi_r_mrad"] ** 2)) - np.sqrt(np.nanmean(base["dphi_r_mrad"] ** 2))),
                **{f"hmin_min_diff_{f}_um": float(np.nanmin(up[f"hmin_{f}_um"]) - np.nanmin(base[f"hmin_{f}_um"])) for f in FACES},
                **{f"agreement_diff_{f}": pf_up[f]["agreement"] - pf_b[f]["agreement"] for f in FACES},
            }
        dg["sensitivity_flips"] = {c: v["flips_verdict"] for c, v in sn.get("sensitivity", {}).items()}
        dg["sensitivity_min_agreement"] = {c: v["min_agreement"] for c, v in sn.get("sensitivity", {}).items()}
        dg["groove_deviation"] = sn.get("groove_deviation")
        if key == "pc2":
            eo = json.load(open(OLD / key / "exp_rank.json", encoding="utf-8"))
            en = json.load(open(NEW / key / "exp_rank.json", encoding="utf-8"))
            dg["experiment"] = {
                "overall_order": (eo["overall_order"], en["overall_order"]),
                "first": {f: (eo["faces"][f]["rank"], en["faces"][f]["rank"]) for f in FACES},
                "E_var": {f: {m: (eo["faces"][f]["metrics"][m]["E_var_um"], en["faces"][f]["metrics"][m]["E_var_um"])
                              for m in en["faces"][f]["metrics"]} for f in FACES},
                "r_min": {f: {m: en["faces"][f]["metrics"][m]["r_min"] for m in en["faces"][f]["metrics"]} for f in FACES},
                "phase_verdict": (eo["phase_verdict"], en["phase_verdict"]),
            }
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "compare.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    (OUT / "digest.json").write_text(json.dumps(digest, indent=1, ensure_ascii=False, default=float), encoding="utf-8")
    print("wrote", OUT / "compare.csv", len(rows), "rows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
