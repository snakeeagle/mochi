"""pc2 M1-A: contact nodes 121/81 vs 242/162, each against the 9-DOF reference (242/162 film grid)."""
import json
import sys

import numpy as np

sys.path.insert(0, r"C:\Users\user\Desktop\mochi_R22\scripts")
import bush6_compare as C  # noqa: E402

KEY = "pc2"
FACES = ("in_curved", "in_flat", "out_curved", "out_flat")
model = C.datum_model(KEY)
ref = C.load_9dof(KEY, model)
out = {}
cases = {"121/81": C.load_case(KEY, "M1-A"), "242/162": C.load_case(KEY, "M1-A_grid242")}
for lab, d in cases.items():
    r = {"valid": int(d["valid"].sum())}
    r["dphi_r_max_mrad"] = float(np.nanmax(np.abs(d["dphi_r_mrad"])))
    r["dphi_r_rms_mrad"] = float(np.sqrt(np.nanmean(d["dphi_r_mrad"] ** 2)))
    r["MB_max_abs_nm"] = float(np.nanmax(np.abs(d["MB"])))
    for f in FACES:
        m = C.face_metrics(ref, d, f)
        h = d[f"hmin_{f}_um"]
        r[f] = {"agreement": m["agreement"], "transition_diff_deg": m["transition_diff_deg"],
                "mean_N": m["mean_N_model"], "mean_N_9dof": m["mean_N_9dof"],
                "hmin_min": float(np.nanmin(h)), "hmin_median": float(np.nanmedian(h)),
                "hmin_max": float(np.nanmax(h))}
    r["verdict"] = C.verdict({f: r[f] for f in FACES})
    out[lab] = r
a, b = cases["121/81"], cases["242/162"]
out["grid_diff"] = {
    "dphi_r_max_abs_diff_mrad": float(np.nanmax(np.abs(a["dphi_r_mrad"] - b["dphi_r_mrad"]))),
    **{f"class_same_{f}": float(np.mean(a[f"class_{f}"] == b[f"class_{f}"])) for f in FACES},
    **{f"hmin_max_abs_diff_{f}_um": float(np.nanmax(np.abs(a[f"hmin_{f}_um"] - b[f"hmin_{f}_um"]))) for f in FACES},
    **{f"N_rel_rms_diff_{f}": float(np.sqrt(np.nanmean((a[f"N_{f}_n"] - b[f"N_{f}_n"]) ** 2))
                                    / max(np.nanmean(np.abs(a[f"N_{f}_n"])), 1e-9)) for f in FACES},
}
print(json.dumps(out, indent=1, ensure_ascii=False, default=float))
