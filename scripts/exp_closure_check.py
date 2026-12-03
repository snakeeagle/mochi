"""Model-free check of the rig edge error: the x closure through the bush centres (PC2 60 and 45 Hz).

Along x: vane | flat gap | bush | curved gap (beta = 0) | groove, on both sides. The four gaps add up to
2 R_g - b_v - t_s - t_d whatever the pose of the bushes and of the groove (to second order in the tilts and
in y / R), so the measured sum must be constant over the crank angle and equal to the part sizes.
Design 16.001 - 7.998 - 2 * 3.980 mm. Deviation = sum of the edge errors. Writes results/exp_phase_check/closure.*
Run: PYTHONPATH="src;.;scripts;field_kit/lib" python scripts/exp_closure_check.py
"""
import csv, warnings
from pathlib import Path
import numpy as np
import bush6_compare as C
warnings.simplefilter("ignore")
OUT = Path("results/exp_phase_check")
m = C.datum_model("pc2"); sc, sf = C.common_grids(m)
design = (16.001 - 7.998 - 2 * 3.980) * 1e3
rows = []
for tag in ("60", "45"):
    C.EXP_SOURCES[tag] = Path(f"results/chamfer_profile/PC2_{tag}Hz_stable_ws_flat_plate/data")
    e = C.load_experiment(tag, m)
    g = {}
    for f in C.FACES:
        grid, half = (sc, 0.4e-3) if f.endswith("curved") else (sf, 0.4e-3)
        g[f] = np.nanmedian(np.where(np.abs(grid) <= half, 1, np.nan)[None, :] * e[f]["profiles"], axis=1) * 1e6
    n = len(g["in_curved"]); th = e["in_curved"]["theta"]; tot = sum(g.values())
    s_in = g["in_curved"] + g["in_flat"]; s_out = g["out_curved"] + g["out_flat"]
    period = 32.985 if tag == "60" else 43.995; ph = ((np.arange(n) / period * 360 + (19.7 if tag == "60" else -0.4)) % 360)
    b = (ph // 20).astype(int); med = np.array([np.nanmedian(tot[b == k]) for k in range(18)])
    sct = np.nanmedian([1.4826 * np.nanmedian(abs(tot[b == k] - np.nanmedian(tot[b == k]))) for k in range(18)])
    print(tag, "design %.0f um, measured total median %.0f (p10 %.0f, p90 %.0f), valid %d/%d" % (design, np.nanmedian(tot), *np.nanpercentile(tot, [10, 90]), np.isfinite(tot).sum(), n))
    print("  per part median", {f: round(float(np.nanmedian(g[f])), 1) for f in g}, "side sums in/out", round(float(np.nanmedian(s_in)), 1), round(float(np.nanmedian(s_out)), 1))
    print("  over crank angle (20 deg bins) p-p %.0f, SD %.0f, frame scatter %.1f" % (np.nanmax(med) - np.nanmin(med), np.nanstd(med), sct), np.round(med).tolist())
    rows += [[int(tag), k, float(ph[k])] + [float(g[f][k]) for f in C.FACES] + [float(tot[k]), design] for k in range(n)]
cols = ["hz", "frame", "theta_deg"] + [f"h0_{f}_um" for f in C.FACES] + ["total_um", "design_um"]
with open(OUT / "closure.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(cols); w.writerows(rows)
with open(OUT / "closure.dat", "w", encoding="utf-8") as f:
    f.write('TITLE = "x closure"\nVARIABLES = ' + " ".join(f'"{c}"' for c in cols) + f"\nZONE I={len(rows)}\n")
    f.writelines(" ".join(f"{x:.6g}" for x in r) + "\n" for r in rows)
