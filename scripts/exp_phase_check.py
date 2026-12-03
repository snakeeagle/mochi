"""(2026-11-24, phase anchored on TDC and BDC) Check the nominal crank angle of the PC2 records against the groove-centre height in the images.

The groove centre moves along the vane only: y(theta) = e cos(theta) + sqrt(l_g^2 - e^2 sin^2(theta)).
The measured height (tracker pose, wmap runs) gives phase, speed and TDC/BDC periods without the
9-DOF model. Constant speed over the record is assumed; the ripple inside a revolution is not corrected.
Part 2 repeats the PC2 60 Hz model comparison (bush6_compare metrics) with the corrected angle.
Reads results only; writes results/exp_phase_check/.  Run: PYTHONPATH="src;.;scripts;field_kit/lib"
"""
from __future__ import annotations
import csv, glob, warnings
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import least_squares
from bench.truth import groove_centre_mm
from mochi.common import frames, inputs
import bush6_compare as C

warnings.simplefilter("ignore")
OUT = Path("results/exp_phase_check"); CH = "results/chamfer_profile/"
_ROTARY = inputs.current().geometry.rotary
E_MM, LG_MM, FPS = _ROTARY.eccentricity_mm, _ROTARY.cutout_offset_mm, 2000.0


def height(t):
    return frames.groove_height_on_vane(E_MM, LG_MM, t)


def groove_y(folder):
    with open(folder + "/dof_9.csv", encoding="utf-8-sig") as f:
        a = np.array([[float(x) for x in r] for r in list(csv.reader(f))[1:]])
    th = np.radians(a[:, 1]); q = a[:, 2:] * 1e-6          # um -> m, urad -> rad
    q[:, [0, 1, 3, 4, 6, 7]] *= 1e3                        # m -> mm
    return np.array([groove_centre_mm(float(t), d) for t, d in zip(th, q)])[:, 1], np.degrees(np.median(np.diff(np.unwrap(th))))


def fit(y, nom):
    k = np.arange(len(y)); best = (9.0, 0.0, 0.0)
    for a in np.arange(-180, 180, 10):
        for st in np.arange(0.96, 1.0401, 0.001) * nom:
            x = np.c_[height(np.radians(a + st * k)), np.ones(len(y))]
            c = np.linalg.lstsq(x, y, rcond=None)[0]
            r = float(np.sqrt(np.mean((x @ c - y) ** 2)))
            if c[0] > 0 and r < best[0]:
                best = (r, a, st)
    r = least_squares(lambda p: p[2] * height(np.radians(p[0] + p[1] * k)) + p[3] - y, [best[1], best[2], 1, 0])
    per, anc = [], []
    for s in (1, -1):
        v, q = s * y, []
        for j in range(3, len(y) - 3):
            if v[j] == v[j - 3 : j + 4].max():
                c = np.polyfit(np.arange(-3, 4), v[j - 3 : j + 4], 2); q.append(j - c[1] / 2 / c[0])
        per.append(np.polyfit(range(len(q)), q, 1)[0]); anc.append(q)
    # phase anchored on the image: TDC = 0, BDC = 180 of each revolution, PCHIP between them
    td, bd = anc; n0 = [0, 0]; pts = [(f, 360.0 * i) for i, f in enumerate(td)]
    i0 = int(np.searchsorted(bd, td[0]))            # first BDC after the first TDC
    pts += [(f, 360.0 * (i - i0) + 180.0) for i, f in enumerate(bd)]
    pts.sort(); fa, ta = np.array(pts).T
    i = PchipInterpolator(fa, ta, extrapolate=False)(k)
    lo, hi = k < fa[0], k > fa[-1]; w = 360.0 / per[0]
    i[lo] = ta[0] + w * (k[lo] - fa[0]); i[hi] = ta[-1] + w * (k[hi] - fa[-1])
    th0 = -360.0 * (td[0] / per[0] - round(td[0] / per[0]))
    phase_img = i + 0.0
    return r.x, per, phase_img, th0, float(((bd[i0] - td[0]) % per[0]) / per[0]), float(np.sqrt(np.mean(r.fun**2)) * 1e3)


rows, phase = [], {}
for tag in ("60", "45"):
    y, nom = groove_y(glob.glob(CH + f"pc2_{tag}Hz_stable/wmap/measure*_2")[0])
    p, per, pimg, th0, frac, rms = fit(y, nom); n = len(y); phase[tag] = p; phase[tag + "img"] = pimg
    rows.append([int(tag), n, nom, p[1], p[1] * FPS / 6, 60 * FPS / per[0], 60 * FPS / per[1], p[0], p[0] + (p[1] - nom) * (n - 1), rms, th0, th0 + (360.0 / per[0] - nom) * (n - 1), frac])
cols = "hz frames nominal_step_deg fit_step_deg rpm_fit rpm_tdc rpm_bdc phase_error_first_deg phase_error_last_deg fit_rms_um frame0_tdc_deg lastframe_tdc_error_deg tdc_to_bdc_fraction".split()


def dump(name, cols, rows):
    with open(OUT / f"{name}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(cols); w.writerows(rows)
    with open(OUT / f"{name}.dat", "w", encoding="utf-8") as f:
        f.write(f'TITLE = "{name}"\nVARIABLES = ' + " ".join(f'"{c}"' for c in cols) + f"\nZONE I={len(rows)}\n")
        f.writelines(" ".join(str(x).replace(" ", "_") for x in r) + "\n" for r in rows)


dump("phase", cols, rows)
model = C.datum_model("pc2"); exp = C.load_experiment("flat_plate", model)
z = np.load("results/bush6_contact/pc2/gap_field.npz"); sc, sf = C.common_grids(model); idx = (C.BIN_DEG / 0.5).astype(int)
out, hm_rows = [], []
for i, face in enumerate(C.FACES):
    grid = sc if face.endswith("curved") else sf; n = len(exp[face]["theta"]); prof = exp[face]["profiles"]
    for j, th in enumerate((exp[face]["theta"], phase["60"][0] + phase["60"][1] * np.arange(n), phase["60img"])):
        med, _, _ = C.bin_experiment(dict(theta=th, profiles=prof)); hm = np.nanmin(prof, axis=1) * 1e6
        b = (np.mod(th, 360) // 10).astype(int); g = [hm[b == k] for k in range(36) if (b == k).sum() > 3]
        sct = float(np.median([1.4826 * np.nanmedian(abs(q - np.nanmedian(q))) for q in g]))
        for mm in C.MODELS:
            e = C.exp_metrics(z[mm.replace("-", "_") + "__" + face][idx], med, grid)
            out.append([face, ("nominal", "uniform_fit", "tdc_bdc")[j], mm, e["E_var_um"], e["r_min"], sct, float(np.ptp([np.nanmedian(q) for q in g]))])
        if j == 2: hm_rows += [[i, k, float(th[k] % 360), float(hm[k])] for k in range(n)]
dump("model_compare", "face phase model E_var_um r_min scatter_um meas_pp_um".split(), out)
dump("hmin_corrected", "face_index frame theta_deg hmin_um".split(), hm_rows)
for r in rows: print(dict(zip(cols, np.round(r, 3))))
for r in out: print(*[x if isinstance(x, str) else round(x, 2) for x in r])
