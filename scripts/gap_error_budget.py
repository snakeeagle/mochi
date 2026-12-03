"""Rig clearance measurement: error sources, their size, and how they vary over one crank cycle.

Three records, same chain (kit tracking with the microscope chamfer widths -> this record's visible
bush contour + flat-datum w(s) -> roller groove map w(beta) -> part widths corrected on the bush
centre line, `ws_closure_partition.py`):
    RIG_CASE=45      PC2 45 Hz (2700 rpm), 2000 fps, 1/50000 s
    RIG_CASE=60      PC2 60 Hz (3600 rpm), 2000 fps, 1/50000 s
    RIG_CASE=seer60  SEER A 60 Hz (3600 rpm), 2500 fps, 1/12500 s

    RIG_CASE=<case> python scripts/gap_error_budget.py case     # one record -> <case>.npz, .dat
    python scripts/gap_error_budget.py report                   # figures + summary.json (all records)

Crank-resolved terms (5 deg bins of the TRUE crank angle, see E6), per film on the bush centre line:
  E1 repeatability  robust sigma (1.4826 MAD) over the ~10 revolutions in a bin of the corrected gap
                    (random measurement error + real cycle-to-cycle change: an upper bound of the first)
  E2 contour noise  per-frame RMS of the bush visible-edge offsets after a rigid fit
                    (rig_shape_consistency per_frame.dat; BS for the IN films, BD for OUT)
  E3 closure        four-gap sum after the width correction minus 43 um (shape/scale error, position free)
  E4 impossible     max(0, -h): the part of a negative corrected gap -- a lower bound of that film's bias
  E5 blur           0.2 b, b = |v| t_exp, v = groove-centre speed along the vane (kinematics): the
                    q = 0.3 edge of a step smeared by b moves by (0.5 - 0.3) b (edges facing the motion)
  E6 crank angle    |h_model(theta_true) - h_model(theta_nominal)| for the G-T 7 static model: what the
                    nominal-angle comparison costs. theta_true from the groove-centre height: TDC = 0,
                    BDC = 180 deg each revolution, linear in time between them
  E7 groove map     |dw/dbeta| x 2.5 deg at the film's roller angle (curved films; map turn uncertainty)
Constant terms (scale, edge definition, chamfer widths, bush contour correction) are tabulated in the
report, not here.
Output -> results/chamfer_profile/gap_error_budget/
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "chamfer_profile" / "gap_error_budget"
sys.path.insert(0, str(ROOT / "src"))
from mochi.common import frames, inputs  # noqa: E402
FILMS = ("in_curved", "in_flat", "out_curved", "out_flat")
KO = {"in_curved": "흡입 곡면", "in_flat": "흡입 평면", "out_curved": "토출 곡면", "out_flat": "토출 평면"}
CASES = {
    "45": dict(txt="PC2 45 Hz (2700 rpm)", rpm=2700, fps=2000, exposure_s=1 / 50000,
               folder="PC2_45Hz_stable_ws_flat_plate_groove_wmap", rsc="rig_shape_consistency_45Hz"),
    "60": dict(txt="PC2 60 Hz (3600 rpm)", rpm=3600, fps=2000, exposure_s=1 / 50000,
               folder="PC2_60Hz_stable_ws_flat_plate_groove_wmap", rsc="rig_shape_consistency"),
    "seer60": dict(txt="SEER A 60 Hz (3600 rpm)", rpm=3600, fps=2500, exposure_s=1 / 12500,
                   folder="SEER_A_60Hz_ws_flat_plate_groove_wmap", rsc="rig_shape_consistency_seer_a_60Hz"),
}
_ROTARY = inputs.current().geometry.rotary
E_MM, L_MM = _ROTARY.eccentricity_mm, _ROTARY.cutout_offset_mm
MAP_TURN_DEG = 2.5
BUDGET_UM = 43.0
CENTRES = np.arange(0, 360, 5) + 2.5


def y_groove(theta):
    """Groove-centre height along the vane (mm), slider-crank."""
    return frames.groove_height_on_vane(E_MM, L_MM, theta)


def extrema(y, kind, min_gap):
    """Sub-frame times of the maxima (kind=+1) or minima (-1) of a sampled series, parabola refined."""
    s = kind * np.convolve(y, np.ones(5) / 5, mode="same")
    idx = [k for k in range(3, len(y) - 3) if s[k] >= s[k - 1] and s[k] > s[k + 1] and s[k] == s[max(0, k - min_gap // 2):k + min_gap // 2 + 1].max()]
    out = []
    for k in idx:
        a, b, c = s[k - 1], s[k], s[k + 1]
        den = a - 2 * b + c
        off = 0.5 * (a - c) / den if den < 0 else 0.0
        out.append(k + float(np.clip(off, -1.0, 1.0)))
    return np.array(out)


def true_crank(y_h, th_nom_deg, frames_per_rev, bad=None):
    """theta_true per frame (deg, unwrapped): TDC (y max) = 360 i, BDC (y min) = 360 i + 180.
    Failed frames are bridged by interpolation and an extremum within 3 frames of one is dropped."""
    k = np.arange(len(y_h), dtype=float)
    bad = np.zeros(len(y_h), bool) if bad is None else bad
    y = y_h.copy()
    y[bad] = np.interp(k[bad], k[~bad], y_h[~bad])
    near_bad = np.convolve(bad.astype(float), np.ones(7), mode="same") > 0
    tdc = [t for t in extrema(y, +1, int(0.6 * frames_per_rev)) if not near_bad[int(round(t))]]
    bdc = [t for t in extrema(y, -1, int(0.6 * frames_per_rev)) if not near_bad[int(round(t))]]
    ev = sorted([(t, 0) for t in tdc] + [(t, 1) for t in bdc])
    # a TDC and a BDC are half a revolution apart: drop an event closer than 0.3 rev to the kept one before
    kept = []
    for e in ev:
        if kept and e[0] - kept[-1][0] < 0.3 * frames_per_rev:
            continue
        kept.append(e)
    ev = kept
    # assign angles: first event's angle from the nominal angle there
    t_ev = np.array([e[0] for e in ev])
    kind = np.array([e[1] for e in ev])
    ang = np.empty(len(ev))
    a0 = np.interp(t_ev[0], k, np.unwrap(np.radians(th_nom_deg)))
    base = np.degrees(a0)
    first = 0.0 if kind[0] == 0 else 180.0
    ang[0] = first + 360.0 * np.round((base - first) / 360.0)
    for i in range(1, len(ev)):
        ang[i] = ang[i - 1] + 180.0 if kind[i] != kind[i - 1] else ang[i - 1] + 360.0
    th = np.interp(k, t_ev, ang, left=np.nan, right=np.nan)
    # ends: extrapolate with the nearest half-revolution's rate
    for sl, i0, i1 in ((k < t_ev[0], 0, 1), (k > t_ev[-1], -2, -1)):
        rate = (ang[i1] - ang[i0]) / (t_ev[i1] - t_ev[i0])
        th[sl] = ang[i1 if i0 == -2 else i0] + rate * (k[sl] - t_ev[i1 if i0 == -2 else i0])
    return th, t_ev, kind


def binned(theta_deg, v, fn):
    t = np.mod(theta_deg, 360.0)
    out = np.full((len(CENTRES),) + v.shape[1:], np.nan)
    for i, c in enumerate(CENTRES):
        m = np.abs(((t - c + 180) % 360) - 180) <= 2.5
        if m.sum() >= 3:
            out[i] = fn(v[m])
    return out


def mad(a):
    return 1.4826 * np.nanmedian(np.abs(a - np.nanmedian(a, axis=0)), axis=0)


def cmd_case():
    os.environ.setdefault("RIG_CASE", "45")
    case = os.environ["RIG_CASE"]
    cfg = CASES[case]
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import ws_groove_map_case as GM

    WC = GM.WC
    CP = ROOT / "results" / "chamfer_profile"
    part = np.loadtxt(CP / cfg["folder"] / "closure_partition" / "data" / "partition_per_frame.dat", skiprows=4)
    fr_p, th_nom = part[:, 0].astype(int), part[:, 1]
    corr = part[:, 6:10]
    sum_corr = part[:, -1]
    # poses and the groove-centre height
    fr, th, d = WC.load_dof(WC.WMAP)
    og = np.array([WC.T.groove_centre_mm(float(t), dd) for t, dd in zip(th, d)])
    idx = {int(f): i for i, f in enumerate(fr)}
    sel = np.array([idx[f] for f in fr_p])
    y_h = og[sel, 1]
    frames_per_rev = cfg["fps"] * 60.0 / cfg["rpm"]
    th_unw = np.degrees(np.unwrap(np.radians(th_nom)))
    # failed frames (tracking): any corrected gap beyond 150 um
    bad = (np.nanmax(np.abs(corr), axis=1) > 150) | ~np.all(np.isfinite(corr), axis=1)
    th_true, t_ev, kind = true_crank(y_h, th_unw, frames_per_rev, bad)
    dth = th_true - th_unw
    ok = ~bad
    tt = np.mod(th_true, 360.0)
    # E1 repeatability, E4 impossible part
    E1 = binned(tt[ok], corr[ok], mad)
    med = binned(tt[ok], corr[ok], lambda a: np.nanmedian(a, axis=0))
    E4 = np.maximum(0.0, -med)
    # E2 contour noise (per bush), E3 closure residual
    rs = {}
    for k in ("BS", "BD"):
        a = np.loadtxt(CP / cfg["rsc"] / "w4" / f"{k}_per_frame.dat", skiprows=3)
        m = {int(f): r for f, r in zip(a[:, 0], a[:, 2])}
        rs[k] = np.array([m.get(int(f), np.nan) for f in fr_p])
    E2 = np.c_[[binned(tt[ok], rs[k][ok][:, None], lambda a: np.nanmedian(a, axis=0))[:, 0] for k in ("BS", "BS", "BD", "BD")]].T
    E3 = binned(tt[ok], (sum_corr[ok] - BUDGET_UM)[:, None], lambda a: np.nanmedian(a, axis=0))[:, 0]
    E3s = binned(tt[ok], (sum_corr[ok] - BUDGET_UM)[:, None], mad)[:, 0]
    # E5 blur bias
    omega = cfg["rpm"] / 60.0 * 2 * np.pi
    th_c = np.radians(CENTRES)
    v = np.abs(np.gradient(y_groove(th_c), th_c)) * omega * 1e-3  # m/s
    blur_um = v * cfg["exposure_s"] * 1e6
    E5 = 0.2 * blur_um
    # E6 crank angle (model comparison), G-T 7 static on the centre line
    z = np.load({"45": ROOT / "results/bush6_contact_2700rpm/pc2/gt7_fields.npz",
                 "60": ROOT / "results/bush6_contact/pc2/gt7_fields.npz",
                 "seer60": ROOT / "results/bush6_contact/seer_a/gt7_fields.npz"}[case])
    ib, js = int(np.argmin(np.abs(z["beta_deg"]))), int(np.argmin(np.abs(z["s_flat_centre_mm"])))
    hm = np.c_[[z[f"M1_A__{f}_um"][:, ib if f.endswith("curved") else js] for f in FILMS]].T  # (720, 4)
    tz = z["theta_deg"]

    def hmod(t):
        return np.c_[[np.interp(np.mod(t, 360.0), tz, hm[:, n], period=360.0) for n in range(4)]].T

    e6 = np.abs(hmod(th_true) - hmod(th_unw))
    E6 = binned(tt, e6, lambda a: np.nanmedian(a, axis=0))
    # E7 groove map turn uncertainty (curved films)
    _, thk, dk = WC.load_dof(WC.WMAP)
    E7f = np.zeros((len(fr_p), 4))
    for j, i in enumerate(sel):
        psi = GM.prescribed_state(GM.GEOMETRY, float(thk[i])).rotor_orientation_rad + dk[i][2]
        for n, (key, face_c) in ((0, ("BS", dk[i][5])), (2, ("BD", np.pi + dk[i][8]))):
            br = (np.degrees(face_c - psi) + 180.0) % 360.0 - 90.0
            f = GM.GW[key]
            E7f[j, n] = abs(f(br + MAP_TURN_DEG) - f(br - MAP_TURN_DEG)) * 0.5 * 1e3
    E7 = binned(tt, E7f, lambda a: np.nanmedian(a, axis=0))
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez(OUT / f"{case}.npz", centres=CENTRES, E1=E1, E2=E2, E3=E3, E3s=E3s, E4=E4, E5=E5, blur_um=blur_um, E6=E6, E7=E7,
             med=med, dth=dth, frame=fr_p, th_nom=th_unw, th_true=th_true, bad=bad, y_h=y_h, t_ev=t_ev, kind=kind,
             corr=corr, sum_corr=sum_corr)
    names = ["theta_true_deg"] + [f"{e}_{f}_um" for e in ("E1", "E2", "E4", "E6", "E7", "median") for f in FILMS] + \
            ["E3_closure_um", "E3_spread_um", "E5_blur_bias_um", "blur_um"]
    rows = [[c, *E1[i], *E2[i], *E4[i], *E6[i], *E7[i], *med[i], E3[i], E3s[i], E5[i], blur_um[i]] for i, c in enumerate(CENTRES)]
    WC.write_dat(OUT / f"{case}_crank_resolved.dat", f"clearance error terms per 5 deg of the true crank angle, {cfg['txt']}", names, rows, case)
    WC.write_dat(OUT / f"{case}_crank_angle.dat", f"true vs nominal crank angle per frame, {cfg['txt']}",
                 ["frame", "theta_nominal_deg", "theta_true_deg", "dtheta_deg", "y_groove_mm", "failed"],
                 [[int(f), a, b, b - a, y, int(q)] for f, a, b, y, q in zip(fr_p, th_unw, th_true, y_h, bad)], case)
    rev = (t_ev[-1] - t_ev[0]) / frames_per_rev
    print(case, f"frames {len(fr_p)}, failed {int(bad.sum())}, dtheta {np.nanmin(dth):+.1f} .. {np.nanmax(dth):+.1f} deg, "
                f"events {len(t_ev)} over {rev:.2f} nominal rev")


def cmd_report():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": ["Times New Roman", "Malgun Gothic"], "mathtext.fontset": "stix",
                         "axes.unicode_minus": False, "font.size": 10, "axes.grid": True, "grid.color": "#dddddd"})
    (OUT / "png").mkdir(parents=True, exist_ok=True)
    summ = {}
    style = {"E1": ("주기 간 산포 E1", "#1f77b4", "-"), "E2": ("윤곽 잡음 E2", "#9467bd", ":"),
             "E3": ("네 막 합 잔차 E3", "#7f7f7f", "-."), "E4": ("음수 간극 (최소 치우침) E4", "#d62728", "-"),
             "E5": ("움직임 번짐 E5", "#ff7f0e", "--"), "E6": ("크랭크각 오차 (모델 비교) E6", "#2ca02c", "-"),
             "E7": ("그루브 지도 회전 E7", "#8c564b", ":")}
    for case, cfg in CASES.items():
        p = OUT / f"{case}.npz"
        if not p.exists():
            continue
        z = np.load(p)
        c = z["centres"]
        s = {"failed_frames": int(z["bad"].sum()), "frames": int(len(z["bad"])),
             "dtheta_deg": [float(np.nanmin(z["dth"])), float(np.nanmax(z["dth"]))],
             "blur_um_max": float(z["blur_um"].max()), "films": {}}
        for n, f in enumerate(FILMS):
            terms = {"E1": z["E1"][:, n], "E2": z["E2"][:, n], "E3": np.abs(z["E3"]), "E4": z["E4"][:, n],
                     "E5": z["E5"], "E6": z["E6"][:, n]}
            if f.endswith("curved"):
                terms["E7"] = z["E7"][:, n]
            s["films"][f] = {k: dict(median=float(np.nanmedian(v)), max=float(np.nanmax(v)),
                                     theta_at_max=float(c[int(np.nanargmax(v))]) if np.isfinite(v).any() else None)
                             for k, v in terms.items()}
            fig, ax = plt.subplots(figsize=(7.0, 3.9))
            for k, v in terms.items():
                lab, col, ls = style[k]
                ax.plot(c, v, ls, color=col, lw=1.5, label=lab)
            ax.set_xlim(0, 360)
            ax.set_xticks(range(0, 361, 60))
            ax.set_ylim(0, None)
            ax.set_xlabel("크랭크각 θ (deg, 상사점·하사점 기준 보정)")
            ax.set_ylabel("오차 (µm)")
            ax.set_title(f"{KO[f]} 간극 오차, {cfg['txt']}", fontsize=10, pad=62)
            ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, fontsize=8)
            fig.tight_layout()
            fig.savefig(OUT / "png" / f"{case}_{f}.png", dpi=160)
            plt.close(fig)
        # crank angle error per frame
        fig, ax = plt.subplots(figsize=(7.0, 3.2))
        ax.plot(z["th_nom"] / 360.0, z["dth"], ".", ms=2, color="#2ca02c")
        ax.set_xlabel("회전 수 (공칭)")
        ax.set_ylabel("θ 보정 − θ 공칭 (deg)")
        ax.set_title(f"공칭 크랭크각 오차, {cfg['txt']}", fontsize=10)
        fig.tight_layout()
        fig.savefig(OUT / "png" / f"{case}_crank_angle_error.png", dpi=160)
        plt.close(fig)
        summ[case] = s
    # failed-frame map and blur over the cycle, all records on one figure each
    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    for case, cfg in CASES.items():
        p = OUT / f"{case}.npz"
        if p.exists():
            z = np.load(p)
            ax.plot(z["centres"], z["blur_um"], label=cfg["txt"] + f", 노출 1/{1 / cfg['exposure_s']:.0f} s")
    ax.axhline(17.9, color="k", lw=0.8, ls="--", label="영상 1 px (17.9 µm)")
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel("크랭크각 θ (deg)")
    ax.set_ylabel("번짐 폭 b (µm)")
    ax.set_title("노출 시간 동안 그루브 중심 이동 (번짐 폭)", fontsize=10, pad=50)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "png" / "blur_width_all.png", dpi=160)
    plt.close(fig)
    (OUT / "summary.json").write_text(json.dumps(summ, indent=1, ensure_ascii=False), encoding="utf-8")
    for case, s in summ.items():
        print(case, s["failed_frames"], "/", s["frames"], "dtheta", np.round(s["dtheta_deg"], 1), "blur max", round(s["blur_um_max"], 1))
        for f, t in s["films"].items():
            print("  ", f, {k: (round(v["median"], 1), round(v["max"], 1), v["theta_at_max"]) for k, v in t.items()})


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "report"
    cmd_case() if cmd == "case" else cmd_report()
