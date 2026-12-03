"""PC2 45 Hz (2700 rpm) stable: how the measured clearance divides among the four films once the
measured part widths are put back to the real dimensions (docs/EXP_IMAGE_ANALYSIS_SUMMARY.md C8).

On the line through the bush (arc) centres across the vane, the four film thicknesses add up to
    h_ic + h_if + h_oc + h_of = D_g - b_v - t_s - t_d = 16.001 - 7.998 - 2 x 3.980 mm = 43 um,
whatever the part positions. The measured contours (groove w(beta) map case) add up to ~264 um:
the measured widths are wrong, not the positions. The width errors are taken out per part:
  groove  : each side's wall distance from the tracked groove centre on that line, minus 8.0005 mm
            (visible arc + its centre offset - w(beta) at the line, per frame) -> its curved film;
  bushes  : measured thickness R_true(0) - x_flat,true(0) minus 3.980 mm (constant per bush). The
            sum cannot tell which face of the bush is off: variant "flat" puts it on the flat film
            (main), variant "curved" on the curved film;
  vane    : the image scale is set by the vane width, so no error by construction.
The residual of the sum after these corrections is reported, not forced to 43 um (forcing it would
spread frame noise over the films arbitrarily). Positions are not touched.

Compared with the models on the same line (beta_bush = 0, flat s = 0): G-T 7 DOF static (M1-A) and
dynamic (M1-B) at 2700 rpm (results/bush6_contact_2700rpm/pc2/gt7_fields.npz) and the 9-DOF film
model of the kit cache. Crank angle: nominal (no B1/B2 correction).

    RIG_CASE=45 python scripts/ws_closure_partition.py

Output -> results/chamfer_profile/PC2_45Hz_stable_ws_flat_plate_groove_wmap/closure_partition/
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np

os.environ.setdefault("RIG_CASE", "45")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import ws_groove_map_case as GM  # noqa: E402

FP, WC = GM.FP, GM.WC
OUT = GM.OUT / "closure_partition"
FILMS = ("in_curved", "in_flat", "out_curved", "out_flat")
DIM = dict(groove_mm=16.001, vane_mm=7.998, bush_mm=3.980)
BUDGET_UM = 1e3 * (DIM["groove_mm"] - DIM["vane_mm"] - 2 * DIM["bush_mm"])
KO = {"in_curved": "흡입 곡면", "in_flat": "흡입 평면", "out_curved": "토출 곡면", "out_flat": "토출 평면"}


def mid(prof, film):
    x, h = prof[film]
    if len(x) < 2 or not (x.min() <= 0.0 <= x.max()):
        return np.nan
    return float(np.interp(0.0, x, h))


def main():
    plt = WC.mpl()
    (OUT / "data").mkdir(parents=True, exist_ok=True)
    (OUT / "png").mkdir(parents=True, exist_ok=True)
    c = FP._cache()
    th = c["theta"]
    fr = c["frames"]
    _, th_d, d = WC.load_dof(WC.WMAP)
    assert np.allclose(th_d, th)
    shape = json.loads((GM.PREV / "data" / "r22_shape_ws_flat_plate.json").read_text(encoding="utf-8"))
    src = json.loads(WC.SRC_SHAPE.read_text(encoding="utf-8"))
    # ---- bush thickness on the line (true contour: R_visible + (w - o) on the arc, flat_x true)
    t_err = {}
    for k in ("BS", "BD"):
        b = shape[k]
        p, w = np.array(b["arc_w"]["p_deg"]), np.array(b["arc_w"]["w_mm"])
        fy, fx = np.array(b["flat_y"]), np.array(b["flat_x"])
        o = np.argsort(fy)
        t = b["arc_w"]["R_visible"] + np.interp(0.0, p, w) - np.interp(0.0, fy[o], fx[o])
        t_err[k] = 1e3 * (t - DIM["bush_mm"])  # um, + = measured thicker
    # ---- groove wall on the line, per frame (visible arc + centre offset - w(beta)), minus 8.0005 mm
    g_err = {"BS": np.empty(len(th)), "BD": np.empty(len(th))}
    for i, (t, dd) in enumerate(zip(th, d)):
        psi = GM.prescribed_state(GM.GEOMETRY, float(t)).rotor_orientation_rad + dd[2]
        for k, side, face_c in (("BS", 1.0, dd[5]), ("BD", -1.0, np.pi + dd[8])):
            g = src["groove"][k]
            beta_r = (np.degrees(face_c - psi) + 180.0) % 360.0 - 90.0
            r_vis = g["R"] + 0.1
            wall = r_vis + side * g["dx"] - float(GM.GW[k](beta_r))
            g_err[k][i] = 1e3 * (wall - 0.5 * DIM["groove_mm"])  # um, + = measured too wide
    # ---- measured and model values on the line
    raw = np.array([[mid(p, f) for f in FILMS] for p in c["prof"]["fp"]])
    nine = np.array([[mid(p, f) for f in FILMS] for p in c["prof"]["model"]])
    corr_flat = raw.copy()
    corr_flat[:, 0] -= g_err["BS"]
    corr_flat[:, 2] -= g_err["BD"]
    corr_curved = corr_flat.copy()
    corr_flat[:, 1] += t_err["BS"]   # thinner bush (t_err < 0) -> the true flat is nearer the vane
    corr_flat[:, 3] += t_err["BD"]
    corr_curved[:, 0] += t_err["BS"]
    corr_curved[:, 2] += t_err["BD"]
    fields = {"45": GM.WC.ROOT / "results" / "bush6_contact_2700rpm" / "pc2" / "gt7_fields.npz",
              "seer60": GM.WC.ROOT / "results" / "bush6_contact" / "seer_a" / "gt7_fields.npz",
              "60": GM.WC.ROOT / "results" / "bush6_contact" / "pc2" / "gt7_fields.npz"}[FP.CASE]
    z = np.load(fields)
    ib, js = int(np.argmin(np.abs(z["beta_deg"]))), int(np.argmin(np.abs(z["s_flat_centre_mm"])))
    if "film9__in_curved_um" in z.files:  # 9-DOF film of this pressure condition (the kit orbit is per rpm only)
        jf = np.round((np.degrees(th) % 360.0) / 0.5).astype(int) % len(z["theta_deg"])
        nine = np.c_[[z[f"film9__{f}_um"][jf, ib if f.endswith("curved") else js] for f in FILMS]].T
    gt = {m: np.c_[[z[f"{m}__{f}_um"][:, ib if f.endswith("curved") else js] for f in FILMS]].T for m in ("M1_A", "M1_B")}
    tdeg = np.degrees(th) % 360
    # ---- per frame table
    names = ["frame", "theta_deg"] + [f"{f}_raw_um" for f in FILMS] + [f"{f}_corr_um" for f in FILMS] + \
            [f"{f}_corr_bush_on_curved_um" for f in FILMS] + ["groove_excess_BS_um", "groove_excess_BD_um", "sum_raw_um", "sum_corr_um"]
    rows = [[int(fr[i]), tdeg[i], *raw[i], *corr_flat[i], *corr_curved[i], g_err["BS"][i], g_err["BD"][i],
             np.nansum(raw[i]), np.nansum(corr_flat[i])] for i in range(len(th))]
    WC.write_dat(OUT / "data" / "partition_per_frame.dat",
                 "four films on the line through the bush centres: measured, part widths corrected (bush error on the flat; on the curved)",
                 names, rows, f"{len(th)} frames")
    # ---- 5 deg bins (measurement median over ~10 revolutions; models at the bin centre)
    centres = np.arange(0, 360, 5) + 2.5
    jj = (np.round(centres / 0.5).astype(int)) % len(z["theta_deg"])

    def binned(a):
        return np.array([np.nanmedian(a[np.abs(((tdeg - cc + 180) % 360) - 180) <= 2.5], axis=0) for cc in centres])

    Bm, Bc, B9 = binned(corr_flat), binned(corr_curved), binned(nine)
    BA, BB = gt["M1_A"][jj], gt["M1_B"][jj]
    names_b = ["theta_deg"] + [f"{f}_{v}_um" for v in ("meas_corr", "meas_corr_bush_on_curved", "gt7_static", "gt7_dynamic", "film9")
                               for f in FILMS]
    WC.write_dat(OUT / "data" / "partition_binned.dat",
                 "four films on the line, 5 deg bins: measured (widths corrected) vs G-T 7 static / dynamic and 9-DOF film at 2700 rpm",
                 names_b, [[cc, *Bm[k], *Bc[k], *BA[k], *BB[k], *B9[k]] for k, cc in enumerate(centres)], "72 bins")
    # ---- figures: one per film
    for n, f in enumerate(FILMS):
        fig, ax = plt.subplots(figsize=(6.6, 3.6))
        ax.axhline(0, color="k", lw=0.6)
        ax.plot(tdeg, corr_flat[:, n], ".", ms=1.6, color="#bbbbbb", label="측정, 폭 보정 (프레임별)")
        ax.plot(centres, Bm[:, n], "-", color=WC.COLOUR[f], lw=1.8, label="측정, 폭 보정 (5° 구간 중앙값)")
        ax.plot(centres, BA[:, n], "--", color="#1f4fbf", lw=1.4, label="G-T 7 자유도 정역학")
        ax.plot(centres, BB[:, n], "-", color="#2ca02c", lw=1.0, label="G-T 7 자유도 동역학")
        ax.plot(centres, B9[:, n], ":", color="#000000", lw=1.4, label="유막 9 자유도")
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 60))
        ax.set_xlabel("크랭크각 θ (deg, 공칭)", fontsize=10)
        ax.set_ylabel("부시 중심선의 간극 (µm)", fontsize=10)  # no mathtext: it would draw the Hangul in STIX
        ax.set_title(f"{KO[f]} 간극, 부품 폭 보정 후 ({FP.CASE_TXT})", fontsize=10, pad=58)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, fontsize=8, markerscale=4)
        fig.tight_layout()
        fig.savefig(OUT / "png" / f"partition_{f}.png", dpi=160)
        plt.close(fig)
    fig, ax = plt.subplots(figsize=(6.6, 3.4))
    ax.plot(tdeg, np.nansum(raw, 1), ".", ms=1.6, color="#999999", label="측정 그대로")
    ax.plot(tdeg, np.nansum(corr_flat, 1), ".", ms=1.6, color="#c05a1a", label="부품 폭 보정 후")
    ax.axhline(BUDGET_UM, color="k", lw=1.0, ls="--", label=f"치수로 정해지는 합 {BUDGET_UM:.0f} µm")
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel("크랭크각 θ (deg, 공칭)", fontsize=10)
    ax.set_ylabel("네 막 간극의 합 (µm)", fontsize=10)
    ax.set_title("부시 중심선에서 네 막 간극의 합", fontsize=10, pad=40)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=8, markerscale=4)
    fig.tight_layout()
    fig.savefig(OUT / "png" / "closure_sum.png", dpi=160)
    plt.close(fig)
    # ---- summary
    def stats(a):
        return {f: dict(median=float(np.nanmedian(a[:, n])), p10=float(np.nanpercentile(a[:, n], 10)),
                        p90=float(np.nanpercentile(a[:, n], 90)), neg_pct=float(100 * np.nanmean(a[:, n] < 0)))
                for n, f in enumerate(FILMS)}

    summ = dict(
        budget_um=BUDGET_UM,
        bush_thickness_error_um=t_err,
        groove_excess_um={k: dict(median=float(np.median(v)), min=float(v.min()), max=float(v.max())) for k, v in g_err.items()},
        sum_raw_um=dict(median=float(np.nanmedian(np.nansum(raw, 1))), p10=float(np.nanpercentile(np.nansum(raw, 1), 10)),
                        p90=float(np.nanpercentile(np.nansum(raw, 1), 90))),
        sum_corr_um=dict(median=float(np.nanmedian(np.nansum(corr_flat, 1))), p10=float(np.nanpercentile(np.nansum(corr_flat, 1), 10)),
                         p90=float(np.nanpercentile(np.nansum(corr_flat, 1), 90))),
        per_frame={"raw": stats(raw), "corr_bush_on_flat": stats(corr_flat), "corr_bush_on_curved": stats(corr_curved)},
        binned={"meas_corr": stats(Bm), "gt7_static": stats(BA), "gt7_dynamic": stats(BB), "film9": stats(B9)},
    )
    (OUT / "data" / "summary.json").write_text(json.dumps(summ, indent=1), encoding="utf-8")
    print(json.dumps({k: summ[k] for k in ("bush_thickness_error_um", "groove_excess_um", "sum_raw_um", "sum_corr_um")}, indent=1))
    for key in ("raw", "corr_bush_on_flat", "corr_bush_on_curved"):
        print(key, {f: round(v["median"], 1) for f, v in summ["per_frame"][key].items()},
              "neg%", {f: round(v["neg_pct"]) for f, v in summ["per_frame"][key].items()})
    for key, v in summ["binned"].items():
        print("binned", key, {f: (round(q["median"], 1), round(q["p10"], 1), round(q["p90"], 1)) for f, q in v.items()})


if __name__ == "__main__":
    main()
