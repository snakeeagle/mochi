"""PC2 60 Hz (3600 rpm) stable: final clearances with
  - the bush VISIBLE contour observed on this record itself (median over the 331 frames of the edge found along
    the 2700 rpm template's normals at the tracker pose; rig_shape_consistency/offsets_raw_w4.npz), and
  - the chamfer width w(s) of the flat-datum microscope rebuild (all photos; flat_datum/rebuild_<part>/),
true bush contour = observed visible contour + w(s). Poses (9 DOF), groove (w 0.066) and vane (w 0.085) as in the
wmap run. Output -> results/chamfer_profile/PC2_60Hz_stable_ws_flat_plate/

    python scripts/ws_flatplate_case.py data      # w used, shapes, per-frame clearances, PNGs, summary
    python scripts/ws_flatplate_case.py contour   # GIF on the bmp frames (one revolution): visible / true bush contours
    python scripts/ws_flatplate_case.py binned    # 2 x 2 GIF over the crank angle: this run, previous ws, model
    python scripts/ws_flatplate_case.py gif <film>  # kit-format GIF along the film, 331 frames, vs model
"""
from __future__ import annotations
import csv, json, pickle, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import ws_case as WC  # noqa: E402  (also wraps shapes._films for the per-angle arc radius)
import rig_shape_consistency as RS  # noqa: E402
import flat_datum_rebuild as RB  # noqa: E402

import os
ROOT = WC.ROOT; CP = WC.CP
CASE = os.environ.get("RIG_CASE", "60")   # "60" (default), "45" or "seer60"; set the same in rig_shape_consistency
if CASE == "45":
    WC.RPM = 2700
    WC.WMAP = CP / "pc2_45Hz_stable" / "wmap" / "measure_450f_edges_inset0.0850946-0.0663628-0.145807-0.126651_2"
    OUT = CP / "PC2_45Hz_stable_ws_flat_plate"
    ER_PKL = Path.home() / "ws_tmp" / "er45_wmap.pkl"
    BMP_DIR = ROOT / "field_kit/bmp_input/Pressure condition 2/45Hz 2700 RPM/압력 안정/ten_cycles_bmp"
    REF_RUN = ROOT / "field_kit/results/Pressure condition 2/45Hz 2700 RPM/압력 안정/ten_cycles_bmp/measure_450f_edges_C0.1"
    REF_LAB = "측정, 키트 기본 (2700 rpm 형판 + 모따기 0.10 mm 일정)"
    CASE_TXT = "PC2 45 Hz (2700 rpm) 압력 안정"
elif CASE == "seer60":   # SEER A 60 Hz (3600 rpm), 2500 fps, 1/12500 s (2026-11-28)
    WC.RPM = 3600
    _runs = sorted((CP / "seer_a_60Hz" / "wmap").glob("measure_*f_edges_inset*"), key=lambda p: p.stat().st_mtime)
    WC.WMAP = _runs[-1] if _runs else CP / "seer_a_60Hz" / "wmap" / "missing"
    OUT = CP / "SEER_A_60Hz_ws_flat_plate"
    ER_PKL = Path.home() / "ws_tmp" / "er_seer60_wmap.pkl"
    BMP_DIR = ROOT / "field_kit/results/SEER_A/3600rpm/Ten_cycles_bmp"
    REF_RUN = WC.WMAP   # no kit C0.1 run of this record: same poses with the kit template (C0.1 everywhere)
    REF_LAB = "측정, 키트 형판 + 모따기 0.10 mm 일정 (같은 자세)"
    CASE_TXT = "SEER A 60 Hz (3600 rpm)"
else:
    OUT = CP / "PC2_60Hz_stable_ws_flat_plate"
    ER_PKL = Path.home() / "ws_tmp" / "er_wmap.pkl"
    BMP_DIR = ROOT / "field_kit/bmp_input/Pressure condition 2/60 Hz 3600 RPM/압력 안정/ten_cycle_bmp/ten_cycles_bmp"
    REF_RUN = None
    REF_LAB = "측정, 이전 (2700 rpm 형판 + 수동 배치 w(s))"
    CASE_TXT = "PC2 60 Hz (3600 rpm) 압력 안정"
FD = CP / "flat_datum"
KEY = {"Bush_suc": "BS", "Bush_dis": "BD"}


def running_median(v, k=3):
    return np.array([np.nanmedian(v[max(0, i - k // 2): i + k // 2 + 1]) for i in range(len(v))])


def w_flatdatum(part):
    """w along the arc (phi, rad) and the flat (y, mm) from the rebuilt contour (0.1 mm bins)."""
    a = np.loadtxt(FD / f"rebuild_{part}" / f"{part}_rebuilt_contour.dat", skiprows=3)
    s, xw, yw, w = a[:, 0], a[:, 1], a[:, 2], a[:, 6] / 1e3
    mk = json.loads((FD / f"rebuild_{part}" / f"{part}_rebuild_summary.json").read_text(encoding="utf-8"))["marks"]
    sg = 1.0 if part == "Bush_suc" else -1.0
    arc = (s >= mk["fillet_lo_end"]) & (s <= mk["arc_end"]) & np.isfinite(w)
    fl = (s >= mk["fillet_hi_end"]) & np.isfinite(w)
    ph = np.arctan2(yw[arc], sg * xw[arc]); o = np.argsort(ph); ph, wa = ph[o], running_median(w[arc][o])
    fy = yw[fl]; o = np.argsort(fy); fy, wf = fy[o], running_median(w[fl][o])
    return dict(ph=ph, w_arc=wa, fy=fy, w_flat=wf)


def visible_offsets(part):
    """Observed visible contour of this record relative to the 2700 rpm template: median over frames of the
    raw edge offset (+ = inward), um -> mm, per template point; unreliable stretches -> 0 (template kept)."""
    k = KEY[part]
    P, n, s, seg = RS.template(k)
    O = 1e3 * np.load(RS.OUT / "offsets_raw_w4.npz")[k]
    # per-frame outlier cut (um) and the accepted |median| (um). BS_NO40=1: no 40 um cut on the suction bush (its real
    # edge sits at +40-44 um in ~1/3 of the 45 Hz frames on the flat; the edge search window is +-4 px = +-72 um)
    relax = k == "BS" and os.environ.get("BS_NO40", "1" if CASE == "45" else "0") == "1"   # 45 Hz: no 40 um cut (default)
    cut, med_max = (np.inf, 60.0) if relax else (40.0, 30.0)
    O[np.abs(O) > cut] = np.nan
    seen = np.isfinite(O).mean(0)
    med = np.nanmedian(O, axis=0); sd = 1.4826 * np.nanmedian(np.abs(O - med), axis=0)
    ok = (seen >= 0.3) & (np.abs(med) <= med_max) & (sd <= 20)
    o = np.where(ok, med, np.nan)
    # gaps: interpolate if shorter than 1 mm, else 0 (template)
    out = o.copy()
    for g in (0, 1):
        idx = np.where(seg == g)[0]; v = o[idx]; good = np.isfinite(v)
        if good.sum() < 2:
            out[idx] = 0.0; continue
        fill = np.interp(s[idx], s[idx][good], v[good])
        bad = ~good; run = np.zeros(len(v), int)
        # length of each NaN run
        i = 0
        while i < len(v):
            if bad[i]:
                j = i
                while j < len(v) and bad[j]:
                    j += 1
                L = s[idx][min(j, len(v) - 1)] - s[idx][i]
                fill[i:j] = fill[i:j] if L < 1.0 else 0.0
                i = j
            else:
                i += 1
        out[idx] = fill
    out = running_median(out, 9) / 1e3   # 0.27 mm running median, mm
    sg = 1.0 if k == "BS" else -1.0
    a = seg == 0; f = seg == 1
    ph = np.arctan2(P[a, 1], sg * P[a, 0]); oa = np.argsort(ph)
    fy = P[f, 1]; of = np.argsort(fy)
    return dict(ph=ph[oa], o_arc=out[a][oa], fy=fy[of], o_flat=out[f][of], seen=seen, ok=ok, s=s, seg=seg, P=P, n=n, o_all=out)


def W_parts():
    src = json.loads(WC.SRC_SHAPE.read_text(encoding="utf-8"))
    W = {}
    for part in ("Bush_suc", "Bush_dis"):
        wd, vo = w_flatdatum(part), visible_offsets(part)
        b = src[KEY[part]]
        # arc lookups held at |phi| <= 47 deg: beyond it the microscope band runs into the corner fillet (w rises to
        # 250 um at 55 deg) while the template keeps a circular arc -> the arc w is not valid there
        PH = np.radians(47.0)
        w_arc = lambda p, wd=wd: np.interp(np.clip(p, -PH, PH), wd["ph"], wd["w_arc"])
        w_fl = lambda y, wd=wd: np.interp(y, wd["fy"], wd["w_flat"])
        o_arc = lambda p, vo=vo: np.interp(np.clip(p, -PH, PH), vo["ph"], vo["o_arc"])
        o_fl = lambda y, vo=vo: np.interp(y, vo["fy"], vo["o_flat"])
        W[part] = dict(warc=lambda p, a=w_arc, o=o_arc: a(p) - o(p),       # true R = R_template_visible - o + w
                       wflat=lambda y, a=w_fl, o=o_fl: a(y) - o(y),         # true flat x = template flat x + o - w
                       w_arc=w_arc, w_flat=w_fl, o_arc=o_arc, o_flat=o_fl, R_vis=b["R"] - 0.1, wd=wd, vo=vo)
    return W


def cmd_data():
    plt = WC.mpl()
    for d in ("data", "png", "gif"):
        (OUT / d).mkdir(parents=True, exist_ok=True)
    W = W_parts()
    shape = WC.ws_shapes(W)
    shape["visible_to_true_mm"] = {"bush": "observed visible contour of this record + flat-datum w(s)", "groove": WC.GROOVE_W, "vane": WC.VANE_W}
    shape["source"] = ("2700 RPM template; bush visible contour corrected to the PC2 60 Hz record (median edge over 331 frames); "
                       "true = visible + flat-datum microscope w(s) (2026-11-17)")
    shp = OUT / "data" / "r22_shape_ws_flat_plate.json"; shp.write_text(json.dumps(shape, indent=1), encoding="utf-8")
    # w and offsets used
    for part, w in W.items():
        p = np.radians(np.linspace(-55, 55, 221)); y = np.linspace(-6.0, 6.0, 241)
        WC.write_dat(OUT / "data" / f"w_used_arc_{part}.dat", f"{part} arc: w (flat datum), visible offset o (this record), w - o",
                     ["phi_deg", "w_um", "o_um", "w_minus_o_um"], [[np.degrees(a), 1e3 * w["w_arc"](a), 1e3 * w["o_arc"](a), 1e3 * w["warc"](a)] for a in p], "arc")
        WC.write_dat(OUT / "data" / f"w_used_flat_{part}.dat", f"{part} flat: w (flat datum), visible offset o (this record), w - o",
                     ["y_mm", "w_um", "o_um", "w_minus_o_um"], [[a, 1e3 * w["w_flat"](a), 1e3 * w["o_flat"](a), 1e3 * w["wflat"](a)] for a in y], "flat")
        for kind, xs, xl, fw, fo, fe in (("arc", np.degrees(p), "원호 각도 φ (deg)", w["w_arc"](p), w["o_arc"](p), w["warc"](p)),
                                         ("flat", y, "평면 위치 y (mm)", w["w_flat"](y), w["o_flat"](y), w["wflat"](y))):
            fig, ax = plt.subplots(figsize=(6.4, 3.0))
            ax.axhline(0, color="#999999", lw=0.6)
            ax.plot(xs, 1e3 * fw, "-", color="#c0392b", lw=1.5, label="현미경 w(s) (평면 기준, 모든 사진)")
            ax.plot(xs, 1e3 * fo, "-", color="#2b6cb0", lw=1.2, label="이 기록의 보이는 윤곽 − 2700 rpm 형판 (+ 안쪽)")
            ax.plot(xs, 1e3 * fe, "--", color="#333333", lw=1.2, label="형판 보이는 윤곽에서 실제 면까지 (w − o)")
            ax.set_xlabel(xl, fontsize=9); ax.set_ylabel("µm", fontsize=9)
            ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1, frameon=False, fontsize=8)
            fig.tight_layout(); fig.savefig(OUT / "png" / f"w_used_{kind}_{part}.png", dpi=160); plt.close(fig)
    # clearances
    WC.T.select_orbit(WC.RPM)
    fr, th, d = WC.load_dof(WC.WMAP)
    sh_fp = WC.load_ws_shape(shp, W)
    if REF_RUN is None:   # 60 Hz: previous run (2700 rpm template + manual w(s)), same poses
        Wm = {p: WC.w_of_s(p) for p in ("Bush_suc", "Bush_dis")}
        sh_ref = WC.load_ws_shape(CP / "PC2_60Hz_stable_ws" / "data" / "r22_image_mean_ws.json", Wm); d_ref, th_ref = d, th
    else:                 # 45 Hz: the kit's own C0.1 run of this record
        sh_ref = WC.SH.load(WC.SRC_SHAPE); _, th_ref, d_ref = WC.load_dof(REF_RUN)
    gaps = {"fp": [WC.SH.gaps(float(t), dd, sh_fp) for t, dd in zip(th, d)],
            "ws": [WC.SH.gaps(float(t), dd, sh_ref) for t, dd in zip(th_ref, d_ref)]}
    prof_ref = [WC.SH.profiles(float(t), dd, sh_ref) for t, dd in zip(th_ref, d_ref)]
    prof = {"fp": [WC.SH.profiles(float(t), dd, sh_fp) for t, dd in zip(th, d)]}
    mdof = [WC.T.model_dof(float(t), WC.RPM) for t in th]
    gaps["model"] = [WC.G.gaps(float(t), dd) for t, dd in zip(th, mdof)]
    prof["model"] = [WC.G.profiles(float(t), dd) for t, dd in zip(th, mdof)]
    prof["ws"] = prof_ref
    pickle.dump(dict(theta=th, theta_ref=th_ref, frames=fr, prof=prof, gaps=gaps), open(OUT / "data" / "_profiles.pkl", "wb"))
    names = ["frame", "theta_deg"] + [f"{f}_{v}_um" for f in WC.FILMS for v in ("fp", "ws", "model")]
    rows = [[int(fr[i]), float(np.degrees(th[i]) % 360)] + [gaps[v][i][f + "_um"] for f in WC.FILMS for v in ("fp", "ws", "model")] for i in range(len(th))]
    with open(OUT / "data" / "clearance_4.csv", "w", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh); wr.writerow(names); wr.writerows(rows)
    WC.write_dat(OUT / "data" / "clearance_4.dat", "min clearance per frame, PC2 3600 rpm stable: fp = observed visible + flat-datum w(s); ws = previous; model",
                 names, rows, "331 frames")
    for f in WC.FILMS:
        coord = "beta_deg" if f.endswith("curved") else "s_mm"; rr = []
        for i in range(len(th)):
            x, h = prof["fp"][i][f]; hm = np.interp(x, *prof["model"][i][f])
            rr += [[int(fr[i]), float(np.degrees(th[i]) % 360), a, b, c] for a, b, c in zip(x, h, hm)]
        WC.write_dat(OUT / "data" / f"film_profile_{f}.dat", f"{WC.TITLE[f]} along the film (fp) vs model",
                     ["frame", "theta_deg", coord, "h_meas_um", "h_model_um"], rr, f)
    # plots: min clearance vs crank angle
    o = np.argsort(np.degrees(th) % 360); tt = np.degrees(th) % 360
    lab = {"fp": "측정, 이 기록의 보이는 윤곽 + 평면 기준 w(s)", "ws": REF_LAB, "model": f"모델 {WC.RPM} rpm"}
    tt_ref = np.degrees(th_ref) % 360
    for f in WC.FILMS:
        fig, ax = plt.subplots(figsize=(6.4, 3.4)); ax.axhline(0, color="k", lw=0.6)
        ax.plot(tt_ref, [g[f + "_um"] for g in gaps["ws"]], ".", ms=1.8, color="#9a9a9a", alpha=0.6, label=lab["ws"])
        ax.plot(tt, [g[f + "_um"] for g in gaps["fp"]], ".", ms=2.6, color=WC.COLOUR[f], alpha=0.85, label=lab["fp"])
        ax.plot(tt[o], np.array([g[f + "_um"] for g in gaps["model"]])[o], color="#333333", lw=1.2, ls="--", label=lab["model"])
        ax.set_xlim(0, 360); ax.set_xticks(range(0, 361, 60))
        ax.set_xlabel("크랭크각 θ (deg)", fontsize=10); ax.set_ylabel("최소 간극 (µm)", fontsize=10)
        ax.set_title(WC.TITLE[f].replace("간극", "최소 간극"), fontsize=10, pad=46)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1, frameon=False, fontsize=8, markerscale=3)
        fig.tight_layout(); fig.savefig(OUT / "png" / f"clearance_{f}.png", dpi=160); plt.close(fig)
    centres = np.arange(0, 360, 5) + 2.5; summ = {}
    for f in WC.FILMS:
        line = {}
        for v in ("fp", "ws", "model"):
            g = np.array([x[f + "_um"] for x in gaps[v]]); tv = tt_ref if v == "ws" else tt
            b = np.array([np.median(g[np.abs(((tv - c + 180) % 360) - 180) <= 2.5]) for c in centres])
            line[v] = dict(median=float(np.median(b)), neg_pct=float(100 * np.mean(b < 0)), min=float(b.min()), max=float(b.max()))
        summ[f] = line
        print(f, " | ".join(f"{v}: med {q['median']:6.1f} neg {q['neg_pct']:3.0f}% [{q['min']:6.1f},{q['max']:6.1f}]" for v, q in line.items()))
    vo_note = {p: dict(seen_ok_fraction=float(W[p]["vo"]["ok"].mean()), o_arc_med_um=float(1e3 * np.median(W[p]["vo"]["o_arc"])),
                       o_flat_med_um=float(1e3 * np.median(W[p]["vo"]["o_flat"]))) for p in W}
    (OUT / "data" / "summary_numbers.json").write_text(json.dumps(dict(films=summ, visible_offset=vo_note, reference=REF_LAB), indent=1, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(vo_note))


def cmd_contour():
    from PIL import Image, ImageDraw, ImageFont
    sys.path[:0] = [str(ROOT / "src")]
    from bench.truth import Pose
    from bench.pipeline import edges as E
    import cv2
    er = pickle.load(open(ER_PKL, "rb"))
    files = sorted(BMP_DIR.glob("*.bmp"))
    W = W_parts(); src = json.loads(WC.SRC_SHAPE.read_text(encoding="utf-8"))
    font = ImageFont.truetype("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc", 22)
    fs = ImageFont.truetype("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc", 18)

    def body(part, kind):
        k = KEY[part]; b = src[k]; w = W[part]; sg = 1.0 if k == "BS" else -1.0
        p = np.radians(np.linspace(*b["arc_phi_deg"], 241)); Rv = b["R"] - 0.1
        R = Rv - w["o_arc"](p) + (w["w_arc"](p) if kind == "true" else 0.0)
        arc = np.c_[sg * R * np.cos(p), R * np.sin(p)]
        fy = np.linspace(min(b["flat_y"]), max(b["flat_y"]), 241)
        o = np.argsort(np.array(b["flat_y"]))
        fx = np.interp(fy, np.array(b["flat_y"])[o], np.array(b["flat_x"])[o]) + 0.1 + w["o_flat"](fy) - (w["w_flat"](fy) if kind == "true" else 0.0)
        flat = np.c_[sg * fx, fy]
        return [arc, flat]

    col = {"vis": (0, 220, 255), "true": (255, 60, 60)}
    lab = {"vis": f"보이는 윤곽 (이 기록에서 관찰, {len(er['dof'])} 프레임 중앙값)", "true": "실제 부시 윤곽 = 보이는 윤곽 + 현미경 w(s) (평면 기준)"}
    th = np.degrees(np.asarray(er["theta"])) % 360
    step = 360.0 * WC.RPM / 60.0 / 2000.0   # deg per frame (2000 fps)
    ks = list(range(int(np.ceil(360.0 / step))))   # one revolution
    frames = []
    for kf in ks:
        img = cv2.imread(str(files[kf]), cv2.IMREAD_GRAYSCALE)
        cam = er["cams"][kf]; d = er["dof"][kf]; tilt = float(er["tilts"][kf])
        poses = {"BS": Pose(d[5], d[3], d[4]), "BD": Pose(d[8], d[6], d[7])}
        polys = {kind: [] for kind in col}
        for part in ("Bush_suc", "Bush_dis"):
            for kind in col:
                for q in body(part, kind):
                    px = cam.to_pixel(poses[KEY[part]].to_world(q))          # levelled-image pixels
                    polys[kind].append(E.rotate_points(px, img.shape, -tilt))  # -> original bmp pixels
        allp = np.vstack(polys["true"])
        c0, r0 = np.floor(allp.min(0) - 40).astype(int); c1, r1 = np.ceil(allp.max(0) + 40).astype(int)
        c0, r0 = max(c0, 0), max(r0, 0); c1, r1 = min(c1, img.shape[1]), min(r1, img.shape[0])
        S = 1
        crop = Image.fromarray(img[r0:r1, c0:c1]).convert("RGB")
        dr = ImageDraw.Draw(crop)
        for kind in ("vis", "true"):
            for q in polys[kind]:
                dr.line([(x - c0, y - r0) for x, y in q], fill=col[kind], width=1)
        head = 96
        can = Image.new("RGB", (crop.width, crop.height + head), "white"); can.paste(crop, (0, head))
        dc = ImageDraw.Draw(can)
        dc.text((10, 6), f"{CASE_TXT} · bmp 프레임 {kf + 1} · θ = {th[kf]:.1f}°", fill="black", font=font)
        y0 = 42
        for kind in ("vis", "true"):
            dc.line([(10, y0 + 12), (44, y0 + 12)], fill=col[kind], width=4); dc.text((52, y0), lab[kind], fill="black", font=fs); y0 += 26
        frames.append(can)
    w0 = max(f.width for f in frames); h0 = max(f.height for f in frames)
    out = []
    for f in frames:
        c = Image.new("RGB", (w0, h0), "white"); c.paste(f, (0, 0)); out.append(c.convert("P", palette=Image.ADAPTIVE, colors=128))
    (OUT / "gif").mkdir(parents=True, exist_ok=True)
    out[0].save(OUT / "gif" / "bush_contour_on_bmp_1rev.gif", save_all=True, append_images=out[1:], duration=300, loop=0)
    stills("bush_contour_on_bmp_1rev", frames, [th[k] for k in ks], [k + 1 for k in ks])
    print("gif", len(out), (w0, h0))


LAB_FP = "측정 (이 기록 보이는 윤곽 + 평면 기준 w(s))"


def common_y(c, kind="prof"):
    """One vertical range and tick step for all four films (so curved and flat panels share the same um scale)."""
    vals = []
    if kind == "prof":
        for v in ("fp", "model", "ws"):
            for p in c["prof"].get(v, []):
                for f in WC.FILMS:
                    vals.append(p[f][1])
    else:
        for v in ("fp", "ws", "model"):
            for g in c["gaps"][v]:
                vals.append(np.array([g[f + "_um"] for f in WC.FILMS]))
    a = np.concatenate(vals); a = a[np.isfinite(a)]
    lo, hi = min(-10.0, float(np.percentile(a, 0.5))), float(np.percentile(a, 99.5))
    step = 25.0 if hi - lo <= 200 else 50.0
    return step * np.floor(lo / step), step * np.ceil(hi / step), step


def stills(name, frames, thetas, frame_no):
    """Still PNGs of a GIF, one per crank angle: gif/stills/<name>/theta_XXX.X[_frameNNN].png (old ones removed)."""
    d = OUT / "gif" / "stills" / name; d.mkdir(parents=True, exist_ok=True)
    for f in d.glob("*.png"):
        f.unlink()
    for i, (im, t) in enumerate(zip(frames, thetas)):
        tag = f"theta_{t:05.1f}" + (f"_bmp{frame_no[i]:03d}" if frame_no is not None else "")   # bmp file number (1-based)
        im.convert("RGB").save(d / f"{tag}.png")


def _cache():
    c = pickle.load(open(OUT / "data" / "_profiles.pkl", "rb"))
    if "ws" not in c["prof"]:   # older cache (60 Hz, before 2026-11-17): previous run from its own folder
        c["prof"]["ws"] = pickle.load(open(CP / "PC2_60Hz_stable_ws" / "data" / "_profiles.pkl", "rb"))["prof"]["ws"]
        c["theta_ref"] = c["theta"]
    return c


def cmd_gif(film):
    """Kit-format GIF: clearance along the film, measured (fp) vs model, all 331 frames."""
    plt = WC.mpl()
    from PIL import Image
    c = _cache(); th = c["theta"]; fr = c["frames"]
    meas = [p[film] for p in c["prof"]["fp"]]; mod = [p[film] for p in c["prof"]["model"]]
    lo, hi, step = common_y(c)   # same vertical scale for all four films
    xmin = min(min(m[0].min(), o[0].min()) for m, o in zip(meas, mod)); xmax = max(max(m[0].max(), o[0].max()) for m, o in zip(meas, mod))
    fig, ax = plt.subplots(figsize=(4.8, 3.0))
    ax.axhline(0.0, color="#000000", lw=0.6)
    lm, = ax.plot([], [], color="#555555", lw=1.2, ls="--", label=f"모델 {WC.RPM} rpm")
    ls, = ax.plot([], [], color=WC.COLOUR[film], lw=1.6, label=LAB_FP)
    ax.set_xlim(xmin, xmax); ax.set_ylim(lo, hi)
    from matplotlib.ticker import MultipleLocator
    ax.yaxis.set_major_locator(MultipleLocator(step))
    ax.set_xlabel(WC.XLAB[film], fontsize=10); ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=10); ax.tick_params(labelsize=9)
    tt = ax.set_title(f"{WC.TITLE[film]}   θ = 000.0°   (bmp 000)", fontsize=9, pad=34)   # full text before the layout
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    frames = []
    for i in range(len(th)):
        lm.set_data(*mod[i]); ls.set_data(*meas[i])
        tt.set_text(f"{WC.TITLE[film]}   θ = {np.degrees(th[i]) % 360:5.1f}°   (bmp {int(fr[i]) + 1})")
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]).convert("P", palette=Image.ADAPTIVE, colors=64))
    plt.close(fig)
    frames[0].save(OUT / "gif" / f"film_profile_{film}.gif", save_all=True, append_images=frames[1:], duration=120, loop=0)
    n1 = int(np.ceil(360.0 / (360.0 * WC.RPM / 60.0 / 2000.0)))   # stills: first revolution only
    stills(f"film_profile_{film}", frames[:n1], [np.degrees(t) % 360 for t in th[:n1]], [int(x) + 1 for x in fr[:n1]])
    print("gif", film, len(frames))


def cmd_binned():
    """2 x 2 GIF over the crank angle (5 deg bins, median over ~10 revolutions): fp, previous ws, model."""
    plt = WC.mpl()
    from PIL import Image
    c = _cache(); th = np.degrees(c["theta"]) % 360; th_ref = np.degrees(c["theta_ref"]) % 360
    centres = np.arange(0, 360, 5) + 2.5
    style = {"model": dict(color="#333333", lw=1.2, ls="--"), "ws": dict(color="#9a9a9a", lw=1.1, ls=":"), "fp": dict(lw=1.8)}
    lab = {"model": f"모델 {WC.RPM} rpm", "ws": REF_LAB, "fp": LAB_FP}
    grids, B = {}, {v: {} for v in style}
    for f in WC.FILMS:
        xs = np.concatenate([p[f][0] for p in c["prof"]["fp"]])
        grids[f] = np.linspace(np.percentile(xs, 0.5), np.percentile(xs, 99.5), 121)
        for v in style:
            arr = np.full((len(centres), 121), np.nan)
            for k, cc in enumerate(centres):
                tv = th_ref if v == "ws" else th
                sel = np.where(np.abs(((tv - cc + 180) % 360) - 180) <= 2.5)[0]
                st = [np.interp(grids[f], *c["prof"][v][i][f], left=np.nan, right=np.nan) for i in sel]
                if st:
                    arr[k] = np.nanmedian(np.array(st), axis=0)
            B[v][f] = arr
    from matplotlib.ticker import MultipleLocator
    vals = np.concatenate([B[v][f].ravel() for v in B for f in WC.FILMS]); vals = vals[np.isfinite(vals)]
    step = 25.0 if np.percentile(vals, 99) - min(-10.0, np.percentile(vals, 1)) <= 200 else 50.0
    ylo = step * np.floor(min(-10.0, np.percentile(vals, 1) - 5) / step); yhi = step * np.ceil((np.percentile(vals, 99) + 5) / step)
    fig, axs = plt.subplots(2, 2, figsize=(8.6, 5.9)); lines = {}
    for ax, f in zip(axs.ravel(), WC.FILMS):
        ax.axhline(0, color="k", lw=0.6)
        for v in ("model", "ws", "fp"):
            st = dict(style[v]); st.setdefault("color", WC.COLOUR[f])
            lines[(f, v)], = ax.plot([], [], label=lab[v], **st)
        ax.set_xlim(grids[f][0], grids[f][-1]); ax.set_ylim(ylo, yhi); ax.yaxis.set_major_locator(MultipleLocator(step))   # one scale for all films
        ax.set_title(WC.TITLE[f], fontsize=9); ax.set_xlabel(WC.XLAB[f], fontsize=9); ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=9)
        ax.tick_params(labelsize=8)
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=1, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.995))
    sup = fig.text(0.5, 0.842, "", ha="center", fontsize=9.5)
    fig.tight_layout(rect=(0, 0, 1, 0.825))
    frames = []
    for k, cc in enumerate(centres):
        for f in WC.FILMS:
            for v in B:
                lines[(f, v)].set_data(grids[f], B[v][f][k])
        sup.set_text(f"{CASE_TXT}:  θ = {cc:5.1f}°  (5° 구간, 약 10회전 중앙값)")
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]).convert("P", palette=Image.ADAPTIVE, colors=64))
    plt.close(fig)
    frames[0].save(OUT / "gif" / "gap_map_compare.gif", save_all=True, append_images=frames[1:], duration=150, loop=0)
    stills("gap_map_compare", frames, list(centres), None)
    print("binned", len(frames))


def cmd_gif_cmp(film):
    """One film, all frames: this run (visible contour corrected to the record) vs no correction (2700 rpm template
    visible contour, o = 0; same flat-datum w(s) and poses) vs model."""
    plt = WC.mpl()
    from PIL import Image
    c = _cache(); th = c["theta"]; fr = c["frames"]
    orig = visible_offsets

    def zero(part):
        v = dict(orig(part)); v["o_arc"] = np.zeros_like(v["o_arc"]); v["o_flat"] = np.zeros_like(v["o_flat"]); return v
    globals()["visible_offsets"] = zero
    try:
        W0 = W_parts()
    finally:
        globals()["visible_offsets"] = orig
    shp0 = OUT / "data" / "r22_shape_no_correction.json"
    sh0 = WC.ws_shapes(W0); sh0["source"] = "2700 rpm template visible contour (no correction to this record) + flat-datum w(s)"
    shp0.write_text(json.dumps(sh0, indent=1), encoding="utf-8")
    sh0 = WC.load_ws_shape(shp0, W0)
    _, th_d, d = WC.load_dof(WC.WMAP)
    p0 = [WC.SH.profiles(float(t), dd, sh0)[film] for t, dd in zip(th_d, d)]
    meas = [p[film] for p in c["prof"]["fp"]]; mod = [p[film] for p in c["prof"]["model"]]
    lo, hi, step = common_y(c)   # same vertical scale as the other film GIFs
    xmin = min(m[0].min() for m in meas); xmax = max(m[0].max() for m in meas)
    fig, ax = plt.subplots(figsize=(5.2, 3.3))
    ax.axhline(0.0, color="#000000", lw=0.6)
    lm, = ax.plot([], [], color="#555555", lw=1.2, ls="--", label=f"모델 {WC.RPM} rpm")
    l0, = ax.plot([], [], color="#9a9a9a", lw=1.4, label="측정, 보정 없음 (2700 rpm 형판 보이는 윤곽 + 평면 기준 w(s))")
    ls, = ax.plot([], [], color=WC.COLOUR[film], lw=1.6, label="측정, 보정 있음 (이 기록 보이는 윤곽 + 평면 기준 w(s))")
    ax.set_xlim(xmin, xmax); ax.set_ylim(lo, hi)
    from matplotlib.ticker import MultipleLocator
    ax.yaxis.set_major_locator(MultipleLocator(step))
    ax.set_xlabel(WC.XLAB[film], fontsize=10); ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=10); ax.tick_params(labelsize=9)
    tt = ax.set_title(f"{WC.TITLE[film]}   θ = 000.0°   (bmp 000)", fontsize=9, pad=46)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1, frameon=False, fontsize=7.5)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    frames = []
    for i in range(len(th)):
        lm.set_data(*mod[i]); l0.set_data(*p0[i]); ls.set_data(*meas[i])
        tt.set_text(f"{WC.TITLE[film]}   θ = {np.degrees(th[i]) % 360:5.1f}°   (bmp {int(fr[i]) + 1})")
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]).convert("P", palette=Image.ADAPTIVE, colors=64))
    plt.close(fig)
    name = f"film_profile_{film}_correction_compare"
    frames[0].save(OUT / "gif" / f"{name}.gif", save_all=True, append_images=frames[1:], duration=120, loop=0)
    n1 = int(np.ceil(360.0 / (360.0 * WC.RPM / 60.0 / 2000.0)))
    stills(name, frames[:n1], [np.degrees(t) % 360 for t in th[:n1]], [int(x) + 1 for x in fr[:n1]])
    hmin = np.array([[m[1].min(), q[1].min()] for m, q in zip(meas, p0)])
    print("gif", name, len(frames), "min h median: corrected %.1f, no correction %.1f um" % tuple(np.median(hmin, axis=0)))


def cmd_png():
    """Min clearance vs crank angle (one PNG per film) from the cache, one vertical scale for all films."""
    plt = WC.mpl()
    from matplotlib.ticker import MultipleLocator
    c = _cache(); gaps = c["gaps"]
    tt = np.degrees(c["theta"]) % 360; tt_ref = np.degrees(c["theta_ref"]) % 360; o = np.argsort(tt)
    lo, hi, step = common_y(c, "gaps")
    lab = {"fp": "측정, 이 기록의 보이는 윤곽 + 평면 기준 w(s)", "ws": REF_LAB, "model": f"모델 {WC.RPM} rpm"}
    for f in WC.FILMS:
        fig, ax = plt.subplots(figsize=(6.4, 3.4)); ax.axhline(0, color="k", lw=0.6)
        ax.plot(tt_ref, [g[f + "_um"] for g in gaps["ws"]], ".", ms=1.8, color="#9a9a9a", alpha=0.6, label=lab["ws"])
        ax.plot(tt, [g[f + "_um"] for g in gaps["fp"]], ".", ms=2.6, color=WC.COLOUR[f], alpha=0.85, label=lab["fp"])
        ax.plot(tt[o], np.array([g[f + "_um"] for g in gaps["model"]])[o], color="#333333", lw=1.2, ls="--", label=lab["model"])
        ax.set_xlim(0, 360); ax.set_xticks(range(0, 361, 60)); ax.set_ylim(lo, hi); ax.yaxis.set_major_locator(MultipleLocator(step))
        ax.set_xlabel("크랭크각 θ (deg)", fontsize=10); ax.set_ylabel("최소 간극 (µm)", fontsize=10)
        ax.set_title(WC.TITLE[f].replace("간극", "최소 간극"), fontsize=10, pad=46)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1, frameon=False, fontsize=8, markerscale=3)
        fig.tight_layout(); fig.savefig(OUT / "png" / f"clearance_{f}.png", dpi=160); plt.close(fig)
    print("png", lo, hi, step)


def cmd_gif_no40(film="in_flat"):
    """One film, all frames: suction-bush visible contour WITHOUT the 40 um per-frame cut (BS_NO40) vs the run with it
    (cache) vs model. Shape saved as data/r22_shape_ws_flat_plate_no40.json."""
    plt = WC.mpl()
    from PIL import Image
    from matplotlib.ticker import MultipleLocator
    c = _cache(); th = c["theta"]; fr = c["frames"]
    os.environ["BS_NO40"] = "1"
    W1 = W_parts()
    shp1 = OUT / "data" / "r22_shape_ws_flat_plate_no40.json"
    sh1 = WC.ws_shapes(W1); sh1["source"] = "as r22_shape_ws_flat_plate.json, suction bush visible contour without the 40 um per-frame cut"
    shp1.write_text(json.dumps(sh1, indent=1), encoding="utf-8")
    sh1 = WC.load_ws_shape(shp1, W1)
    _, th_d, d = WC.load_dof(WC.WMAP)
    p1 = [WC.SH.profiles(float(t), dd, sh1)[film] for t, dd in zip(th_d, d)]
    g1 = [WC.SH.gaps(float(t), dd, sh1) for t, dd in zip(th_d, d)]
    old = [p[film] for p in c["prof"]["fp"]]; mod = [p[film] for p in c["prof"]["model"]]
    lo, hi, step = common_y(c)
    xmin = min(m[0].min() for m in old); xmax = max(m[0].max() for m in old)
    fig, ax = plt.subplots(figsize=(5.2, 3.3))
    ax.axhline(0.0, color="#000000", lw=0.6)
    lm, = ax.plot([], [], color="#555555", lw=1.2, ls="--", label=f"모델 {WC.RPM} rpm")
    l0, = ax.plot([], [], color="#9a9a9a", lw=1.4, label="측정, 이전 (흡입 부시 경계 40 µm 제약 있음)")
    l1, = ax.plot([], [], color=WC.COLOUR[film], lw=1.6, label="측정, 새 결과 (흡입 부시 경계 40 µm 제약 없음)")
    ax.set_xlim(xmin, xmax); ax.set_ylim(lo, hi); ax.yaxis.set_major_locator(MultipleLocator(step))
    ax.set_xlabel(WC.XLAB[film], fontsize=10); ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=10); ax.tick_params(labelsize=9)
    tt = ax.set_title(f"{WC.TITLE[film]}   θ = 000.0°   (bmp 000)", fontsize=9, pad=46)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1, frameon=False, fontsize=7.5)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    frames = []
    for i in range(len(th)):
        lm.set_data(*mod[i]); l0.set_data(*old[i]); l1.set_data(*p1[i])
        tt.set_text(f"{WC.TITLE[film]}   θ = {np.degrees(th[i]) % 360:5.1f}°   (bmp {int(fr[i]) + 1})")
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]).convert("P", palette=Image.ADAPTIVE, colors=64))
    plt.close(fig)
    name = f"film_profile_{film}_no40"
    frames[0].save(OUT / "gif" / f"{name}.gif", save_all=True, append_images=frames[1:], duration=120, loop=0)
    n1 = int(np.ceil(360.0 / (360.0 * WC.RPM / 60.0 / 2000.0)))
    stills(name, frames[:n1], [np.degrees(t) % 360 for t in th[:n1]], [int(x) + 1 for x in fr[:n1]])
    tt_ = np.degrees(th) % 360; centres = np.arange(0, 360, 5) + 2.5
    def summ(gg):
        a = np.array([q[film + "_um"] for q in gg]); b = np.array([np.median(a[np.abs(((tt_ - cc + 180) % 360) - 180) <= 2.5]) for cc in centres])
        return float(np.median(b)), float(100 * np.mean(b < 0)), float(b.min()), float(b.max())
    r = dict(no40=summ(g1), with40=summ(c["gaps"]["fp"]))
    (OUT / "data" / f"summary_{name}.json").write_text(json.dumps(r, indent=1), encoding="utf-8")
    print("gif", name, len(frames), r)


if __name__ == "__main__":
    # python ws_flatplate_case.py data | contour | binned | gif <film>
    cmd = sys.argv[1]
    if cmd == "gif":
        cmd_gif(sys.argv[2])
    elif cmd == "gif_cmp":
        cmd_gif_cmp(sys.argv[2])
    elif cmd == "gif_no40":
        cmd_gif_no40(sys.argv[2] if len(sys.argv) > 2 else "in_flat")
    else:
        {"data": cmd_data, "contour": cmd_contour, "binned": cmd_binned, "png": cmd_png}[cmd]()
