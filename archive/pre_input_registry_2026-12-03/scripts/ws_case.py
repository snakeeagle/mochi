"""PC2 3600 rpm (stable pressure) clearances with the position-dependent chamfer width w(s)
from the manually placed microscope photos (2026-11-16).

Why the poses need no new tracking: every variant fits the same VISIBLE contour to the rig
images (true contour minus its inset = the rig's visible mean contour), so the 9 DOF of the
constant-w run (pc2_60Hz_stable/wmap, vane 0.085 / groove 0.066 mm) hold; only the true contour
behind the visible one changes:
  bush arc   R_true(p) = R_visible + w_arc(p)          (p = body-frame arc angle)
  bush flat  x_true(y) = x_visible(y) - w_flat(y)      (material at larger |x|)
  groove     R_true    = R_visible - 0.066 mm, vane half width 3.999 mm (true)
w(s) from results/chamfer_profile/merge_manual/<part>_w_of_s.csv (0.25 mm bins, median, gaps
interpolated, 3-bin running median). Curved film: the kit's h = (R_g - R_b) - e.n with R_b = R_b(p)
at each film point (bench.pipeline.shapes._films wrapped, field_kit/lib untouched).

    python scripts/ws_case.py data        # shapes, per-frame clearances and profiles, PNG plots
    python scripts/ws_case.py gif <film>  # kit-format GIF, measured w(s) vs model (in_curved ...)
    python scripts/ws_case.py binned      # 2 x 2 GIF over the crank angle, 4 variants + model
    python scripts/ws_case.py contour     # contour check PNGs on the rig frames
"""
from __future__ import annotations
import csv, json, pickle, shutil, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
KIT = ROOT / "field_kit"
sys.path.insert(0, str(KIT / "lib"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from bench import truth as T  # noqa: E402
from bench.pipeline import gap as G  # noqa: E402
from bench.pipeline import shapes as SH  # noqa: E402

CP = ROOT / "results" / "chamfer_profile"
RUN = CP / "pc2_60Hz_stable"
C01 = RUN / "c01" / "measure_331f_edges_C0.1_2"
WMAP = RUN / "wmap" / "measure_331f_edges_inset0.0850946-0.0663628-0.145807-0.126651_2"
SUM = CP / "PC2_60Hz_stable_ws"
CACHE = SUM / "data" / "_profiles.pkl"
RPM = 3600
FAC = np.array([1e3, 1e3, 1e6, 1e3, 1e3, 1e6, 1e3, 1e3, 1e6])
FILMS = ["in_curved", "in_flat", "out_curved", "out_flat"]
TITLE = {"in_curved": "흡입 부시 곡면 간극", "in_flat": "흡입 부시 평면 간극",
         "out_curved": "토출 부시 곡면 간극", "out_flat": "토출 부시 평면 간극"}
XLAB = {"in_curved": "β (deg, 마우스 쪽 +)", "in_flat": "s (mm, 마우스 쪽 +)",
        "out_curved": "β (deg, 마우스 쪽 +)", "out_flat": "s (mm, 마우스 쪽 +)"}
COLOUR = {"in_curved": "#2b6cb0", "in_flat": "#2b6cb0", "out_curved": "#c05a1a", "out_flat": "#c05a1a"}
VAR = {"c01": "측정, 모따기 일정 0.10 mm (키트 기본)", "wconst": "측정, 현미경 w 구간별 대표값",
       "ws": "측정, 현미경 w(s) 위치별", "model": f"모델 {RPM} rpm"}
VAR_STYLE = {"c01": dict(color="#9a9a9a", lw=1.0, ls=":"), "wconst": dict(color="#6b8e23", lw=1.1, ls="-."),
             "ws": dict(lw=1.8), "model": dict(color="#333333", lw=1.2, ls="--")}
VANE_W = 0.085  # vane flank chamfer (mm), microscope median
GROOVE_W = 0.066  # groove chamfer (mm), microscope median
SRC_SHAPE = KIT / "shapes" / "r22_image_mean.json"


def mpl():
    import warnings
    warnings.filterwarnings("ignore")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": ["Liberation Serif", "Noto Serif CJK JP"], "mathtext.fontset": "stix",
                         "axes.unicode_minus": False})
    return plt


# ---------- w(s) ----------
def w_of_s(part):
    import bush_contour_merge as M
    rows = list(csv.DictReader(open(CP / "merge_manual" / f"{part}_w_of_s.csv", encoding="utf-8")))
    s = np.array([float(r["s_mm"]) for r in rows]); w = np.array([float(r["w_mm"]) for r in rows])
    m = M.model(part)
    edges = np.arange(0, m["L"] + 0.25, 0.25); cen = 0.5 * (edges[1:] + edges[:-1])
    med = np.array([np.median(w[(s >= a) & (s < b)]) if ((s >= a) & (s < b)).sum() >= 5 else np.nan
                    for a, b in zip(edges[:-1], edges[1:])])
    ok = np.isfinite(med)
    filled = np.interp(cen, cen[ok], med[ok])
    sm = np.array([np.median(filled[max(0, i - 1): i + 2]) for i in range(len(filled))])
    # arc / flat parameterisation of the model contour
    b = json.loads(SRC_SHAPE.read_text(encoding="utf-8"))[{"Bush_suc": "BS", "Bush_dis": "BD"}[part]]
    R = b["R"] - 0.1
    fy = np.sort(np.array(b["flat_y"]))
    ph = np.linspace(np.arcsin(fy[0] / R), np.arcsin(fy[-1] / R), 900)
    s_arc = m["s"][:900]
    yy = np.linspace(fy[-1], fy[0], 600); s_flat = m["s"][900:]
    fs = lambda q: np.interp(q, cen, sm)
    warc = lambda p: fs(np.interp(p, ph, s_arc))
    wflat = lambda y: fs(np.interp(y, yy[::-1], s_flat[::-1]))
    return dict(cen=cen, raw=med, used=sm, warc=warc, wflat=wflat, s_arc_end=m["s_arc_end"], L=m["L"], R_vis=R,
                ph=ph, covered=ok)


def ws_shapes(W):
    src = json.loads(SRC_SHAPE.read_text(encoding="utf-8"))
    out = json.loads(json.dumps(src))
    for part, k in (("Bush_suc", "BS"), ("Bush_dis", "BD")):
        b = src[k]; w = W[part]
        fy = np.array(b["flat_y"]); fx = np.array(b["flat_x"])
        out[k]["flat_x"] = (fx + 0.1 - w["wflat"](fy)).tolist()
        p = np.radians(np.linspace(*b["arc_phi_deg"], 121))
        out[k]["R"] = float(b["R"] - 0.1 + np.median(w["warc"](p)))  # placeholder; per-angle via arc_w
        out[k]["arc_w"] = {"p_deg": np.degrees(p).tolist(), "w_mm": w["warc"](p).tolist(), "R_visible": b["R"] - 0.1}
        out[k]["flat_w_mm"] = w["wflat"](fy).tolist()
    for k in ("BS", "BD"):
        out["groove"][k]["R"] = src["groove"][k]["R"] + 0.1 - GROOVE_W
    out["visible_to_true_mm"] = {"bush": "w(s), merge_manual", "groove": GROOVE_W, "vane": VANE_W}
    out["source"] = src["source"] + "; true = visible + microscope w(s) from the manually placed photos (2026-11-16)"
    return out


def load_ws_shape(path, W):
    sh = SH.load(path)
    sh.warc = {"BS": (W["Bush_suc"]["R_vis"], W["Bush_suc"]["warc"]), "BD": (W["Bush_dis"]["R_vis"], W["Bush_dis"]["warc"])}
    return sh


_orig_films = SH._films


def _films(theta, dof, sh, n):
    for name, side, face_c, bb, hc, s, hf, e, op in _orig_films(theta, dof, sh, n):
        if hasattr(sh, "warc"):
            key = "BS" if name == "in" else "BD"
            Rv, f = sh.warc[key]
            p = bb - dof[5] if key == "BS" else np.pi + dof[8] - bb
            p = (p + np.pi) % (2 * np.pi) - np.pi
            hc = hc + 1e3 * (sh.bush[key]["R"] - (Rv + f(p)))
        yield name, side, face_c, bb, hc, s, hf, e, op


SH._films = _films


def load_dof(run):
    rows = list(csv.reader(open(Path(run) / "dof_9.csv", encoding="utf-8-sig")))
    d = np.array([[float(x) for x in r] for r in rows[1:] if r])
    return d[:, 0].astype(int), np.radians(d[:, 1]), d[:, 2:11] / FAC


def write_dat(path, title, names, rows, zone):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f'TITLE = "{title}"\nVARIABLES = ' + " ".join(f'"{n}"' for n in names) + f'\nZONE T="{zone}" I={len(rows)}\n')
        for r in rows:
            fh.write(" ".join(f"{v:.6g}" for v in r) + "\n")


# ---------- data ----------
def cmd_data():
    plt = mpl()
    for d in ("data", "gif", "png", "contour_rig", "contour_microscope"):
        (SUM / d).mkdir(parents=True, exist_ok=True)
    W = {p: w_of_s(p) for p in ("Bush_suc", "Bush_dis")}
    shp = SUM / "data" / "r22_image_mean_ws.json"
    shp.write_text(json.dumps(ws_shapes(W), indent=1), encoding="utf-8")
    for p, w in W.items():
        write_dat(SUM / "data" / f"w_of_s_{p}.dat", f"{p} chamfer width used (0.25 mm bins)",
                  ["s_mm", "w_bin_median_mm", "w_used_mm", "covered"],
                  [[a, b if np.isfinite(b) else -1, c, int(k)] for a, b, c, k in zip(w["cen"], w["raw"], w["used"], w["covered"])], p)
    T.select_orbit(RPM)
    fr, th0, d0 = load_dof(C01)
    fr1, th1, d1 = load_dof(WMAP)
    sh0 = SH.load(SRC_SHAPE)
    sh1 = SH.load(RUN / "wmap" / "r22_image_mean_wmap.json")
    sh2 = load_ws_shape(shp, W)
    var = {"c01": (th0, d0, sh0), "wconst": (th1, d1, sh1), "ws": (th1, d1, sh2)}
    gaps = {k: [SH.gaps(float(t), d, s) for t, d in zip(th, dd)] for k, (th, dd, s) in var.items()}
    prof = {k: [SH.profiles(float(t), d, s) for t, d in zip(th, dd)] for k, (th, dd, s) in var.items()}
    mdof = [T.model_dof(float(t), RPM) for t in th1]
    gaps["model"] = [G.gaps(float(t), d) for t, d in zip(th1, mdof)]
    prof["model"] = [G.profiles(float(t), d) for t, d in zip(th1, mdof)]
    pickle.dump(dict(theta={"c01": th0, "ws": th1}, frames=fr1, prof=prof, gaps=gaps), open(CACHE, "wb"))
    # tables
    names = ["frame", "theta_deg"] + [f"{f}_{v}_um" for f in FILMS for v in ("c01", "wconst", "ws", "model")]
    rows = [[int(fr1[i]), float(np.degrees(th1[i]) % 360)] + [gaps[v][i][f + "_um"] for f in FILMS for v in ("c01", "wconst", "ws", "model")]
            for i in range(len(th1))]
    with open(SUM / "data" / "clearance_4_compare.csv", "w", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh); wr.writerow(names); wr.writerows(rows)
    write_dat(SUM / "data" / "clearance_4_compare.dat", "min clearance per frame, PC2 3600 rpm stable: C0.1 / const w / w(s) / model", names, rows, "331 frames")
    for f in FILMS:
        coord = "beta_deg" if f.endswith("curved") else "s_mm"
        rr = []
        for i in range(len(th1)):
            x, h = prof["ws"][i][f]; hm = np.interp(x, *prof["model"][i][f])
            rr += [[int(fr1[i]), float(np.degrees(th1[i]) % 360), a, b, c] for a, b, c in zip(x, h, hm)]
        with open(SUM / "data" / f"film_profile_{f}_ws.csv", "w", newline="", encoding="utf-8") as fh:
            wr = csv.writer(fh); wr.writerow(["frame", "theta_deg", coord, "h_meas_ws_um", "h_model_um"]); wr.writerows(rr)
        write_dat(SUM / "data" / f"film_profile_{f}_ws.dat", f"{TITLE[f]} along the film, w(s) vs model {RPM} rpm",
                  ["frame", "theta_deg", coord, "h_meas_ws_um", "h_model_um"], rr, f)
    # min clearance vs crank angle, one plot per film
    for f in FILMS:
        fig, ax = plt.subplots(figsize=(6.4, 3.4))
        ax.axhline(0, color="k", lw=0.6)
        o = np.argsort(np.degrees(th1) % 360)
        for v in ("c01", "wconst", "ws"):
            th = np.degrees(var[v][0]) % 360
            st = dict(VAR_STYLE[v]); st.pop("ls", None); st.pop("lw", None)
            ax.plot(th, [g[f + "_um"] for g in gaps[v]], ".", ms=2.5 if v == "ws" else 1.8,
                    color=COLOUR[f] if v == "ws" else st.get("color"), alpha=0.8 if v == "ws" else 0.5, label=VAR[v])
        ax.plot((np.degrees(th1) % 360)[o], np.array([g[f + "_um"] for g in gaps["model"]])[o], **VAR_STYLE["model"], label=VAR["model"])
        ax.set_xlim(0, 360); ax.set_xticks(range(0, 361, 60))
        ax.set_xlabel("크랭크각 θ (deg)", fontsize=10); ax.set_ylabel("최소 간극 (µm)", fontsize=10)
        ax.set_title(TITLE[f].replace("간극", "최소 간극"), fontsize=10, pad=34)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, fontsize=8, markerscale=3)
        fig.tight_layout(); fig.savefig(SUM / "png" / f"clearance_{f}.png", dpi=160); plt.close(fig)
    # w(s) used
    for p, w in W.items():
        fig, ax = plt.subplots(figsize=(6.4, 3.0))
        ax.plot(w["cen"], 1e3 * w["raw"], ".", color="#999999", ms=4, label="0.25 mm 구간 중앙값")
        ax.plot(w["cen"], 1e3 * w["used"], "-", color="#c0392b", lw=1.6, label="계산에 쓴 w(s) (빈 구간 보간, 3구간 이동 중앙값)")
        ax.axvline(w["s_arc_end"], color="#999999", lw=0.8, ls="--")
        ax.text(w["s_arc_end"] / 2, 1.02, "원호", transform=ax.get_xaxis_transform(), ha="center", fontsize=9)
        ax.text((w["s_arc_end"] + w["L"]) / 2, 1.02, "평면", transform=ax.get_xaxis_transform(), ha="center", fontsize=9)
        ax.set_xlim(0, w["L"]); ax.set_ylim(0, None)
        ax.set_xlabel("윤곽 좌표 s (mm): 원호 아래 모서리 → 원호 → 평면 위 → 평면 아래", fontsize=9)
        ax.set_ylabel("모따기 띠 폭 w (µm)", fontsize=9)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.07), ncol=2, frameon=False, fontsize=8)
        fig.tight_layout(); fig.savefig(SUM / "png" / f"w_of_s_used_{p}.png", dpi=160); plt.close(fig)
    # summary numbers
    centres = np.arange(0, 360, 5) + 2.5
    out = {}
    for f in FILMS:
        line = {}
        for v in ("c01", "wconst", "ws", "model"):
            th = np.degrees(var[v][0] if v != "model" else th1) % 360
            g = np.array([x[f + "_um"] for x in gaps[v]])
            b = np.array([np.median(g[np.abs(((th - c + 180) % 360) - 180) <= 2.5]) for c in centres])
            line[v] = dict(median=float(np.median(b)), neg_pct=float(100 * np.mean(b < 0)), min=float(b.min()), max=float(b.max()))
        out[f] = line
        print(f, " | ".join(f"{v}: med {d['median']:6.1f} neg {d['neg_pct']:3.0f}% [{d['min']:6.1f},{d['max']:6.1f}]" for v, d in line.items()))
    (SUM / "data" / "summary_numbers.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


# ---------- kit-format GIF ----------
def cmd_gif(film):
    plt = mpl()
    from PIL import Image
    c = pickle.load(open(CACHE, "rb"))
    th = c["theta"]["ws"]; fr = c["frames"]
    meas = [p[film] for p in c["prof"]["ws"]]; mod = [p[film] for p in c["prof"]["model"]]
    allh = np.concatenate([np.r_[m[1], np.interp(m[0], *o)] for m, o in zip(meas, mod)])
    lo = min(-1.0, float(np.percentile(allh, 0.5))); hi = max(1.0, float(np.percentile(allh, 99.5))) * 1.05
    xmin = min(min(m[0].min(), o[0].min()) for m, o in zip(meas, mod)); xmax = max(max(m[0].max(), o[0].max()) for m, o in zip(meas, mod))
    fig, ax = plt.subplots(figsize=(4.6, 2.9))
    ax.axhline(0.0, color="#000000", lw=0.6)
    lm, = ax.plot([], [], color="#555555", lw=1.2, ls="--", label=VAR["model"])
    ls, = ax.plot([], [], color=COLOUR[film], lw=1.6, label="측정 (현미경 w(s))")
    ax.set_xlim(xmin, xmax); ax.set_ylim(lo, hi)
    ax.set_xlabel(XLAB[film], fontsize=10); ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=10); ax.tick_params(labelsize=9)
    tt = ax.set_title("", fontsize=9, pad=22)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, fontsize=8)
    fig.tight_layout()
    frames = []
    for i in range(len(th)):
        lm.set_data(*mod[i]); ls.set_data(*meas[i])
        tt.set_text(f"{TITLE[film]}   θ = {np.degrees(th[i]) % 360:5.1f}°   (프레임 {int(fr[i])})")
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]).convert("P", palette=Image.ADAPTIVE, colors=64))
    plt.close(fig)
    frames[0].save(SUM / "gif" / f"film_profile_{film}.gif", save_all=True, append_images=frames[1:], duration=120, loop=0)
    print("gif", film, len(frames))


# ---------- binned 2x2 ----------
def cmd_binned():
    plt = mpl()
    from PIL import Image
    c = pickle.load(open(CACHE, "rb"))
    centres = np.arange(0, 360, 5) + 2.5
    grids, B = {}, {}
    for v in ("c01", "wconst", "ws", "model"):
        th = np.degrees(c["theta"]["c01" if v == "c01" else "ws"]) % 360
        B[v] = {}
        for f in FILMS:
            if f not in grids:
                xs = np.concatenate([p[f][0] for p in c["prof"]["ws"]])
                grids[f] = np.linspace(np.percentile(xs, 0.5), np.percentile(xs, 99.5), 121)
            arr = np.full((len(centres), 121), np.nan)
            for k, cc in enumerate(centres):
                sel = np.where(np.abs(((th - cc + 180) % 360) - 180) <= 2.5)[0]
                st = [np.interp(grids[f], *c["prof"][v][i][f], left=np.nan, right=np.nan) for i in sel]
                if st:
                    arr[k] = np.nanmedian(np.array(st), axis=0)
            B[v][f] = arr
    lim = {}
    for f in FILMS:
        vals = np.concatenate([B[v][f].ravel() for v in B]); vals = vals[np.isfinite(vals)]
        lim[f] = (min(-10.0, np.percentile(vals, 1) - 5), np.percentile(vals, 99) + 5)
    fig, axs = plt.subplots(2, 2, figsize=(8.6, 5.9))
    lines = {}
    for ax, f in zip(axs.ravel(), FILMS):
        ax.axhline(0, color="k", lw=0.6)
        for v in ("model", "c01", "wconst", "ws"):
            st = dict(VAR_STYLE[v])
            if v == "ws":
                st["color"] = COLOUR[f]
            lines[(f, v)], = ax.plot([], [], label=VAR[v], **st)
        ax.set_xlim(grids[f][0], grids[f][-1]); ax.set_ylim(*lim[f])
        ax.set_title(TITLE[f], fontsize=9); ax.set_xlabel(XLAB[f], fontsize=9); ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=9)
        ax.tick_params(labelsize=8)
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=2, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.995))
    sup = fig.text(0.5, 0.872, "", ha="center", fontsize=9.5)
    fig.tight_layout(rect=(0, 0, 1, 0.855))
    frames = []
    for k, cc in enumerate(centres):
        for f in FILMS:
            for v in B:
                lines[(f, v)].set_data(grids[f], B[v][f][k])
        sup.set_text(f"Pressure condition 2, 3600 rpm, 압력 안정:  θ = {cc:5.1f}°  (5° 구간, 약 10회전 중앙값)")
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]).convert("P", palette=Image.ADAPTIVE, colors=64))
    plt.close(fig)
    frames[0].save(SUM / "gif" / "gap_map_compare.gif", save_all=True, append_images=frames[1:], duration=150, loop=0)
    print("binned", len(frames))


# ---------- contour check on rig frames ----------
def cmd_contour():
    from PIL import Image, ImageDraw, ImageFont
    from bench.truth import Pose, groove_centre_mm
    er = pickle.load(open(Path.home() / "ws_tmp" / "er_wmap.pkl", "rb"))
    lev = Path.home() / "ck_wmap"
    W = {p: w_of_s(p) for p in ("Bush_suc", "Bush_dis")}
    src = json.loads(SRC_SHAPE.read_text(encoding="utf-8"))
    vane_half = 0.5 * 7.998
    font = ImageFont.truetype("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc", 22)
    font_s = ImageFont.truetype("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc", 18)

    def bush_body(key, kind):
        b = src[key]; sgn = 1.0 if key == "BS" else -1.0; w = W["Bush_suc" if key == "BS" else "Bush_dis"]
        p = np.radians(np.linspace(*b["arc_phi_deg"], 241))
        Rv = b["R"] - 0.1
        R = {"vis": Rv, "c01": Rv + 0.1, "ws": Rv + w["warc"](p)}[kind]
        arc = np.c_[sgn * R * np.cos(p), R * np.sin(p)]
        fy = np.array(b["flat_y"]); o = np.argsort(-fy); fy = fy[o]; fxv = np.array(b["flat_x"])[o] + 0.1
        fx = {"vis": fxv, "c01": fxv - 0.1, "ws": fxv - w["wflat"](fy)}[kind]
        flat = np.c_[sgn * fx, fy]
        if arc[-1, 1] < arc[0, 1]:
            flat = flat[::-1]
        return arc, flat

    def groove_world(og, kind):
        out = []
        for key, (lo, hi) in (("BS", (-0.5 * np.pi, 0.5 * np.pi)), ("BD", (0.5 * np.pi, 1.5 * np.pi))):
            g = src["groove"][key]
            R = {"vis": g["R"] + 0.1, "c01": g["R"], "ws": g["R"] + 0.1 - GROOVE_W}[kind]
            a = np.linspace(lo, hi, 361)
            out.append(og + [g["dx"], g["dy"]] + R * np.c_[np.cos(a), np.sin(a)])
        return out

    targets = list(range(0, 360, 30))
    th = np.degrees(er["theta"]) % 360
    ks = [int(np.argmin(np.abs(((th[:34] - t + 180) % 360) - 180))) for t in targets]
    colours = {"vis": (255, 210, 63), "c01": (80, 200, 255), "ws": (255, 70, 70)}
    labels = {"vis": "보이는 경계 (맞춘 위치)", "c01": "실제 면, 모따기 0.10 mm 일정", "ws": "실제 면, 현미경 w(s)"}
    gif = []
    for k in ks:
        img = np.load(lev / f"lev_{k:04d}.npy")
        cam = er["cams"][k]; d = er["dof"][k]; t = er["theta"][k]
        poses = {"BS": Pose(d[5], d[3], d[4]), "BD": Pose(d[8], d[6], d[7])}
        og = groove_centre_mm(float(t), d)
        polys = {}
        for kind in ("vis", "c01", "ws"):
            pl = []
            for key in ("BS", "BD"):
                arc, flat = bush_body(key, kind)
                pl += [poses[key].to_world(arc), poses[key].to_world(flat)]
            pl += groove_world(og, kind)
            vx = vane_half - (VANE_W if kind == "vis" else 0.0) if kind != "c01" else vane_half
            if kind == "vis":
                vx = vane_half - VANE_W
            yv = np.linspace(og[1] + 6, og[1] + 30, 50)
            pl += [np.c_[np.full_like(yv, -vx), yv], np.c_[np.full_like(yv, vx), yv]]
            polys[kind] = [cam.to_pixel(q) for q in pl]
        allp = np.vstack([q for q in polys["vis"][:4]])
        c0, r0 = np.floor(allp.min(0) - 50).astype(int); c1, r1 = np.ceil(allp.max(0) + 50).astype(int)
        c0, r0 = max(c0, 0), max(r0, 0); c1, r1 = min(c1, img.shape[1]), min(r1, img.shape[0])
        S = 2
        crop = Image.fromarray(img[r0:r1, c0:c1]).convert("RGB").resize(((c1 - c0) * S, (r1 - r0) * S), Image.LANCZOS)
        dr = ImageDraw.Draw(crop)
        for kind in ("vis", "c01", "ws"):
            for q in polys[kind]:
                xy = [((x - c0 + 0.5) * S - 0.5, (y - r0 + 0.5) * S - 0.5) for x, y in q
                      if c0 - 5 <= x <= c1 + 5 and r0 - 5 <= y <= r1 + 5]
                if len(xy) > 1:
                    dr.line(xy, fill=colours[kind], width=1)
        head = 92
        canvas = Image.new("RGB", (crop.width, crop.height + head), "white")
        canvas.paste(crop, (0, head))
        dc = ImageDraw.Draw(canvas)
        dc.text((10, 6), f"PC2 3600 rpm 압력 안정 · 프레임 {k} · θ = {th[k]:.1f}° · 확대 ×{S}", fill="black", font=font)
        x = 10
        for kind in ("vis", "c01", "ws"):
            dc.line([(x, 60), (x + 34, 60)], fill=colours[kind], width=4)
            dc.text((x + 42, 47), labels[kind], fill="black", font=font_s); x += 60 + int(dc.textlength(labels[kind], font=font_s))
        canvas.save(SUM / "contour_rig" / f"theta_{int(round(th[k])):03d}_frame{k:03d}.png")
        gif.append(canvas.convert("P", palette=Image.ADAPTIVE, colors=128))
    w0 = min(g.width for g in gif); h0 = min(g.height for g in gif)
    gif = [g.crop((0, 0, w0, h0)) for g in gif]
    gif[0].save(SUM / "contour_rig" / "contour_rig_12angles.gif", save_all=True, append_images=gif[1:], duration=700, loop=0)
    # microscope contour checks
    dst = SUM / "contour_microscope"
    for f in (CP / "merge_manual").glob("*.png"):
        shutil.copy2(f, dst / f"manual_{f.name}")
    (dst / "photo_overlay").mkdir(exist_ok=True)
    for f in (CP / "fig" / "overlay").glob("Bush_*.png"):
        shutil.copy2(f, dst / "photo_overlay" / f.name)
    print("contour", ks)


if __name__ == "__main__":
    cmd = sys.argv[1]
    {"data": cmd_data, "binned": cmd_binned, "contour": cmd_contour}.get(cmd, lambda: cmd_gif(sys.argv[2]))()
