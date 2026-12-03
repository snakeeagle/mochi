"""PC2 45 Hz (2700 rpm) stable: curved-film clearances with the roller-groove chamfer MAP w(beta)
instead of the constant groove chamfer 0.066 mm (2026-11-27, user request).

Everything else is the final flat-plate case (`ws_flatplate_case.py`, RIG_CASE=45): the same 9-DOF
poses of the kit run, the bush true contour = this record's visible contour + flat-datum w(s), the
vane chamfer 0.085 mm. Only the groove changes:

    groove true radius  R_true(beta) = R_visible - w(beta)      (was R_visible - 0.066 mm)
    curved film         h_new = h_prev - (w(beta) - 0.066 mm)    at each film point

w(beta) = results/chamfer_profile/chamfer_map/roller/roller_chamfer_map.dat (roller frame:
chamber-side opening at
90 deg; zone "series A" = discharge land, used for the OUT film; "series B" = suction land, IN film).
A film point at world angle b (about the groove centre) sits at roller angle
beta = b - psi + 90 deg, psi = rotor orientation + dof[2] (the groove-axis/chamber-side direction in the kit,
`mochi.dynamics.rotor_land_interval`). The map is smoothed by a 1.25 deg running median and held
constant within 3 deg of each covered end (there the edge leaves the circle at the land end and w
rises steeply; not a chamfer reading). Flat films are unchanged.

    RIG_CASE=45 PYTHONPATH=src python scripts/ws_groove_map_case.py data
    RIG_CASE=45 PYTHONPATH=src python scripts/ws_groove_map_case.py gif in_curved     # and out_curved
    RIG_CASE=45 PYTHONPATH=src python scripts/ws_groove_map_case.py binned

Output -> results/chamfer_profile/PC2_45Hz_stable_ws_flat_plate_groove_wmap/
"""
from __future__ import annotations

import csv
import json
import os
import pickle
import sys
from pathlib import Path

import numpy as np

os.environ.setdefault("RIG_CASE", "45")
sys.path.insert(0, str(Path(__file__).resolve().parent))


def _load_rig_shape_consistency():
    """rig_shape_consistency loads the tracker edge pickle (~/ws_tmp/er45_wmap.pkl, a temporary file now
    gone) at import, but only its edge re-extraction needs it; the saved offsets_raw_w4.npz and template()
    used here do not. Load it with ER = None when the pickle is missing (the script itself unchanged)."""
    import types

    path = Path(__file__).resolve().parent / "rig_shape_consistency.py"
    src = path.read_text(encoding="utf-8")
    line = next(s for s in src.splitlines() if s.startswith("ER = pickle.load("))
    case = os.environ["RIG_CASE"]
    pkl = Path.home() / "ws_tmp" / ("er_wmap.pkl" if case == "60" else "er45_wmap.pkl")
    if pkl.exists():
        return
    mod = types.ModuleType("rig_shape_consistency")
    mod.__file__ = str(path)
    sys.modules["rig_shape_consistency"] = mod
    exec(compile(src.replace(line, "ER = None  # (edge pickle not needed here)"), str(path), "exec"), mod.__dict__)


import ws_case  # noqa: E402,F401  first: bench/mochi from field_kit/lib (rig_shape_consistency would put the repo's bench first)

_load_rig_shape_consistency()
import ws_flatplate_case as FP  # noqa: E402  (imports ws_case: kit lib on sys.path, SH._films wrapped)

WC = FP.WC
SH = WC.SH
_mpl = WC.mpl


def _mpl_kr():
    """ws_case.mpl asks for Liberation Serif / Noto Serif CJK, absent on this PC (Hangul drawn as boxes):
    Times New Roman + Malgun Gothic instead (also for the shared FP.cmd_binned)."""
    plt = _mpl()
    plt.rcParams.update({"font.family": ["Times New Roman", "Malgun Gothic"], "mathtext.fontset": "stix",
                         "axes.unicode_minus": False})
    return plt


WC.mpl = _mpl_kr
from mochi.dynamics import GROOVE_CHANNEL_HALF_RAD, GROOVE_MOUTH_HALF_RAD  # noqa: E402  (kit copy)
from mochi.geometry import prescribed_state  # noqa: E402
from bench.truth import GEOMETRY  # noqa: E402

PREV = FP.OUT  # the final flat-plate case of this record (groove 0.066 mm)
OUT = WC.CP / f"{PREV.name}_groove_wmap"
FP.OUT = OUT  # the shared GIF helpers (stills, binned, _cache) write here
MAP = WC.CP / "chamfer_map" / "roller" / "roller_chamfer_map.dat"
END_HOLD_DEG = 3.0
SMOOTH_BINS = 5
LAB_NEW = "측정, 그루브 모따기 w(β) 지도 (롤러 현미경)"
LAB_PREV = "측정, 그루브 모따기 0.066 mm 일정 (이전)"
FP.LAB_FP = LAB_NEW
FP.REF_LAB = LAB_PREV


def read_map():
    """{'A': (beta_deg, w_mm), 'B': ...} smoothed, with the end hold applied by groove_w()."""
    zones, cur = {}, None
    for line in MAP.read_text(encoding="utf-8").splitlines():
        if line.startswith("ZONE"):
            cur = line.split('T="series ')[1][0]
            zones[cur] = []
        elif cur and line.strip() and line[0] in "-0123456789":
            b, w = line.split()[:2]
            zones[cur].append((float(b), float(w)))
    out = {}
    for k, rows in zones.items():
        a = np.array(rows)
        a = a[np.argsort(a[:, 0])]
        w = FP.running_median(a[:, 1], SMOOTH_BINS)
        out[k] = (a[:, 0], w * 1e-3)
    return out


def groove_w(zone):
    b, w = zone
    lo, hi = b[0] + END_HOLD_DEG, b[-1] - END_HOLD_DEG
    return lambda beta: np.interp(np.clip(beta, lo, hi), b, w)


MAPS = read_map()
GW = {"BS": groove_w(MAPS["B"]), "BD": groove_w(MAPS["A"])}  # IN film = suction land (B), OUT = discharge (A)

_prev_films = SH._films


def _films(theta, dof, sh, n):
    psi = prescribed_state(GEOMETRY, theta).rotor_orientation_rad + dof[2]
    for name, side, face_c, bb, hc, s, hf, e, op in _prev_films(theta, dof, sh, n):
        if getattr(sh, "groove_w", None):
            key = "BS" if name == "in" else "BD"
            beta = (np.degrees(bb - psi) + 90.0 + 90.0) % 360.0 - 90.0  # roller frame, [-90, 270)
            hc = hc - 1e3 * (sh.groove_w[key](beta) - WC.GROOVE_W)
        yield name, side, face_c, bb, hc, s, hf, e, op


SH._films = _films


def cmd_data():
    plt = WC.mpl()
    for d in ("data", "png", "gif"):
        (OUT / d).mkdir(parents=True, exist_ok=True)
    W = FP.W_parts()
    shp = PREV / "data" / "r22_shape_ws_flat_plate.json"
    sh_prev = WC.load_ws_shape(shp, W)
    sh_new = WC.load_ws_shape(shp, W)
    sh_new.groove_w = GW
    WC.T.select_orbit(WC.RPM)
    fr, th, d = WC.load_dof(WC.WMAP)
    prof = {"fp": [SH.profiles(float(t), dd, sh_new) for t, dd in zip(th, d)],
            "ws": [SH.profiles(float(t), dd, sh_prev) for t, dd in zip(th, d)]}
    gaps = {"fp": [SH.gaps(float(t), dd, sh_new) for t, dd in zip(th, d)],
            "ws": [SH.gaps(float(t), dd, sh_prev) for t, dd in zip(th, d)]}
    mdof = [WC.T.model_dof(float(t), WC.RPM) for t in th]
    gaps["model"] = [WC.G.gaps(float(t), dd) for t, dd in zip(th, mdof)]
    prof["model"] = [WC.G.profiles(float(t), dd) for t, dd in zip(th, mdof)]
    pickle.dump(dict(theta=th, theta_ref=th, frames=fr, prof=prof, gaps=gaps), open(OUT / "data" / "_profiles.pkl", "wb"))
    # roller angle range the films actually used (check against the map coverage)
    used = {"BS": [], "BD": []}
    for t, dd in zip(th, d):
        psi = prescribed_state(GEOMETRY, float(t)).rotor_orientation_rad + dd[2]
        for name, _, _, bb, *_ in _prev_films(float(t), dd, sh_prev, 61):
            used["BS" if name == "in" else "BD"].append((np.degrees(bb - psi) + 180.0) % 360.0 - 90.0)
    used = {k: (float(np.min(np.concatenate(v))), float(np.max(np.concatenate(v)))) for k, v in used.items()}
    # groove w used
    for key, z, side_txt in (("BS", "B", "흡입 쪽 랜드 (IN 곡면 막)"), ("BD", "A", "토출 쪽 랜드 (OUT 곡면 막)")):
        b = np.arange(MAPS[z][0][0], MAPS[z][0][-1] + 0.01, 0.25)
        WC.write_dat(OUT / "data" / f"groove_w_used_{key}.dat", f"groove chamfer w used, {key}: raw map and used (smoothed, end hold)",
                     ["beta_roller_deg", "w_map_um", "w_used_um"],
                     [[x, float(np.interp(x, MAPS[z][0], MAPS[z][1]) * 1e3), float(GW[key](x) * 1e3)] for x in b], key)
        fig, ax = plt.subplots(figsize=(6.4, 3.2))
        ax.plot(b, np.interp(b, MAPS[z][0], MAPS[z][1]) * 1e3, "-", color="#bbbbbb", lw=0.9, label="지도 (1.25° 이동 중앙값)")
        ax.plot(b, GW[key](b) * 1e3, "-", color=WC.COLOUR["in_curved" if key == "BS" else "out_curved"], lw=1.6, label="계산에 쓴 값 (끝 3° 고정)")
        ax.axhline(WC.GROOVE_W * 1e3, color="#333333", lw=1.0, ls="--", label="이전: 0.066 mm 일정")
        ax.axvspan(*used[key], color="#e8f0fa", zorder=0, label="곡면 막이 쓴 각 범위")
        ax.set_xlabel("그루브 중심 둘레 각 β (deg, 롤러 좌표, 챔버 쪽 90°)", fontsize=9)
        ax.set_ylabel("모따기 폭 w (µm)", fontsize=9)
        ax.set_ylim(0, 150)
        ax.set_title(f"그루브 모따기 폭, {side_txt}", fontsize=10, pad=52)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, fontsize=8)
        fig.tight_layout()
        fig.savefig(OUT / "png" / f"groove_w_used_{key}.png", dpi=160)
        plt.close(fig)
    # per-frame minimum clearances
    names = ["frame", "theta_deg"] + [f"{f}_{v}_um" for f in WC.FILMS for v in ("fp", "ws", "model")]
    rows = [[int(fr[i]), float(np.degrees(th[i]) % 360)] + [gaps[v][i][f + "_um"] for f in WC.FILMS for v in ("fp", "ws", "model")]
            for i in range(len(th))]
    with open(OUT / "data" / "clearance_4.csv", "w", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh)
        wr.writerow(names)
        wr.writerows(rows)
    WC.write_dat(OUT / "data" / "clearance_4.dat",
                 f"min clearance per frame, {FP.CASE_TXT}: fp = groove w(beta) map; ws = groove 0.066 mm (previous final); model",
                 names, rows, f"{len(th)} frames")
    for f in ("in_curved", "out_curved"):
        rr = []
        for i in range(len(th)):
            x, h = prof["fp"][i][f]
            hp = np.interp(x, *prof["ws"][i][f])
            hm = np.interp(x, *prof["model"][i][f])
            rr += [[int(fr[i]), float(np.degrees(th[i]) % 360), a, b, c, e] for a, b, c, e in zip(x, h, hp, hm)]
        WC.write_dat(OUT / "data" / f"film_profile_{f}.dat", f"{WC.TITLE[f]} along the film: groove w map vs 0.066 mm vs model",
                     ["frame", "theta_deg", "beta_bush_deg", "h_groove_wmap_um", "h_groove_0p066_um", "h_model_um"], rr, f)
    tt = np.degrees(th) % 360
    o = np.argsort(tt)
    for f in ("in_curved", "out_curved"):
        fig, ax = plt.subplots(figsize=(6.4, 3.4))
        ax.axhline(0, color="k", lw=0.6)
        ax.plot(tt, [g[f + "_um"] for g in gaps["ws"]], ".", ms=1.8, color="#9a9a9a", alpha=0.6, label=LAB_PREV)
        ax.plot(tt, [g[f + "_um"] for g in gaps["fp"]], ".", ms=2.6, color=WC.COLOUR[f], alpha=0.85, label=LAB_NEW)
        ax.plot(tt[o], np.array([g[f + "_um"] for g in gaps["model"]])[o], color="#333333", lw=1.2, ls="--", label=f"모델 {WC.RPM} rpm")
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 60))
        ax.set_xlabel("크랭크각 θ (deg)", fontsize=10)
        ax.set_ylabel("최소 간극 (µm)", fontsize=10)
        ax.set_title(WC.TITLE[f].replace("간극", "최소 간극"), fontsize=10, pad=46)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1, frameon=False, fontsize=8, markerscale=3)
        fig.tight_layout()
        fig.savefig(OUT / "png" / f"clearance_{f}.png", dpi=160)
        plt.close(fig)
    centres = np.arange(0, 360, 5) + 2.5
    summ = {}
    for f in WC.FILMS:
        line = {}
        for v in ("fp", "ws", "model"):
            g = np.array([x[f + "_um"] for x in gaps[v]])
            b = np.array([np.median(g[np.abs(((tt - c + 180) % 360) - 180) <= 2.5]) for c in centres])
            line[v] = dict(median=float(np.median(b)), neg_pct=float(100 * np.mean(b < 0)), min=float(b.min()), max=float(b.max()))
        summ[f] = line
        print(f, " | ".join(f"{v}: med {q['median']:6.1f} neg {q['neg_pct']:3.0f}% [{q['min']:6.1f},{q['max']:6.1f}]" for v, q in line.items()))
    (OUT / "data" / "summary_numbers.json").write_text(json.dumps(dict(
        films=summ, labels=dict(fp=LAB_NEW, ws=LAB_PREV), roller_beta_used_deg=used,
        map_coverage_deg={k: (float(v[0][0]), float(v[0][-1])) for k, v in MAPS.items()},
        end_hold_deg=END_HOLD_DEG, smooth_bins=SMOOTH_BINS), indent=1, ensure_ascii=False), encoding="utf-8")
    print("roller beta used", used)


def cmd_gif(film):
    """Kit-format GIF along the curved film, all frames: groove w map, groove 0.066 mm, model."""
    plt = WC.mpl()
    from matplotlib.ticker import MultipleLocator
    from PIL import Image

    c = FP._cache()
    th, fr = c["theta"], c["frames"]
    meas = [p[film] for p in c["prof"]["fp"]]
    prev = [p[film] for p in c["prof"]["ws"]]
    mod = [p[film] for p in c["prof"]["model"]]
    lo, hi, step = FP.common_y(c)
    xmin = min(min(m[0].min(), o[0].min()) for m, o in zip(meas, mod))
    xmax = max(max(m[0].max(), o[0].max()) for m, o in zip(meas, mod))
    fig, ax = plt.subplots(figsize=(4.8, 3.2))
    ax.axhline(0.0, color="#000000", lw=0.6)
    lm, = ax.plot([], [], color="#555555", lw=1.2, ls="--", label=f"모델 {WC.RPM} rpm")
    lp, = ax.plot([], [], color="#9a9a9a", lw=1.1, ls=":", label=LAB_PREV)
    ls, = ax.plot([], [], color=WC.COLOUR[film], lw=1.6, label=LAB_NEW)
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(lo, hi)
    ax.yaxis.set_major_locator(MultipleLocator(step))
    ax.set_xlabel(WC.XLAB[film], fontsize=10)
    ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=10)
    ax.tick_params(labelsize=9)
    tt = ax.set_title(f"{WC.TITLE[film]}   θ = 000.0°   (bmp 000)", fontsize=9, pad=44)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    frames = []
    for i in range(len(th)):
        lm.set_data(*mod[i])
        lp.set_data(*prev[i])
        ls.set_data(*meas[i])
        tt.set_text(f"{WC.TITLE[film]}   θ = {np.degrees(th[i]) % 360:5.1f}°   (bmp {int(fr[i]) + 1})")
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]).convert("P", palette=Image.ADAPTIVE, colors=64))
    plt.close(fig)
    frames[0].save(OUT / "gif" / f"film_profile_{film}.gif", save_all=True, append_images=frames[1:], duration=120, loop=0)
    n1 = int(np.ceil(360.0 / (360.0 * WC.RPM / 60.0 / 2000.0)))  # stills: first revolution only
    FP.stills(f"film_profile_{film}", frames[:n1], [np.degrees(t) % 360 for t in th[:n1]], [int(x) + 1 for x in fr[:n1]])
    print("gif", film, len(frames))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "data"
    if cmd == "data":
        cmd_data()
    elif cmd == "gif":
        cmd_gif(sys.argv[2])
    elif cmd == "binned":
        FP.cmd_binned()
    else:
        raise SystemExit(f"unknown command {cmd}")
