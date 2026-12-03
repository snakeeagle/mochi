"""Chamfer band width map w(s) from the USB-microscope photos (Component_profile/, 2026-11-13).

Band detection and per-point edges: scripts/chamfer_band.py (E_edge = steepest face->band step,
E_wall = steepest band->background step, w = E_wall - E_edge along the band normal).
Segment labels per chain: sliding circle fit over >= MIN_CHORD px: 'fillet' (R < 160 px),
'arc' (convex/concave by the side of the centre, 350 < R < 5000 px, sagitta >= 2 px), 'flat'.

Scale (um/px): the calibration photos (Component_profile/Cali) were taken at a different
magnification from the part photos (a USB microscope's magnification follows its focus), so each
part's scale comes from its own arc: s = R_visible / R_edge_px, R_visible the rig footage's
visible radius of the same part (field_kit/shapes/r22_image_mean.json R -/+ 0.1 mm) -- this puts
the microscope edges on the rig's visible-edge geometry. Parts without an arc take the median
part scale. The dot-grid scales are reported for comparison.

Outputs (results/chamfer_profile/): w_points.csv, w_summary.json, fig/<part>_w_s.png,
fig/overlay/<part>_<photo>.png, w_summary.dat (Tecplot).
"""
from __future__ import annotations
import csv, json, sys
from pathlib import Path
import numpy as np, cv2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import chamfer_band as B  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "Component_profile"
OUT = ROOT / "results" / "chamfer_profile"
SHAPE = ROOT / "field_kit" / "shapes" / "r22_image_mean.json"
PARTS = {"Bush_suc": ("arc_convex", "BS"), "Bush_dis": ("arc_convex", "BD"), "Roller": ("arc_concave", "groove"), "Vane": (None, None)}
MIN_CHORD = 120.0


def visible_radius_mm(part):
    d = json.loads(SHAPE.read_text(encoding="utf-8"))
    inset = d.get("visible_to_true_mm", 0.1)
    if part == "Bush_suc":
        return d["BS"]["R"] - inset
    if part == "Bush_dis":
        return d["BD"]["R"] - inset
    if part == "Roller":  # concave: visible edge lies inside the rotor material, at larger radius
        return 0.5 * (d["groove"]["BS"]["R"] + d["groove"]["BD"]["R"]) + inset
    return None


def label_chain(c):
    e = np.array([[p["ex"], p["ey"]] for p in c]); n = np.array([[p["nx"], p["ny"]] for p in c])
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(e, axis=0).T))]
    lab = np.array(["short"] * len(c), object); Rloc = np.full(len(c), np.nan)
    for i in range(len(c)):
        sel = np.abs(s - s[i]) <= MIN_CHORD / 2
        if np.ptp(s[sel]) < 0.8 * MIN_CHORD:
            continue
        o, R, _ = B.circfit(e[sel]); Rloc[i] = R
        chord = np.ptp(s[sel]); sag = R - np.sqrt(max(R * R - chord * chord / 4, 0)) if R > chord / 2 else np.inf
        if R < 160:
            lab[i] = "fillet"
        elif 350 < R < 5000 and sag >= 2.0:
            side = (o - e[i]) @ n[i]
            lab[i] = "arc_convex" if side < 0 else "arc_concave"
        else:
            lab[i] = "flat"
    # majority filter over +-5 points
    out = lab.copy()
    for i in range(len(c)):
        w = lab[max(0, i - 5): i + 6]; w = w[w != "short"]
        if len(w):
            v, k = np.unique(w, return_counts=True); out[i] = v[np.argmax(k)]
    return out, s, Rloc


def main():
    (OUT / "fig" / "overlay").mkdir(parents=True, exist_ok=True)
    rows, per_img = [], []
    for part, (arc_kind, _) in PARTS.items():
        for f in sorted((SRC / part).glob("*.jpg")):
            pts = B.analyse(f)
            chains = B.chain(pts)
            rec = dict(part=part, file=f.name, n_band=len(pts), n_ok=int(sum(p["ok"] for p in pts)), arcs=[])
            img = cv2.cvtColor(cv2.imread(str(f), 0), cv2.COLOR_GRAY2BGR)
            col = {"flat": (0, 200, 255), "arc_convex": (0, 255, 0), "arc_concave": (255, 160, 0), "fillet": (255, 0, 255), "short": (128, 128, 128)}
            for ci, c in enumerate(chains):
                lab, s, Rloc = label_chain(c)
                for kind in ("arc_convex", "arc_concave"):
                    idx = np.where(lab == kind)[0]
                    if len(idx) >= 20:
                        groups = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
                        for g in groups:
                            ee = np.array([[c[i]["ex"], c[i]["ey"]] for i in g]); ww = np.array([[c[i]["wx"], c[i]["wy"]] for i in g])
                            chord = float(np.hypot(*(ee[-1] - ee[0])))
                            if chord >= 150:
                                _, Re, re = B.circfit(ee); _, Rw, rw = B.circfit(ww)
                                rec["arcs"].append(dict(kind=kind, chord_px=chord, R_edge_px=float(Re), R_wall_px=float(Rw), rms_px=float(re.std()), n=len(g)))
                for i, p in enumerate(c):
                    rows.append(dict(part=part, file=f.name, chain=ci, i=i, s_px=float(s[i]), segment=lab[i],
                                     edge_x=p["ex"], edge_y=p["ey"], wall_x=p["wx"], wall_y=p["wy"], w_px=p["w_px"],
                                     I_face=p["Iface"], I_band=p["Imin"], I_bg=p["Ibg"]))
                    h, w = img.shape[:2]
                    for (x, y), cc in (((p["ex"], p["ey"]), col[lab[i]]), ((p["wx"], p["wy"]), (0, 0, 255))):
                        x, y = int(round(x)), int(round(y)); img[max(0, y - 1):y + 2, max(0, x - 1):x + 2] = cc
            cv2.imwrite(str(OUT / "fig" / "overlay" / f"{part}_{f.stem.replace(' ', '_').replace('(', '').replace(')', '')}.png"), img)
            per_img.append(rec)
    # ---- scale per part from its arcs
    scales = {}
    for part, (arc_kind, _) in PARTS.items():
        Rv = visible_radius_mm(part)
        arcs = [a for r in per_img if r["part"] == part for a in r["arcs"] if a["kind"] == arc_kind and a["chord_px"] >= 200]
        if Rv and arcs:
            wts = np.array([a["chord_px"] ** 2 for a in arcs]); Re = np.array([a["R_edge_px"] for a in arcs])
            Rm = float(np.sum(wts * Re) / wts.sum())
            sd = float(np.sqrt(np.sum(wts * (Re - Rm) ** 2) / wts.sum()))
            scales[part] = dict(um_px=1e3 * Rv / Rm, rel_sd=sd / Rm, n_arcs=len(arcs), R_edge_px=Rm, R_visible_mm=Rv)
    good = [v["um_px"] for v in scales.values()]
    med = float(np.median(good)) if good else 11.0
    spread = float(np.ptp(good) / med) if len(good) > 1 else 0.1
    for part in PARTS:
        if part not in scales:
            scales[part] = dict(um_px=med, rel_sd=max(spread, 0.05), n_arcs=0, note="median of the other parts' arc scales")
    # ---- summary per part and segment
    summ = {}
    for part in PARTS:
        s = scales[part]["um_px"]
        for seg in ("arc_convex", "arc_concave", "flat", "fillet"):
            wv = np.array([r["w_px"] for r in rows if r["part"] == part and r["segment"] == seg])
            nimg = len({r["file"] for r in rows if r["part"] == part and r["segment"] == seg})
            if len(wv) < 15 or nimg < 1:
                continue
            per = [np.median([r["w_px"] for r in rows if r["part"] == part and r["segment"] == seg and r["file"] == fn])
                   for fn in sorted({r["file"] for r in rows if r["part"] == part and r["segment"] == seg})]
            summ.setdefault(part, {})[seg] = dict(
                n_points=int(len(wv)), n_photos=nimg, w_med_px=float(np.median(wv)), w_p10_px=float(np.percentile(wv, 10)),
                w_p90_px=float(np.percentile(wv, 90)), photo_median_sd_px=float(np.std(per)) if len(per) > 1 else None,
                w_med_mm=float(np.median(wv) * s / 1e3), w_p10_mm=float(np.percentile(wv, 10) * s / 1e3), w_p90_mm=float(np.percentile(wv, 90) * s / 1e3))
    for r in rows:
        r["w_mm"] = r["w_px"] * scales[r["part"]]["um_px"] / 1e3
        r["s_mm"] = r["s_px"] * scales[r["part"]]["um_px"] / 1e3
    with open(OUT / "w_points.csv", "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
    res = dict(scales=scales, summary=summ, images=per_img,
               grid_scale_um_px={"pitch_400um": 400 / 51.70, "pitch_500um": 500 / 51.70},
               note="scale per part from arc curvature vs rig visible radius; grid photo magnification differs")
    (OUT / "w_summary.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    # Tecplot .dat
    with open(OUT / "w_points.dat", "w", encoding="utf-8") as fh:
        fh.write('TITLE = "chamfer band width w(s), USB microscope 2026-11-13"\nVARIABLES = "s_mm" "w_mm" "w_px" "photo" "segment"\n')
        segs = {"flat": 0, "arc_convex": 1, "arc_concave": 2, "fillet": 3, "short": 4}
        for part in PARTS:
            pr = [r for r in rows if r["part"] == part]
            if not pr: continue
            files = sorted({r["file"] for r in pr})
            fh.write(f'ZONE T="{part}" I={len(pr)}\n')
            for r in pr:
                fh.write(f"{r['s_mm']:.4f} {r['w_mm']:.5f} {r['w_px']:.3f} {files.index(r['file'])} {segs[r['segment']]}\n")
    return res, rows


def plots(res, rows):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams["font.family"] = "Times New Roman"
    colors = {"flat": "#d08c00", "arc_convex": "#2a9d3a", "arc_concave": "#1f6fb4", "fillet": "#b03fb0"}
    names = {"flat": "flat", "arc_convex": "arc (convex)", "arc_concave": "arc (concave)", "fillet": "fillet / corner"}
    for part in PARTS:
        pr = [r for r in rows if r["part"] == part and r["segment"] in colors]
        if not pr: continue
        files = sorted({r["file"] for r in pr})
        fig, ax = plt.subplots(figsize=(7.0, 3.2))
        off = 0.0; ticks = []
        for k, fn in enumerate(files):
            q = [r for r in pr if r["file"] == fn]
            smax = max(r["s_mm"] for r in q)
            for seg in colors:
                qq = [r for r in q if r["segment"] == seg]
                if qq:
                    ax.plot([off + r["s_mm"] for r in qq], [1e3 * r["w_mm"] for r in qq], ".", ms=2.5, color=colors[seg],
                            label=names[seg] if k == 0 or seg not in [l.get_label() for l in ax.lines] else None)
            ticks.append(off + smax / 2); off += smax + 0.4
            ax.axvline(off - 0.2, color="#cccccc", lw=0.6)
        h, l = ax.get_legend_handles_labels(); uniq = dict(zip(l, h))
        ax.legend(uniq.values(), uniq.keys(), loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4, frameon=False, fontsize=8)
        ax.set_xticks(ticks); ax.set_xticklabels([fn[13:21] for fn in files], rotation=60, fontsize=6)
        ax.set_xlabel("photo (local arc length along the edge in each photo)", fontsize=9)
        ax.set_ylabel(r"chamfer band width $w$ ($\mu$m)", fontsize=9)
        ax.set_ylim(0, None)
        fig.tight_layout(); fig.savefig(OUT / "fig" / f"{part}_w_s.png", dpi=160); plt.close(fig)


if __name__ == "__main__":
    res, rows = main(); plots(res, rows)
    print(json.dumps(res["scales"], indent=1, default=float))
    for part, d in res["summary"].items():
        for seg, v in d.items():
            print(f"{part:9s} {seg:12s} n={v['n_points']:4d} photos={v['n_photos']:2d} w_med={v['w_med_px']:.1f}px "
                  f"[{v['w_p10_px']:.1f},{v['w_p90_px']:.1f}] photoSD={v['photo_median_sd_px']} -> {1e3*v['w_med_mm']:.0f} um [{1e3*v['w_p10_mm']:.0f},{1e3*v['w_p90_mm']:.0f}]")
    for r in res["images"]:
        if r["arcs"]:
            print(r["part"], r["file"][13:21], [(a["kind"][4:], round(a["chord_px"]), round(a["R_edge_px"]), round(a["R_wall_px"])) for a in r["arcs"]])
