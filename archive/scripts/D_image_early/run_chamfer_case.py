"""Field-kit measurement of one rig record with the microscope chamfer widths (2026-11-13).

    python scripts/run_chamfer_case.py <case_dir> <out_root> {c01|wmap}

c01  : the kit's default (every inset C0.1, shapes/r22_image_mean.json) -- baseline.
wmap : insets from results/chamfer_profile/w_summary.json (vane flank, groove arc, bush arc and
       bush flat separately) and a shape file rebuilt from the same visible contours:
       true contour = visible contour + w (bush arc R - 0.1 + w_arc, flat_x + 0.1 - w_flat,
       groove R + 0.1 - w_groove). The bush outline is inset per segment (arc / flat), the
       kit's Bodies class only takes one inset per body, so it is wrapped here; field_kit/lib is
       not modified.
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
KIT = ROOT / "field_kit"
sys.path.insert(0, str(KIT / "lib"))

from bench import field as F  # noqa: E402
from bench.pipeline import edges as E  # noqa: E402
from bench.pipeline import shapes as SH  # noqa: E402

N_ARC = 181  # shapes.bush_outline: 181 arc vertices, then the flat


def wmap_values():
    d = json.loads((ROOT / "results" / "chamfer_profile" / "w_summary.json").read_text(encoding="utf-8"))["summary"]
    return dict(
        vane=d["Vane"]["flat"]["w_med_mm"],
        groove=d["Roller"]["arc_concave"]["w_med_mm"],
        BS_arc=d["Bush_suc"]["arc_convex"]["w_med_mm"], BS_flat=d["Bush_suc"]["flat"]["w_med_mm"],
        BD_arc=d["Bush_dis"]["arc_convex"]["w_med_mm"], BD_flat=d["Bush_dis"]["flat"]["w_med_mm"],
    )


def write_shapes(w, path):
    src = json.loads((KIT / "shapes" / "r22_image_mean.json").read_text(encoding="utf-8"))
    old = float(src.get("visible_to_true_mm", 0.1))
    out = json.loads(json.dumps(src))
    for b in ("BS", "BD"):
        out[b]["R"] = src[b]["R"] - old + w[f"{b}_arc"]
        out[b]["flat_x"] = [x + old - w[f"{b}_flat"] for x in src[b]["flat_x"]]
    for k in ("BS", "BD"):
        out["groove"][k]["R"] = src["groove"][k]["R"] + old - w["groove"]
    out["visible_to_true_mm"] = {k: v for k, v in w.items()}
    out["source"] = src["source"] + "; true = visible + microscope chamfer w (results/chamfer_profile, 2026-11-13)"
    Path(path).write_text(json.dumps(out, indent=1), encoding="utf-8")


def outline_seg(poly, step, n_arc, w_arc, w_flat):
    seg, ins = [], []
    m_tot = len(poly)
    for i, (a, b) in enumerate(zip(poly, np.roll(poly, -1, 0))):
        m = max(1, int(np.hypot(*(b - a)) / step))
        seg.append(a + (b - a) * np.linspace(0, 1, m, endpoint=False)[:, None])
        ins.append(np.full(m, w_arc if i < n_arc - 1 else w_flat))
    p = np.vstack(seg); ins = np.concatenate(ins)
    t = np.gradient(p, axis=0)
    n = np.c_[t[:, 1], -t[:, 0]]
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    n *= np.sign(np.sum((poly.mean(0) - p) * n, axis=1).mean())
    return p + ins[:, None] * n, n


def patch_bodies(w):
    orig = E.Bodies.__init__

    def init(self, inset, step=0.03, shapes=None):
        orig(self, inset, step, shapes)
        if shapes is not None:
            for b in ("BS", "BD"):
                self.bush[b] = outline_seg(SH.bush_outline(shapes, b), step, N_ARC, w[f"{b}_arc"], w[f"{b}_flat"])

    E.Bodies.__init__ = init


def main(case_dir, out_root, mode, rpm=3600):
    s = json.loads((KIT / "settings.json").read_text(encoding="utf-8"))
    out_root = Path(out_root); out_root.mkdir(parents=True, exist_ok=True)
    s["shape_file"] = str((KIT / "shapes" / "r22_image_mean.json").resolve())
    if mode == "wmap":
        w = wmap_values()
        sp = out_root / "r22_image_mean_wmap.json"
        write_shapes(w, sp)
        s["shape_file"] = str(sp.resolve())
        s["edge_inset_mm"] = {"vane": w["vane"], "groove": w["groove"], "suction_bush": w["BS_arc"], "discharge_bush": w["BD_arc"]}
        patch_bodies(w)
        print("w (mm):", json.dumps(w), flush=True)
    sfile = out_root / f"settings_{mode}.json"
    sfile.write_text(json.dumps(s, indent=1), encoding="utf-8")
    out = F.measure(Path(case_dir), out_root, sfile, rpm=rpm)
    print("OUT", out, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
