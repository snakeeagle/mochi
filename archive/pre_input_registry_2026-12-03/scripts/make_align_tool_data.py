"""Data for the manual bush-photo alignment tool (tools/bush_align/index.html), 2026-11-16.

Writes tools/bush_align/align_data.js (a script, so the page works from file:// without a server):
per part the visible contour model (bush_contour_merge.model, mm, body frame: arc centre at the
origin, flat at +x), its contour coordinate s, and per photo the automatic placement
(results/chamfer_profile/merge/placement.json) and the detected chamfer points in pixels
(E_edge x, y, E_wall x, y, segment code 0 flat / 1 arc convex / 2 arc concave / 3 fillet / 4 short).
Photo -> model: [x, y] = sc * Rot(theta) [flip * u, -v] + t (sc in mm/px), as in the merge script.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import chamfer_band as B  # noqa: E402
import chamfer_w_map as W  # noqa: E402
import bush_contour_merge as M  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
TOOL = ROOT / "tools" / "bush_align"
SEG = {"flat": 0, "arc_convex": 1, "arc_concave": 2, "fillet": 3, "short": 4}


def main():
    TOOL.mkdir(parents=True, exist_ok=True)
    pl = json.loads((ROOT / "results" / "chamfer_profile" / "merge" / "placement.json").read_text(encoding="utf-8"))
    out = {"generated": time.strftime("%Y-%m-%d %H:%M"), "image_size": [640, 480], "parts": {}}
    for part in M.KEY:
        m = M.model(part)
        auto = {p["file"]: p for p in pl.get(part, [])}
        photos = []
        for f in sorted((ROOT / "Component_profile" / part).glob("*.jpg")):
            pts = B.analyse(f)
            edges = []
            for c in B.chain(pts):
                lab, _, _ = W.label_chain(c)
                for p, l in zip(c, lab):
                    edges.append([round(p["ex"], 2), round(p["ey"], 2), round(p["wx"], 2), round(p["wy"], 2), SEG[l]])
            a = auto.get(f.name, {})
            photos.append(dict(
                file=f.name, src=f"../../Component_profile/{part}/{f.name}", edges=edges,
                auto=dict(placed=bool(a.get("placed")), scale_um_px=float(a.get("scale_um_px", 11.2)),
                          theta_rad=float(a.get("theta_rad", 0.0)), t=list(a.get("t", [0.0, 0.0])), flip=1)))
            print(part, f.name, len(edges), flush=True)
        out["parts"][part] = dict(poly=np.round(m["poly"], 5).tolist(), s=np.round(m["s"], 4).tolist(),
                                  s_arc_end=m["s_arc_end"], L=m["L"], R_visible=m["R"], photos=photos)
    (TOOL / "align_data.js").write_text("window.ALIGN_DATA = " + json.dumps(out) + ";\n", encoding="utf-8")


if __name__ == "__main__":
    main()
