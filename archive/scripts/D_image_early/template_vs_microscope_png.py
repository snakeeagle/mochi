"""Image overlay (no plot axes): the rig's 2700 RPM template (visible bush contour, r22_image_mean - 0.1 mm)
on the flat-datum microscope mosaic, together with the microscope visible edge (E_edge, median of all photos).

Template placement: rotation + translation only, scale fixed (both absolute), from flat_datum/vs_rig.json
('flat_datum' -> 'rigid'). Output: flat_datum/rebuild_<part>/<part>_template_vs_microscope.png
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFont
sys.path.insert(0, str(Path(__file__).resolve().parent))
import flat_datum_rebuild as RB  # noqa: E402
import bush_contour_merge as M  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FD = ROOT / "results/chamfer_profile/flat_datum"
FONT = "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
C_T = (255, 205, 0); C_M = (0, 200, 255)
NAME = {"Bush_suc": "흡입 부시", "Bush_dis": "토출 부시"}


def template_xy(part, x):
    m = M.model(part); V = m["poly"]
    th, tx, ty = x
    A = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    return V @ A.T + [tx, ty]


def edge_xy(part):
    a = np.loadtxt(FD / f"rebuild_{part}" / f"{part}_rebuilt_contour.dat", skiprows=3)
    return a[:, 3:5], a[:, 0]


def split(q, gap=0.1):
    """insert NaN rows where consecutive points are farther apart than gap (template arc / flat are separate pieces)."""
    d = np.r_[0, np.linalg.norm(np.diff(q, axis=0), axis=1)]
    out = []
    for p, g in zip(q, d):
        if g > gap:
            out.append([np.nan, np.nan])
        out.append(p)
    return np.array(out)


def main():
    vs = json.loads((FD / "vs_rig.json").read_text(encoding="utf-8"))
    for part in ("Bush_suc", "Bush_dis"):
        sg = 1.0 if part == "Bush_suc" else -1.0
        P, s, nrm, mk = RB.outline_s(sg)
        ph = RB.photos(part, "placement_flatdatum.json")
        img, cnt, lo, hi = RB.mosaic(part, ph, P)
        Tm = split(template_xy(part, vs[part]["flat_datum"]["rigid"]["x"])); Em, Es = edge_xy(part)
        rr = vs[part]["flat_datum"]["rigid"]
        to_px = lambda q, f: np.c_[(q[:, 0] - lo[0]) / RB.PX * f, (hi[1] - q[:, 1]) / RB.PX * f]

        def lines(dr, q, f, col, w, off=(0, 0)):
            seg = []
            for p in to_px(q, f):
                if np.all(np.isfinite(p)):
                    seg.append((p[0] - off[0], p[1] - off[1]))
                else:
                    if len(seg) > 1:
                        dr.line(seg, fill=col, width=w)
                    seg = []
            if len(seg) > 1:
                dr.line(seg, fill=col, width=w)

        # full view at 10 um/px
        fv = 0.5
        full = Image.fromarray(img).convert("RGB").resize((int(img.shape[1] * fv), int(img.shape[0] * fv)), Image.LANCZOS)
        d = ImageDraw.Draw(full)
        lines(d, Tm, fv, C_T, 2); lines(d, Em, fv, C_M, 2)
        # zoom windows (0.6 mm) at 1.25 um/px
        tree_s = s
        picks = dict(A=("위 모서리", 0.5 * (mk["arc_end"] + mk["fillet_hi_end"])), B=("원호 중앙", 0.5 * (mk["fillet_lo_end"] + mk["arc_end"])),
                     C=("평면 중앙", 0.5 * (mk["fillet_hi_end"] + mk["L"])), D=("아래 모서리", 0.5 * mk["fillet_lo_end"]))
        Z = 4; half = 0.3; tiles = []
        fs = ImageFont.truetype(FONT, 22); fb = ImageFont.truetype(FONT, 26); fl = ImageFont.truetype(FONT, 20)
        for key, (lab, sc) in picks.items():
            ok = np.isfinite(Em[:, 0]); c = Em[ok][int(np.argmin(np.abs(Es[ok] - sc)))]   # centre on the visible edge
            c0 = int((c[0] - half - lo[0]) / RB.PX); r0 = int((hi[1] - (c[1] + half)) / RB.PX); n = int(2 * half / RB.PX)
            crop = Image.fromarray(img[max(r0, 0): r0 + n, max(c0, 0): c0 + n]).convert("RGB").resize((n * Z, n * Z), Image.LANCZOS)
            dz = ImageDraw.Draw(crop)
            lines(dz, Tm, Z, C_T, 3, off=(c0 * Z, r0 * Z)); lines(dz, Em, Z, C_M, 3, off=(c0 * Z, r0 * Z))
            # scale bar 100 um
            L = int(0.1 / RB.PX * Z); y = n * Z - 30
            dz.rectangle([20, y - 4, 20 + L, y + 4], fill=(255, 255, 255)); dz.text((20, y - 36), "100 µm", fill=(255, 255, 255), font=fs)
            dz.rectangle([0, 0, 260, 40], fill=(0, 0, 0)); dz.text((10, 4), f"{key}  {lab}", fill=(255, 255, 255), font=fb)
            tiles.append(crop)
            # box on full view
            bx = [(c0) * fv, (r0) * fv, (c0 + n) * fv, (r0 + n) * fv]
            d.rectangle(bx, outline=(255, 80, 80), width=2); d.text((bx[2] + 4, bx[1]), key, fill=(255, 80, 80), font=fb)
        # scale bar 1 mm on full view
        L = int(1.0 / RB.PX * fv); y = full.height - 30
        d.rectangle([20, y - 4, 20 + L, y + 4], fill=(255, 255, 255)); d.text((20, y - 36), "1 mm", fill=(255, 255, 255), font=fs)
        tw = tiles[0].width
        head = 150
        W = full.width + 2 * tw + 30; H = max(full.height, 2 * tw + 10) + head
        can = Image.new("RGB", (W, H), (255, 255, 255)); can.paste(full, (0, head))
        for i, t in enumerate(tiles):
            can.paste(t, (full.width + 10 + (i % 2) * (tw + 10), head + (i // 2) * (tw + 10)))
        dc = ImageDraw.Draw(can)
        dc.text((10, 8), f"{NAME[part]}: 실험 형판(2700 RPM 보이는 윤곽) 대 현미경 보이는 외곽(E_edge)", fill=(0, 0, 0), font=fb)
        dc.text((10, 46), f"현미경 사진 {len(ph)}장 합성(평면 기준, 도면 배율). 형판은 회전·이동만 맞춤, 배율 고정. "
                          f"차이 중앙값(현미경 − 형판, + 바깥): 원호 {rr['arc_med_um']:+.1f} µm, 평면 {rr['flat_med_um']:+.1f} µm",
                fill=(60, 60, 60), font=fl)
        x = 10
        for col, txt in ((C_T, "실험 형판: 2700 RPM 수동 윤곽 44 프레임 평균 − 0.1 mm"), (C_M, "현미경 보이는 외곽: E_edge, 모든 사진의 중앙값")):
            dc.rectangle([x, 100, x + 40, 108], fill=col); dc.text((x + 50, 88), txt, fill=(0, 0, 0), font=fl)
            x += 70 + int(dc.textlength(txt, font=fl))
        out = FD / f"rebuild_{part}" / f"{part}_template_vs_microscope.png"
        can.save(out); print(out.relative_to(ROOT), can.size)


if __name__ == "__main__":
    main()
