"""Close-ups of the curved clearances in the frames where they come out negative, as a GIF.

    python scripts/negative_gap_gif.py <bmp case folder> <result case folder> [settings.json]

Repeats the kit's edges run (bench/field.py, same settings: the per-frame cameras are not saved
in a result folder) and, for every frame whose suction or discharge curved clearance is below
zero, crops the levelled image around the minimum-clearance point of both curved films (the
groove side arc and the bush arc there), enlarged ZOOM x. Drawn: true contours solid (groove
yellow, bush cyan), the edges the fit was placed on (true contour moved by the inset, 0.1 mm)
dotted, and the minimum-clearance line between the two arcs (red when negative). Text sits in a
strip above the images. Brightness is stretched per crop (1 - 99.5 percentile) for display only.
Writes neg_curved.gif, one PNG per frame and a Tecplot .dat of the clearances and points.
Optional 4th argument: a pickle file caching the run (``edge_run``).
"""

from __future__ import annotations

import pickle
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "src")]

from PIL import Image, ImageDraw, ImageFont  # noqa: E402

from bench import field as F  # noqa: E402
from bench import runs as R  # noqa: E402
from bench import truth as T  # noqa: E402
from bench.pipeline import edges as E  # noqa: E402
from bench.pipeline import shapes as SH  # noqa: E402

HALF = 70  # crop half size (px of the image)
ZOOM = 4
STRIP = 58
FILMS = (("in", "BS", "흡입"), ("out", "BD", "토출"))


def _stretch(a: np.ndarray) -> np.ndarray:
    lo, hi = np.percentile(a, [1.0, 99.5])
    return np.clip((a.astype(float) - lo) / max(hi - lo, 1.0) * 255.0, 0, 255).astype(np.uint8)


def _crop(img, cam, centre_mm, lines):
    """Enlarged crop about ``centre_mm`` with ``lines`` = [(world pts, colour, dotted, width)]."""

    h, w = img.shape
    c, r = cam.to_pixel(np.asarray(centre_mm)[None])[0]
    c, r = np.clip(c, HALF, w - HALF), np.clip(r, HALF, h - HALF)  # off the image: nearest crop
    c0, r0 = int(round(c)) - HALF, int(round(r)) - HALF
    pad = np.zeros((2 * HALF, 2 * HALF), img.dtype)
    ys, xs = slice(max(r0, 0), min(r0 + 2 * HALF, h)), slice(max(c0, 0), min(c0 + 2 * HALF, w))
    pad[ys.start - r0 : ys.stop - r0, xs.start - c0 : xs.stop - c0] = img[ys, xs]
    im = Image.fromarray(_stretch(pad)).resize((2 * HALF * ZOOM,) * 2, Image.NEAREST).convert("RGB")
    dr = ImageDraw.Draw(im)
    for pts, col, dotted, wd in lines:
        px = (cam.to_pixel(pts) - [c0, r0] + 0.5) * ZOOM
        inside = (px > -50).all(1) & (px < 2 * HALF * ZOOM + 50).all(1)
        px = px[inside]
        if len(px) < 2:
            continue
        if dotted:
            for p in px[::2]:
                dr.ellipse([p[0] - 1, p[1] - 1, p[0] + 1, p[1] + 1], fill=col)
        else:
            dr.line([tuple(p) for p in px], fill=col, width=wd)
    return im


def edge_run(bmp: Path, sp: Path, cache: Path | None = None):
    """The kit's edges run on a case folder (crank mode nominal, measured shapes), as
    bench/field.py does it; ``cache``: a pickle of the result, written once and read after.
    Returns settings, frame files, images, the EdgeResult, the shapes and the insets."""

    s = F.load_settings(sp, bmp)
    if s.get("shape_file") and not Path(s["shape_file"]).is_absolute():
        s["shape_file"] = str(sp.resolve().parent / s["shape_file"])
    rpm = F.rpm_of(bmp)
    files = F.frame_files(bmp, s)
    images = [F.read_frame(p, s) for p in files]
    sh = SH.load(Path(s["shape_file"]))
    inset = dict(E.DEFAULT_INSET_MM, **(s.get("edge_inset_mm") or {}))
    if cache is not None and cache.exists():
        er = pickle.loads(cache.read_bytes())
    else:
        T.select_orbit(F._case_rpm(s, rpm))
        cam, seed, _, vane = F.vane_registration(images, s, rpm, nominal=True)
        er = E.run(
            images,
            cam,
            vane.tilt_deg,
            (vane.left_px, vane.right_px),
            seed,
            inset,
            nominal=True,
            shapes=sh,
        )
        if cache is not None:
            cache.write_bytes(pickle.dumps(er))
    return s, files, images, er, sh, inset


def main(argv: list[str]) -> int:
    bmp, res = Path(argv[0]), Path(argv[1])
    sp = Path(argv[2]) if len(argv) > 2 else ROOT / "field_kit" / "settings.json"
    t0 = time.time()
    cache = Path(argv[3]) if len(argv) > 3 else None  # pickle of the run, to redo the drawing
    s, files, images, er, sh, inset = edge_run(bmp, sp, cache)
    rpm = F.rpm_of(bmp)
    bodies = E.Bodies(inset, shapes=sh)
    lev = E.level(images, er.tilts)
    out = R.new_dir(res, R.name("neg_curved_gif", len(files), "edges", R.inset_tag(inset)))
    try:
        font = ImageFont.truetype("malgun.ttf", 20)
    except OSError:
        font = ImageFont.load_default()

    tab, gif = [], []
    for k, (th, d) in enumerate(zip(er.theta, er.dof, strict=True)):
        g = SH.gaps(float(th), d, sh)
        if min(g["in_curved_um"], g["out_curved_um"]) >= 0:
            continue
        og = T.groove_centre_mm(float(th), d)
        films = {name: (bb, hc) for name, _, _, bb, hc, *_ in SH._films(float(th), d, sh, 241)}
        poses = {"BS": T.Pose(d[5], d[3], d[4]), "BD": T.Pose(d[8], d[6], d[7])}
        crops, row = [], [k + 1, float(np.degrees(th) % 360)]
        for name, key, _ in FILMS:
            bb, hc = films[name]
            j = int(np.argmin(hc))
            n = np.array([np.cos(bb[j]), np.sin(bb[j])])
            gs = sh.groove[key]
            pg = og + np.array([gs["dx"], gs["dy"]]) + gs["R"] * n
            pb = d[[3, 4] if key == "BS" else [6, 7]] + sh.bush[key]["R"] * n
            a = np.linspace(0, 2 * np.pi, 1441)
            garc = og + np.array([gs["dx"], gs["dy"]]) + gs["R"] * np.c_[np.cos(a), np.sin(a)]
            bo = SH.bush_outline(sh, key)
            gi, _ = bodies.groove_world(og)
            gi = gi[bodies.groove_side[key]]
            bi, _ = bodies.bush_world(key, poses[key])
            neg = hc[j] < 0
            # the part of the film whose bush arc point lies in the image
            nb = np.c_[np.cos(bb), np.sin(bb)]
            pv = er.cams[k].to_pixel(d[[3, 4] if key == "BS" else [6, 7]] + sh.bush[key]["R"] * nb)
            hh, ww = lev[k].shape
            vis = (pv[:, 0] > 5) & (pv[:, 0] < ww - 6) & (pv[:, 1] > 5) & (pv[:, 1] < hh - 6)
            in_view = bool(vis[j])
            vmin = float(hc[vis].min()) if vis.any() else float("nan")
            mid = 0.5 * (pg + pb)
            crops.append(
                _crop(
                    lev[k],
                    er.cams[k],
                    mid,
                    [
                        (garc, (255, 220, 0), False, 2),
                        (poses[key].to_world(np.vstack([bo, bo[:1]])), (0, 220, 255), False, 2),
                        (gi, (255, 220, 0), True, 1),
                        (bi, (0, 220, 255), True, 1),
                        (
                            np.vstack([pg - 0.15 * n, pb + 0.15 * n]),
                            (255, 40, 40) if neg else (60, 255, 60),
                            False,
                            2,
                        ),
                    ],
                )
            )
            row += [float(hc[j]), float(np.degrees(bb[j])), *map(float, pg), *map(float, pb)]
            row += [int(in_view), vmin]
        tab.append(row)
        wc = 2 * HALF * ZOOM
        canvas = Image.new("RGB", (2 * wc + 12, wc + STRIP), "white")
        dr = ImageDraw.Draw(canvas)
        for i, ((_, _, lab), im) in enumerate(zip(FILMS, crops, strict=True)):
            x = i * (wc + 12)
            canvas.paste(im, (x, STRIP))
            v, iv, vm = row[2 + 8 * i], row[8 + 8 * i], row[9 + 8 * i]
            dr.text(
                (x + 6, 30),
                f"{lab} 곡면 최소 간극 {v:+.1f} µm"
                + ("" if iv else f" (영상 밖; 보이는 구간 최소 {vm:+.1f})"),
                font=font,
                fill=(200, 0, 0) if v < 0 else (0, 120, 0),
            )
        dr.text(
            (6, 4),
            f"frame {k + 1} ({files[k].name})   crank angle {row[1]:.1f}°   "
            f"crop {2 * HALF} px = {2 * HALF * er.cam.scale_mm:.2f} mm",
            font=font,
            fill="black",
        )
        canvas.save(out / f"neg_{k + 1:03d}.png")
        gif.append(canvas.resize((canvas.width // 2, canvas.height // 2), Image.LANCZOS))
    gif[0].save(out / "neg_curved.gif", save_all=True, append_images=gif[1:], duration=250, loop=0)
    legend = Image.new("RGB", (760, 170), "white")
    dr = ImageDraw.Draw(legend)
    for i, (col, txt, dot) in enumerate(
        [
            ((255, 220, 0), "그루브 원호, 실제 윤곽 (보이는 경계 + 0.1 mm)", False),
            ((255, 220, 0), "그루브 원호, 맞춤에 쓴 경계 (보이는 경계)", True),
            ((0, 220, 255), "부시 윤곽, 실제 / 맞춤 경계 (같은 규칙)", False),
            ((255, 40, 40), "최소 간극 위치 (음수: 두 실제 윤곽이 겹침)", False),
        ]
    ):
        y = 18 + 36 * i
        if dot:
            for x in range(10, 70, 6):
                dr.ellipse([x - 1, y - 1, x + 1, y + 1], fill=col)
        else:
            dr.rectangle([10, y - 4, 70, y + 4], fill=(40, 40, 40))
            dr.line([(10, y), (70, y)], fill=col, width=3)
        dr.text((84, y - 12), txt, font=font, fill="black")
    legend.save(out / "legend.png")
    F._write_table(
        out / "neg_curved",
        "Frames with a negative curved clearance: minimum clearance (um), its angle beta_world "
        "(deg), the groove / bush arc points there (world mm), whether that point is in the image "
        "and the minimum over the part of the film in the image (um); suction then discharge",
        ["frame", "theta_deg"]
        + [
            f"{f}_{c}"
            for f in ("in", "out")
            for c in (
                "curved_um",
                "beta_deg",
                "groove_x_mm",
                "groove_y_mm",
                "bush_x_mm",
                "bush_y_mm",
                "min_in_view",
                "visible_min_um",
            )
        ],
        tab,
    )
    R.record(
        out,
        "neg_curved_gif",
        t0,
        {"rpm": rpm},
        s,
        frames=len(tab),
        note=f"곡면 간극 음수 프레임 {len(tab)}/{len(files)}장 확대 GIF",
    )
    print(f"{len(tab)} of {len(files)} frames; wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
