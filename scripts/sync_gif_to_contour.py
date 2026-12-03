"""Re-time the model-vs-rig film GIFs to the rig contour GIF (user, 2026-12-01: they ran out of sync).

The contour GIF on the bmp frames (``gif/bush_contour_on_bmp_1rev.gif``) shows the first revolution
(bmp 1..N) at its own frame time; the film GIFs show every frame (bmp 1..all) faster. Here each film
GIF keeps its frames 1..N (frame i = bmp i, as written by ws_flatplate_case / ws_groove_map_case /
ws_groove_map_gt7) and gets the contour GIF's frame time, so both start on bmp 1 and loop together.
Frames are copied, nothing is recomputed. Binned GIFs (gap_map_compare*, 5 deg crank bins) are not
frame based and are left alone.

    python scripts/sync_gif_to_contour.py

Writes <gif folder>/<name>_sync_1rev.gif next to each film GIF (originals kept).
"""
from __future__ import annotations

from pathlib import Path

from PIL import Image

CP = Path(__file__).resolve().parents[1] / "results" / "chamfer_profile"
CASES = {  # folder holding the film GIFs -> folder holding the contour GIF
    CP / "PC2_45Hz_stable_ws_flat_plate": CP / "PC2_45Hz_stable_ws_flat_plate",
    CP / "PC2_45Hz_stable_ws_flat_plate_groove_wmap": CP / "PC2_45Hz_stable_ws_flat_plate",
}


def frames_of(path: Path) -> list[Image.Image]:
    im = Image.open(path)
    out = []
    for i in range(im.n_frames):
        im.seek(i)
        out.append(im.convert("RGB"))
    return out


def main() -> None:
    for films, contour_dir in CASES.items():
        contour = Image.open(contour_dir / "gif" / "bush_contour_on_bmp_1rev.gif")
        n, dt = contour.n_frames, contour.info["duration"]
        for gif in sorted((films / "gif").glob("film_profile_*.gif")):
            if gif.stem.endswith("_sync_1rev"):
                continue
            fr = frames_of(gif)
            if len(fr) < n:
                print("skip (fewer frames than the contour GIF)", gif.name)
                continue
            keep = [f.convert("P", palette=Image.ADAPTIVE, colors=64) for f in fr[:n]]
            out = gif.with_name(gif.stem + "_sync_1rev.gif")
            keep[0].save(out, save_all=True, append_images=keep[1:], duration=dt, loop=0)
            print(f"{out.relative_to(CP)}: bmp 1-{n}, {dt} ms/frame (was {len(fr)} frames, "
                  f"{Image.open(gif).info['duration']} ms)")


if __name__ == "__main__":
    main()
