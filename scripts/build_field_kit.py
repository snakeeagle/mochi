"""Build / refresh the stand-alone field kit (``field_kit/``) from the repository.

The kit runs ``bench.field`` -- the same ``bench.pipeline`` the synthetic bench measures -- on a
laptop with Python only. Everything it imports is copied into ``field_kit/lib`` and listed with
its SHA-256 in ``field_kit/lib/MANIFEST.json``; ``tests/test_field_kit_sync.py`` fails as soon
as a repository source differs from the copy, so a pipeline change (e.g. a glare fix) cannot
reach the bench without reaching the kit: rerun this script and the test passes again.

    python scripts/build_field_kit.py            # refresh lib/ and the manifest
    python scripts/build_field_kit.py --sample   # also (re)render the sample BMP set
"""

from __future__ import annotations

import hashlib
import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
KIT = ROOT / "field_kit"
LIB = KIT / "lib"
# The model orbits the kit compares against: the R22 rig, POE VG32, one per test speed
# (bench.truth.MODEL_RPMS; made by scripts/predict_speed_sweep.py <rpm>).
MODEL_RPMS = (2700, 3600, 4800)
ORBITS = tuple(Path(f"results/cache/speed_sweep/orbit_{rpm}rpm.npz") for rpm in MODEL_RPMS)


def sources() -> dict[str, Path]:
    """kit-relative path (under lib/) -> repository file."""

    out = {}
    for p in sorted((ROOT / "bench").rglob("*.py")):
        out[p.relative_to(ROOT).as_posix()] = p
    for p in sorted((ROOT / "src" / "mochi").rglob("*.py")):
        out[p.relative_to(ROOT / "src").as_posix()] = p
    for orbit in ORBITS:
        out[orbit.as_posix()] = ROOT / orbit
    return out


def sha256(path: Path) -> str:
    """Content hash; line endings do not count (git stores LF, Windows tools write CRLF)."""

    data = path.read_bytes()
    if path.suffix != ".npz":
        data = data.replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def build() -> dict:
    if LIB.exists():
        shutil.rmtree(LIB)
    manifest = {}
    for rel, src in sources().items():
        dst = LIB / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        manifest[rel] = {"source": src.relative_to(ROOT).as_posix(), "sha256": sha256(src)}
    (LIB / "MANIFEST.json").write_text(json.dumps(manifest, indent=1), encoding="utf-8")
    return manifest


def sample(step_deg: float = 10.0) -> None:
    """A one-revolution synthetic recording (bench base view, 8-bit BMP) with its truth, for
    the kit's self test."""

    import numpy as np
    from PIL import Image

    sys.path[:0] = [str(ROOT), str(ROOT / "src")]
    from bench import truth as T
    from bench.pipeline import gap as G
    from bench.render import Camera, default_textures
    from bench.sensor import Sensor, expose

    folder = KIT / "sample_bmp"
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    frames = T.orbit_frames(step_deg)
    cam = Camera()
    tex = default_textures(uniform_albedo=0.6)
    sensor = Sensor(gap_albedo=0.6, void_albedo=0.0)
    rng = np.random.default_rng(1)
    rows = []
    for k, fr in enumerate(frames):
        img, _ = expose([fr], cam, tex, sensor, rng)
        Image.fromarray(np.clip(img, 0, 255).astype(np.uint8)).save(folder / f"frame_{k:04d}.bmp")
        g = G.gaps(fr.theta, fr.dof)
        rows.append(
            [k, float(np.degrees(fr.theta))]
            + [float(v * (1e3 if j % 3 != 2 else 1e6)) for j, v in enumerate(fr.dof)]
            + [g[n] for n in ("in_curved_um", "in_flat_um", "out_curved_um", "out_flat_um")]
        )
    names = (
        "frame theta_deg e_cx_um e_cy_um dphi_r_urad x_s_um y_s_um phi_s_urad x_d_um y_d_um "
        "phi_d_urad in_curved_um in_flat_um out_curved_um out_flat_um"
    ).split()
    with (KIT / "sample_truth.csv").open("w", encoding="utf-8") as fh:
        fh.write(",".join(names) + "\n")
        for r in rows:
            fh.write(",".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in r) + "\n")


def main(argv: list[str]) -> int:
    m = build()
    print(f"field_kit/lib: {len(m)} files, manifest written")
    if "--sample" in argv:
        sample()
        print("field_kit/sample_bmp: rendered")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
