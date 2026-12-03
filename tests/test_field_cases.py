"""Field kit case folders: <condition>/<rpm>rpm (or <rpm>rpm), "2700 RPM" spelling, filters,
and the case-folder settings override."""

from __future__ import annotations

import json
import struct
import zipfile

import numpy as np

from bench import field as F
from bench import manual as M


def _images(folder, n=3):
    folder.mkdir(parents=True, exist_ok=True)
    for k in range(n):
        (folder / f"f{k:03d}.bmp").write_bytes(b"")


def test_case_folders(tmp_path):
    for p in ("SEER_A/4800rpm", "SEER_A/2700rpm", "제품압력/2700 RPM", "3600rpm"):
        _images(tmp_path / p)
    (tmp_path / "SEER_A/notes").mkdir(parents=True)  # no images: not a case
    _images(tmp_path / "제품압력/50 Hz 3000 RPM/압력 안정/ten_cycle_bmp")  # nested, Hz + rpm
    _images(tmp_path / "SEER_A/30Hz (1800 rpm)/bmp")
    _images(tmp_path / "SEER_A/45Hz/bmp")  # Hz only: 60 f
    _images(tmp_path / "SEER_A/no speed")  # skipped
    got = [(c, r, p.name) for c, r, p in F.case_folders(tmp_path)]
    assert got == [
        ("", 3600, "3600rpm"),
        ("SEER_A/30Hz (1800 rpm)", 1800, "bmp"),
        ("SEER_A/45Hz", 2700, "bmp"),
        ("SEER_A", 2700, "2700rpm"),
        ("SEER_A", 4800, "4800rpm"),
        ("제품압력/50 Hz 3000 RPM/압력 안정", 3000, "ten_cycle_bmp"),  # natural order: 50 < 2700
        ("제품압력", 2700, "2700 RPM"),
    ]
    assert [r for _, r, _ in F.case_folders(tmp_path, ["2700"])] == [2700, 2700, 2700]
    assert [c for c, _, _ in F.case_folders(tmp_path, ["제품압력"])] == [
        "제품압력/50 Hz 3000 RPM/압력 안정",
        "제품압력",
    ]
    # results: a case folder is one holding runs.txt
    (tmp_path / "res/A/2700 RPM").mkdir(parents=True)
    (tmp_path / "res/A/2700 RPM/runs.txt").write_text("", encoding="utf-8")
    assert [(c, r) for c, r, _ in F.case_folders(tmp_path / "res", results=True)] == [("A", 2700)]


def test_frame_rate_from_cihx(tmp_path):
    case = tmp_path / "45Hz 2700 RPM"
    case.mkdir()
    (case / "x.cihx").write_bytes(b"!!! CIHX\0<cih><recordRate>2000</recordRate></cih>")
    kit = tmp_path / "settings.json"
    kit.write_text(json.dumps({"frame_rate_fps": 2500}), encoding="utf-8")
    assert F.load_settings(kit, case)["frame_rate_fps"] == 2000
    (case / "settings.json").write_text(json.dumps({"frame_rate_fps": 1000}), encoding="utf-8")
    assert F.load_settings(kit, case)["frame_rate_fps"] == 1000  # the case settings win


def test_case_settings_override(tmp_path):
    kit = tmp_path / "settings.json"
    kit.write_text(json.dumps({"frame_rate_fps": 2500, "tracker": "edges"}), encoding="utf-8")
    case = tmp_path / "2700 RPM"
    case.mkdir()
    (case / "settings.json").write_text(json.dumps({"frame_rate_fps": 2000}), encoding="utf-8")
    s = F.load_settings(kit, case)
    assert s["frame_rate_fps"] == 2000 and s["tracker"] == "edges" and s["compare_model"] is True


def _point_roi(xy: np.ndarray, frames: np.ndarray) -> bytes:
    """A minimal ImageJ multi-point ROI with sub-pixel coordinates and per-point positions."""

    n = len(xy)
    hdr = bytearray(64)
    hdr[0:4] = b"Iout"
    struct.pack_into(">h", hdr, 4, 228)
    hdr[6] = 10  # point
    struct.pack_into(">hhhh", hdr, 8, 0, 0, 100, 100)
    struct.pack_into(">H", hdr, 16, n)
    struct.pack_into(">H", hdr, 50, 128)  # sub-pixel
    body = bytes(4 * n)  # integer coordinates (unused with sub-pixel)
    body += xy[:, 0].astype(">f4").tobytes() + xy[:, 1].astype(">f4").tobytes()
    counters = (frames.astype(np.int64) << 8).astype(">i4").tobytes()
    h2 = 64 + len(body) + len(counters)
    struct.pack_into(">i", hdr, 60, h2)
    header2 = bytearray(64)
    struct.pack_into(">i", header2, 48, 64 + len(body))
    return bytes(hdr) + body + counters + bytes(header2)


def test_read_roiset(tmp_path):
    xy = np.array([[10.5, 20.25], [11.0, 21.0], [30.0, 40.0]])
    frames = np.array([1, 1, 2])
    path = tmp_path / "RoiSet.zip"
    with zipfile.ZipFile(path, "w") as z:
        for name in M.NAMES:
            z.writestr(f"{name}.roi", _point_roi(xy, frames))
    rois = M.read_roiset(path)
    assert set(rois) == set(M.NAMES)
    assert sorted(rois["R_curve"]) == [0, 1]
    np.testing.assert_allclose(rois["R_curve"][0], xy[:2])
    np.testing.assert_allclose(rois["R_curve"][1], xy[2:])
