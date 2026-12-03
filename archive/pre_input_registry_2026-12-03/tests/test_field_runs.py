"""Result folder names (what ran, no date), the run log and the newest-run lookup."""

from __future__ import annotations

import json
import time

from bench import runs as R


def test_names_and_repeats(tmp_path):
    c01 = dict.fromkeys(R.INSET_ORDER, 0.1)
    mixed = {"vane": 0.1, "groove": 0.14, "suction_bush": 0.15, "discharge_bush": 0.17}
    assert R.inset_tag(c01) == "C0.1"
    assert R.inset_tag(mixed) == "inset0.1-0.14-0.15-0.17"
    assert R.inset_tag(None) == "fit"
    assert R.name("measure", 440, "edges", "C0.1") == "measure_440f_edges_C0.1"
    assert R.name("measure", 126, "dense", None) == "measure_126f_dense"
    first = R.new_dir(tmp_path, "manual_44f_C0.1")
    again = R.new_dir(tmp_path, "manual_44f_C0.1")
    assert (first.name, again.name) == ("manual_44f_C0.1", "manual_44f_C0.1_2")


def test_record_log_and_newest(tmp_path):
    t = time.mktime((2026, 10, 26, 10, 4, 44, 0, 0, -1))
    s1 = {"tracker": "edges", "edge_inset_mm": {"groove": 0.14}}
    s2 = {"tracker": "edges", "edge_inset_mm": {"groove": 0.1}}
    old = tmp_path / "measure_20261025_215109"  # name from before the rule: date in the name
    old.mkdir()
    (old / "settings_used.json").write_text(json.dumps(s1), encoding="utf-8")
    a = R.new_dir(tmp_path, "measure_44f_edges_C0.1")
    R.record(a, "measure", t, {"rpm": 2700}, s2, frames=44, scale_um=18.0, gaps=None)
    b = R.new_dir(tmp_path, "measure_44f_edges_C0.1")  # an earlier start, written later
    R.record(b, "measure", t - 3600, {"rpm": 2700}, s2, frames=44)
    assert json.loads((a / "case.json").read_text(encoding="utf-8"))["started"] == (
        "2026-10-26 10:04:44"
    )
    assert [p.name for p in R.runs_of(tmp_path, "measure")] == [
        "measure_20261025_215109",
        "measure_44f_edges_C0.1_2",
        "measure_44f_edges_C0.1",
    ]
    assert R.newest(tmp_path, "measure") == a
    assert R.newest(tmp_path, "manual") is None
    lines = R.read_log(tmp_path)
    assert [ln[:19] for ln in lines] == ["2026-10-26 09:04:44", "2026-10-26 10:04:44"]
    assert "measure_44f_edges_C0.1 " in lines[1] and "44 프레임" in lines[1]
    assert "설정 변경: edge_inset_mm" in lines[1]  # vs the timestamped run
    assert (tmp_path / R.LOG).read_text(encoding="utf-8").startswith("# ")


def test_medians(tmp_path):
    p = tmp_path / "clearance_4.csv"
    rows = ["frame,theta_deg,in_curved_meas_um,in_flat_meas_um,out_curved_meas_um,out_flat_meas_um"]
    rows += [f"{i},0,{i},{2 * i},nan,{-i}" for i in range(1, 4)]
    p.write_text("\n".join(rows) + "\n", encoding="utf-8")
    m = R.medians(p)
    assert (m["in_curved"], m["in_flat"], m["out_flat"]) == (2.0, 4.0, -2.0)
    assert m["out_curved"] != m["out_curved"]  # all NaN -> NaN


def test_tidy_renames_timestamped_folders(tmp_path):
    from bench import tidy_results

    case = tmp_path / "2700 RPM"
    m = case / "measure_20261026_100444"
    m.mkdir(parents=True)
    (m / "summary.txt").write_text(
        "frames           440 (a.bmp ... b.bmp)\nscale            18.001 um/px (vane)\n",
        encoding="utf-8",
    )
    ins = dict.fromkeys(R.INSET_ORDER, 0.1)
    (m / "settings_used.json").write_text(
        json.dumps({"tracker": "edges", "edge_inset_mm": ins}), encoding="utf-8"
    )
    (m / "case.json").write_text(json.dumps({"rpm": 2700}), encoding="utf-8")
    man = case / "manual_20261025_215718"
    man.mkdir()
    (man / "summary.txt").write_text(
        "contours         RoiSet_1cycle.zip: 44 frames (R_curve)\n"
        "edge inset       vane 0.101 mm, groove 0.141 mm (visible edge inside the CAD contour)\n",
        encoding="utf-8",
    )
    tidy_results.tidy(case)
    tidy_results.tidy(case)  # idempotent
    assert sorted(p.name for p in case.iterdir()) == [
        "manual_44f_fit",
        "measure_440f_edges_C0.1",
        "runs.txt",
    ]
    assert R.started(case / "measure_440f_edges_C0.1") == "2026-10-26 10:04:44"
    lines = R.read_log(case)
    assert [ln[:19] for ln in lines] == ["2026-10-25 21:57:18", "2026-10-26 10:04:44"]
    assert "이전 이름 measure_20261026_100444" in lines[1] and "inset 맞춤" in lines[0]
