"""``tools/scan_scripts.py`` (``check_inputs.py --scan-scripts``), INPUT_REGISTRY_SPEC §6.6 and §8.

- every item of the §6.6.2 expected list is detected (0 missing) on the unconverted copies of
  those scripts in ``tests/fixtures/scan_6_6_2/`` (the 2026-12-03 code, before the scripts
  imported ``mochi.common.frames``, DIRECTION_AUDIT_SPEC §3.2);
- today's ``scripts/`` have no (d) finding left that ``inputs/scan_allow.toml`` does not allow;
- the film-probe replay scripts are not caught by (d);
- small fake scripts trigger each of (a)–(f) exactly once;
- an ``inputs/scan_allow.toml`` entry removes a finding; (d) does not fail ``--strict`` before
  ``mochi.common.frames`` exists.
"""

from __future__ import annotations

import importlib.util
import re
import sys
from pathlib import Path

import pytest

from mochi.common import inputs

REPO = inputs.find_root().parent
TOOL = REPO / "tools" / "scan_scripts.py"
SCRIPTS = REPO / "scripts"
#: Unconverted copies of the §6.6.2 files (2026-12-03). The scripts themselves now take their
#: kinematics from ``mochi.common.frames`` (DIRECTION_AUDIT_SPEC §3.2), so the hits the detector
#: must find are proved on these copies. Keep them verbatim: they are detector test data.
FIXTURE_6_6_2 = REPO / "tests" / "fixtures" / "scan_6_6_2"

_spec = importlib.util.spec_from_file_location("scan_scripts", TOOL)
assert _spec is not None and _spec.loader is not None
scan_scripts = importlib.util.module_from_spec(_spec)
sys.modules["scan_scripts"] = scan_scripts
_spec.loader.exec_module(scan_scripts)

#: The §6.6.2 line numbers are those of the 2026-12-03 code, and scripts are still being edited.
#: Each entry therefore carries the source of its first listed line (``anchor``, a regex); the
#: test finds that line in today's file (the occurrence nearest the listed number), shifts the
#: listed range by the same amount, and then needs every pattern inside the shifted range give or
#: take WINDOW lines (the other line of a two-line statement). An anchor that is gone means the
#: code itself changed: update the list on purpose, do not widen the window.
WINDOW = 3

# §6.6.2: (file, first line, last line, anchor of the first line, (d) patterns in that range).
EXPECTED_D = [
    (
        "bush6_compare.py",
        181,
        211,
        r"centre = \(0\.0 if side > 0 else pi\) \+ phi_k",
        ("pin", "groove", "arc_center", "approach", "tilt", "curved_gap"),
    ),
    (
        "bush6_contact.py",
        185,
        186,
        r"model\.throw \* sin\(theta\) \+ model\.lever \* cos\(phi_ref\)",
        ("pin", "groove"),
    ),
    (
        "bush6_validate.py",
        126,
        126,
        r"approach = model\.shift - side \* q\[3 \* k\]",
        ("approach",),
    ),
    (
        "bush6_validate.py",
        245,
        245,
        r"approach = model\.shift - side \* q\[3 \* k\]",
        ("curved_gap", "approach"),
    ),
    (
        "bush6_validate.py",
        283,
        283,
        r"return \(st\.rotor_center_m\[0\] \+ ex \+ lever",
        ("groove",),
    ),
    (
        "bush6_validate.py",
        304,
        321,
        r'side = 1\.0 if film\.startswith\("in"\) else -1\.0',
        ("arc_center", "curved_gap", "flat_gap"),
    ),
    (
        "fluctuation_analysis.py",
        194,
        207,
        r"gx = throw \* math\.sin\(theta\)",
        ("pin", "groove", "arc_center", "approach", "tilt", "curved_gap"),
    ),
    (
        "fluctuation_analysis.py",
        221,
        222,
        r"gx = throw \* np\.sin\(theta\) \+ y\[0\]",
        ("pin", "groove"),
    ),
    (
        "film_pressure_snapshot.py",
        294,
        297,
        r"O_c = np\.array\(\[throw \* sin\(theta\)",
        ("pin", "n_hat"),
    ),
    ("generate_results.py", 870, 870, r"orbit_x, orbit_y = ecc \* sin\(theta\)", ("pin",)),
    ("generate_results.py", 3726, 3726, r"orbit_x, orbit_y = ecc \* sin\(theta\)", ("pin",)),
    (
        "generate_results.py",
        7123,
        7125,
        r"pin = \(throw \* sin\(theta\), throw \* cos\(theta\)\)",
        ("pin", "groove"),
    ),
    (
        "generate_results.py",
        7198,
        7200,
        r"center = \(0\.0 if side > 0 else pi\) \+ phi_k",
        ("arc_center", "curved_gap"),
    ),
    (
        "generate_results.py",
        7232,
        7233,
        r"approach = shift - side \* x_k",
        ("approach", "flat_gap"),
    ),
    ("generate_results.py", 7333, 7333, r"pin = np\.array\(\[throw \* sin\(thr\)", ("pin",)),
    (
        "generate_results.py",
        7478,
        7478,
        r"base = \(0\.0 if side > 0 else pi\) \+ phi_k",
        ("arc_center",),
    ),
    (
        "generate_results.py",
        7837,
        7837,
        r"center = \(0\.0 if side > 0\.0 else pi\) \+ phik",
        ("arc_center",),
    ),
    ("predict_speed_sweep.py", 85, 86, r"bore = \(e \* sin\(theta\) \+ ex", ("pin", "groove")),
    (
        "oil_pocket_dynamic.py",
        55,
        57,
        r"pin = geometry\.eccentricity_m \* np\.array",
        ("pin", "groove"),
    ),
    ("chamber_pressure_gif.py", 103, 103, r"ctr = 0\.0 if side > 0 else np\.pi", ("arc_center",)),
    (
        "reconstruct_curved_clearance.py",
        116,
        116,
        r"h_full = gap - \(e_x \* np\.cos\(beta\)",
        ("curved_gap",),
    ),
    ("exp_phase_check.py", 20, 24, r"E_MM, LG_MM, FPS = 4\.5, 25\.0", ("slider_crank",)),
    ("gap_error_budget.py", 51, 59, r"E_MM, L_MM = 4\.5, 25\.0", ("slider_crank",)),
    (
        "exp_bush_y_check.py",
        18,
        33,
        r"b=np\.radians\(np\.linspace\(-47,47,95\)\)",
        ("slider_crank",),
    ),
    ("cavitation_reynolds_check.py", 110, 120, r"def curved_forces\(", ("film_force",)),
]

# §6.6.2 (a) numbers: (file, first line, last line, anchor, literal value).
_EXP_PHASE = ("exp_phase_check.py", 20, 24, r"E_MM, LG_MM, FPS = 4\.5, 25\.0")
_GAP_BUDGET = ("gap_error_budget.py", 51, 59, r"E_MM, L_MM = 4\.5, 25\.0")
_BUSH_Y = ("exp_bush_y_check.py", 18, 33, r"b=np\.radians\(np\.linspace\(-47,47,95\)\)")
EXPECTED_A = [
    (*_EXP_PHASE, 4.5),
    (*_EXP_PHASE, 25.0),
    (*_GAP_BUDGET, 4.5),
    (*_GAP_BUDGET, 25.0),
    (*_BUSH_Y, 4.5),
    (*_BUSH_Y, 28.5),
    pytest.param(
        *_BUSH_Y,
        47.0,
        marks=pytest.mark.xfail(
            strict=True,
            reason="47° is no registry value (groove half-angles 48.5 / 45, bush half-arc "
            "53.05°), and in exp_bush_y_check it is an np.linspace bound; (a) cannot match it",
        ),
    ),
]

#: Film-probe replay scripts: shear and entrainment come from the probe, so (d) must not fire.
PROBE_REPLAY = (
    "measure_load_sharing.py", "inertia_map_q.py", "fluctuation_diag.py", "film_flow_field.py",
)  # fmt: skip


def shifted_range(
    name: str, lo: int, hi: int, anchor: str, folder: Path = SCRIPTS
) -> tuple[int, int]:
    """The listed range moved to where ``anchor`` (the listed first line) is in ``folder``."""

    lines = (folder / name).read_text(encoding="utf-8-sig").splitlines()
    pattern = re.compile(anchor)
    found = [k + 1 for k, text in enumerate(lines) if pattern.search(text)]
    assert found, f"{name}: the listed line {lo} ({anchor!r}) is gone; update the §6.6.2 list"
    shift = min(found, key=lambda n: abs(n - lo)) - lo
    return lo + shift - WINDOW, hi + shift + WINDOW


@pytest.fixture(scope="module")
def real_findings() -> list:
    return scan_scripts.scan(
        SCRIPTS,
        index_path=SCRIPTS / "INDEX.md",
        allow_path=REPO / "inputs" / "scan_allow.toml",
        repo_root=REPO,
    )


@pytest.fixture(scope="module")
def fixture_findings() -> list:
    return scan_scripts.scan(
        FIXTURE_6_6_2,
        index_path=FIXTURE_6_6_2 / "INDEX.md",  # none: every file is (e), which is not looked at
        allow_path=REPO / "inputs" / "scan_allow.toml",
        repo_root=REPO,
    )


def _in_range(f, name: str, first: int, last: int, folder: str = "scripts") -> bool:
    return f.file == f"{folder}/{name}" and first <= f.line <= last


def test_fixture_holds_every_6_6_2_file() -> None:
    names = {name for name, *_ in EXPECTED_D}
    assert names == {p.name for p in FIXTURE_6_6_2.glob("*.py")}


@pytest.mark.parametrize(("name", "lo", "hi", "anchor", "patterns"), EXPECTED_D)
def test_expected_kinematics_detected(fixture_findings, name, lo, hi, anchor, patterns) -> None:
    first, last = shifted_range(name, lo, hi, anchor, FIXTURE_6_6_2)
    folder = FIXTURE_6_6_2.relative_to(REPO).as_posix()
    found = {
        f.pattern
        for f in fixture_findings
        if f.condition == "d" and _in_range(f, name, first, last, folder)
    }
    missing = [p for p in patterns if p not in found]
    assert not missing, (
        f"{name} {lo}-{hi} (now {first}-{last}): {missing} not detected (found {sorted(found)})"
    )


def test_scripts_have_no_open_kinematics(real_findings) -> None:
    """Every (d) hit in today's ``scripts/`` is gone (``mochi.common.frames``) or allowed."""

    open_d = [f for f in real_findings if f.condition == "d" and not f.allowed]
    assert not open_d, [f"{f.file}:{f.line} {f.pattern}: {f.text}" for f in open_d]


@pytest.mark.parametrize(("name", "lo", "hi", "anchor", "value"), EXPECTED_A)
def test_expected_numbers_detected(fixture_findings, name, lo, hi, anchor, value) -> None:
    # The §6.6.2 lines as written (tests/fixtures/scan_6_6_2): since 2026-12-03 today's scripts
    # take e and l_g from inputs/, so the literals are no longer there to find.
    first, last = shifted_range(name, lo, hi, anchor, FIXTURE_6_6_2)
    folder = FIXTURE_6_6_2.relative_to(REPO).as_posix()
    assert any(
        f.condition == "a" and f.value == value and _in_range(f, name, first, last, folder)
        for f in fixture_findings
    ), f"{name} {lo}-{hi} (now {first}-{last}): literal {value} not detected by (a)"


@pytest.mark.parametrize("name", PROBE_REPLAY)
def test_probe_replay_scripts_not_flagged_by_d(real_findings, name) -> None:
    assert (SCRIPTS / name).is_file()
    hits = [f for f in real_findings if f.condition == "d" and f.file == f"scripts/{name}"]
    assert not hits, [f"{f.line} {f.pattern}: {f.text}" for f in hits]


def test_other_frame_scripts_allowed_with_reason(real_findings) -> None:
    rules = scan_scripts.load_allow(REPO / "inputs" / "scan_allow.toml")
    frames = {Path(r.file).name: r.frame for r in rules if r.condition == "d"}
    for name in (
        "make_marker_order.py", "make_offset_contour_order.py", "make_vane_lines_order.py",
        "ws_case.py", "ws_flatplate_case.py", "rig_shape_consistency.py",
    ):  # fmt: skip
        assert frames.get(name) in ("reference", "rig"), name
        for f in real_findings:
            if f.condition == "d" and f.file == f"scripts/{name}":
                assert f.allowed and f.allow_reason


# ------------------------------------------------------------------------------------------------
# fake repository
# ------------------------------------------------------------------------------------------------

FAKE = {
    # (a): the composite roughness sigma typed in
    "fake_a.py": "SIGMA_M = 0.53e-6\n",
    # (b): AsperityParams() takes the generic steel-steel E' (not the R22 pairs)
    "fake_b.py": "from mochi.common.contact import AsperityParams\n\nPARAMS = AsperityParams()\n",
    # (c): a module that now lives in archive/scripts/
    "fake_c.py": "import old_deck_patch\n",
    # (d): the crank pin rebuilt by hand
    "fake_d.py": (
        "from math import cos, sin\n\n\n"
        "def pin(e, theta):\n"
        "    return (e * sin(theta), e * cos(theta))\n"
    ),
    # (f): a path from before the 2026-11-27 split
    "fake_f.py": "from mochi.dynamics import integrate_rotor_bush_orbit\n",
    # (e): not in INDEX.md (written below without an INDEX row)
    "fake_e.py": "VALUE = None\n",
}


def _fake_repo(tmp_path: Path) -> dict[str, Path]:
    scripts = tmp_path / "scripts"
    scripts.mkdir()
    for name, text in FAKE.items():
        (scripts / name).write_text(text, encoding="utf-8")
    rows = "\n".join(f"| `{n}` | fake |" for n in FAKE if n != "fake_e.py")
    (scripts / "INDEX.md").write_text(f"# scripts\n\n| 스크립트 | 목적 |\n|---|---|\n{rows}\n",
                                      encoding="utf-8")  # fmt: skip
    archive = tmp_path / "archive" / "scripts" / "A_deck"
    archive.mkdir(parents=True)
    (archive / "old_deck_patch.py").write_text("X = None\n", encoding="utf-8")
    mochi = tmp_path / "src" / "mochi"
    for pkg in ("common", "film9", "gt7"):
        (mochi / pkg).mkdir(parents=True)
        (mochi / pkg / "__init__.py").write_text("", encoding="utf-8")
    (mochi / "__init__.py").write_text("", encoding="utf-8")
    (mochi / "common" / "contact.py").write_text("", encoding="utf-8")
    allow = tmp_path / "inputs" / "scan_allow.toml"
    allow.parent.mkdir()
    allow.write_text("allow = []\n", encoding="utf-8")
    return {"scripts": scripts, "archive": tmp_path / "archive" / "scripts", "mochi": mochi,
            "allow": allow}  # fmt: skip


def _scan(paths: dict[str, Path]) -> list:
    return scan_scripts.scan(
        paths["scripts"],
        index_path=paths["scripts"] / "INDEX.md",
        allow_path=paths["allow"],
        archive_dir=paths["archive"],
        mochi_dir=paths["mochi"],
    )


def test_fake_scripts_trigger_each_condition_once(tmp_path: Path) -> None:
    findings = _scan(_fake_repo(tmp_path))
    by_file: dict[str, list[str]] = {}
    for f in findings:
        by_file.setdefault(Path(f.file).name, []).append(f.condition)
    for cond in "abcdef":
        assert by_file.get(f"fake_{cond}.py") == [cond], (cond, by_file)
    d = next(f for f in findings if f.condition == "d")
    assert d.pattern == "pin" and d.line == 5
    a = next(f for f in findings if f.condition == "a")
    assert a.value == 0.53e-6 and "roughness" in a.pattern


def test_allow_entry_removes_finding(tmp_path: Path) -> None:
    paths = _fake_repo(tmp_path)
    paths["allow"].write_text(
        "[[allow]]\n"
        'file = "scripts/fake_b.py"\n'
        'condition = "b"\n'
        'line_pattern = "AsperityParams\\\\(\\\\)"\n'
        'reason = "시험: 일반 강–강 값을 일부러 씀"\n'
        "\n[[allow]]\n"
        'file = "fake_d.py"\n'
        'condition = "d"\n'
        'pattern = "pin"\n'
        'frame = "rig"\n'
        'reason = "시험: 도면 좌표"\n',
        encoding="utf-8",
    )
    findings = _scan(paths)
    b = next(f for f in findings if f.condition == "b")
    d = next(f for f in findings if f.condition == "d")
    assert b.allowed and "시험" in b.allow_reason
    assert d.allowed and "frame = rig" in d.allow_reason
    open_conditions = {f.condition for f in scan_scripts.failing(findings, frames_exist=True)}
    assert open_conditions == {"a", "c", "e", "f"}


def test_allow_entry_needs_reason(tmp_path: Path) -> None:
    paths = _fake_repo(tmp_path)
    paths["allow"].write_text('[[allow]]\nfile = "fake_b.py"\ncondition = "b"\n', encoding="utf-8")
    with pytest.raises(ValueError, match="reason"):
        _scan(paths)


def test_file_missing_from_index_is_e(tmp_path: Path) -> None:
    paths = _fake_repo(tmp_path)
    (paths["scripts"] / "brand_new.py").write_text("VALUE = None\n", encoding="utf-8")
    findings = _scan(paths)
    assert [f.condition for f in findings if f.file.endswith("brand_new.py")] == ["e"]


def test_d_is_report_only_until_frames_module_exists(tmp_path: Path) -> None:
    findings = _scan(_fake_repo(tmp_path))
    assert "d" not in {f.condition for f in scan_scripts.failing(findings, frames_exist=False)}
    assert "d" in {f.condition for f in scan_scripts.failing(findings, frames_exist=True)}


def test_strict_exit_code(tmp_path: Path, monkeypatch, capsys) -> None:
    paths = _fake_repo(tmp_path)
    for name in FAKE:
        if name != "fake_d.py":
            (paths["scripts"] / name).unlink()
    argv = ["--strict", "--scripts-dir", str(paths["scripts"]), "--allow", str(paths["allow"])]
    monkeypatch.setattr(scan_scripts, "frames_module_exists", lambda: False)
    assert scan_scripts.main(argv) == 0  # (d) only: reported, not failed
    assert "(d)" in capsys.readouterr().out
    monkeypatch.setattr(scan_scripts, "frames_module_exists", lambda: True)
    assert scan_scripts.main(argv) == 1
