"""Result folders of a field kit case: named by what ran, with when it ran in ``runs.txt``.

A run's folder is ``<kind>_<frames>f[_<tracker>][_<inset>]`` -- ``measure_440f_edges_C0.1``,
``manual_44f_C0.1``, ``contour_check_440f_C0.1``; a repeat of the same name gets ``_2``,
``_3``, .... The inset tag is ``C<v>`` when the four edge insets are equal (drawing chamfer),
``inset<vane>-<groove>-<suction>-<discharge>`` (mm) when not, ``fit`` when they were fitted.

The date is not in the name: ``case.json`` in the folder carries ``started`` and every run adds
one line to ``runs.txt`` beside the folders (oldest first): date and time, folder, frames,
insets, scale, the four clearance medians and the settings changed since the previous run of the
same kind. ``newest`` picks a kind's latest folder by ``started``.
"""

from __future__ import annotations

import csv
import json
import re
import time
from pathlib import Path

LOG = "runs.txt"
INSET_ORDER = ("vane", "groove", "suction_bush", "discharge_bush")
GAP_ORDER = ("in_curved", "in_flat", "out_curved", "out_flat")
_STAMPED = re.compile(r"_(\d{4})(\d{2})(\d{2})_(\d{2})(\d{2})(\d{2})$")  # pre-2026-10-28 names
HEADER = (
    "# 결과 폴더 기록 (실행 1회 = 1줄, 오래된 순). 폴더 이름 규칙: bench/runs.py\n"
    "# inset (mm) = 베인 / 그루브 / 흡입 부시 / 토출 부시 (보이는 모따기 경계 -> 실제 윤곽)\n"
    "# h 중앙값 (um) = 최소 간극 in_curved / in_flat / out_curved / out_flat\n"
)


def inset_tag(inset: dict | None) -> str:
    if inset is None:
        return "fit"
    v = [float(inset[k]) for k in INSET_ORDER]
    if max(v) - min(v) < 1e-9:
        return f"C{v[0]:g}"
    return "inset" + "-".join(f"{x:g}" for x in v)


def name(kind: str, frames: int, *tags: str | None) -> str:
    return "_".join([kind, f"{frames}f", *(t for t in tags if t)])


def new_dir(root: Path, base: str) -> Path:
    root = Path(root)
    out, k = root / base, 2
    while out.exists():
        out, k = root / f"{base}_{k}", k + 1
    out.mkdir(parents=True)
    return out


def _fmt_time(t: float) -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(t))


def started(folder: Path) -> str:
    """``YYYY-MM-DD HH:MM:SS`` of a run: case.json, else an old timestamped name, else mtime."""

    p = Path(folder) / "case.json"
    if p.exists():
        got = json.loads(p.read_text(encoding="utf-8")).get("started")
        if got:
            return got
    m = _STAMPED.search(Path(folder).name)
    if m:
        y, mo, d, h, mi, s = m.groups()
        return f"{y}-{mo}-{d} {h}:{mi}:{s}"
    return _fmt_time(Path(folder).stat().st_mtime)


def runs_of(root: Path, kind: str, need: str | None = None) -> list[Path]:
    """Folders of one kind, oldest first (``need``: a file the folder must hold)."""

    pat = re.compile(rf"^{re.escape(kind)}_(\d+f|\d{{8}}_\d{{6}}$)")
    got = [p for p in Path(root).glob(f"{kind}_*") if p.is_dir() and pat.match(p.name)]
    if need:
        got = [p for p in got if (p / need).exists()]
    return sorted(got, key=lambda p: (started(p), p.name))


def newest(root: Path, kind: str, need: str | None = None) -> Path | None:
    got = runs_of(root, kind, need)
    return got[-1] if got else None


def medians(clearance_csv: Path) -> dict[str, float]:
    """Median of the four clearance columns of a ``clearance_4.csv``."""

    with Path(clearance_csv).open(encoding="utf-8-sig") as fh:
        rows = list(csv.reader(fh))
    head, body = rows[0], rows[1:]
    out = {}
    for g in GAP_ORDER:
        j = next(i for i, h in enumerate(head) if h.startswith(g + "_"))
        v = sorted(float(r[j]) for r in body if r[j] not in ("", "nan"))
        n = len(v)
        out[g] = (v[n // 2] if n % 2 else 0.5 * (v[n // 2 - 1] + v[n // 2])) if n else float("nan")
    return out


def _flat(s: dict) -> dict[str, str]:
    return {k: json.dumps(v, ensure_ascii=False, sort_keys=True) for k, v in s.items()}


def changed(prev: dict | None, s: dict | None) -> str:
    if prev is None or s is None:
        return ""
    a, b = _flat(prev), _flat(s)
    keys = [k for k in sorted(set(a) | set(b)) if a.get(k) != b.get(k)]
    return ", ".join(f"{k} {a.get(k, '-')} -> {b.get(k, '-')}" for k in keys)


def record(
    out: Path,
    kind: str,
    t0: float,
    case: dict,
    settings: dict | None = None,
    *,
    frames: int | None = None,
    inset: dict | str | None = None,
    scale_um: float | None = None,
    gaps: dict[str, float] | None = None,
    note: str = "",
) -> None:
    """Write ``case.json`` (with ``started``) and ``settings_used.json``, add the run to
    ``runs.txt`` of the case folder."""

    out = Path(out)
    when = _fmt_time(t0)
    (out / "case.json").write_text(json.dumps({**case, "started": when}), encoding="utf-8")
    if settings is not None:
        (out / "settings_used.json").write_text(json.dumps(settings, indent=1), encoding="utf-8")
    prev = [p for p in runs_of(out.parent, kind) if p != out]
    prev_s = None
    if prev and (prev[-1] / "settings_used.json").exists():
        prev_s = json.loads((prev[-1] / "settings_used.json").read_text(encoding="utf-8"))
    append(
        out.parent,
        when,
        out.name,
        frames=frames,
        inset=inset,
        scale_um=scale_um,
        gaps=gaps,
        note="; ".join(x for x in (note, _changes(prev, prev_s, settings)) if x),
    )


def _changes(prev: list[Path], prev_s: dict | None, s: dict | None) -> str:
    c = changed(prev_s, s)
    return f"{prev[-1].name} 대비 설정 변경: {c}" if c else ""


def append(root: Path, when: str, folder: str, **cols) -> None:
    write_log(root, [*read_log(root), line(when, folder, **cols)])


def read_log(root: Path) -> list[str]:
    log = Path(root) / LOG
    if not log.exists():
        return []
    return [
        s for s in log.read_text(encoding="utf-8-sig").splitlines() if s and not s.startswith("#")
    ]


def write_log(root: Path, lines: list[str]) -> None:
    """``runs.txt`` with its header, lines sorted by date (they start with it)."""

    body = sorted(lines, key=lambda s: s[:19])
    (Path(root) / LOG).write_text(HEADER + "".join(s + "\n" for s in body), encoding="utf-8")


def line(
    when: str,
    folder: str,
    *,
    frames: int | None = None,
    inset: dict | str | None = None,
    scale_um: float | None = None,
    gaps: dict[str, float] | None = None,
    note: str = "",
) -> str:
    cols = [when, f"{folder:<44}"]
    cols.append(f"{frames} 프레임" if frames else "-")
    if isinstance(inset, dict):
        cols.append("inset " + " / ".join(f"{float(inset[k]):.3f}" for k in INSET_ORDER))
    else:
        cols.append(f"inset {inset or '-'}")
    cols.append(f"배율 {scale_um:.3f} um/px" if scale_um else "배율 -")
    cols.append(
        "h 중앙값 " + " / ".join(f"{gaps[g]:.1f}" for g in GAP_ORDER) if gaps else "h 중앙값 -"
    )
    if note:
        cols.append(note)
    return " | ".join(cols)
