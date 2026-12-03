"""Bring field kit result folders to the naming rule of bench/runs.py and (re)build ``runs.txt``.

    python -m bench.tidy_results [RESULTS_ROOT] [--dry-run]

``measure-cases`` and ``compare-cases`` (bench/field.py) run it on each case first, so a kit
with results from before the rule is brought to it on the next run.

Renamed, per case folder (``<condition>/<rpm>rpm``):

* ``measure_<date>_<time>`` -> ``measure_<frames>f_<tracker>[_<inset>]`` (summary.txt, settings);
* ``manual_<date>_<time>`` -> ``manual_<frames>f_<inset>`` (``fit`` when the insets were fitted);
* deck work folders ``comparison*``, ``contour_check*`` -> ``<kind>_<frames>f_<inset>``, the inset
  of the measurement that was newest when the folder was written;
* loose ``summary.txt`` / ``crank_angle.csv`` in the case folder (the first kit layout) ->
  ``measure_<frames>f_<tracker>``.

The date moves into ``case.json`` (``started``) and one ``runs.txt`` line per folder, the old
name kept in the line. Folders already named by the rule are left as they are.
"""

from __future__ import annotations

import csv
import json
import re
import sys
import time
from pathlib import Path

from bench import field as F
from bench import runs as R
from bench.pipeline import edges as E

STAMP = re.compile(r"^(measure|manual)_\d{8}_\d{6}$")
DECK = re.compile(r"^(comparison|contour_check)(_.*)?$")
NEW = re.compile(r"^[a-z_]+?_\d+f(_|$)")


def _summary(folder: Path) -> str:
    p = folder / "summary.txt"
    return p.read_text(encoding="utf-8") if p.exists() else ""


def _settings(folder: Path) -> dict | None:
    p = folder / "settings_used.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def _rows(path: Path) -> int:
    with path.open(encoding="utf-8-sig") as fh:
        return max(0, sum(1 for _ in csv.reader(fh)) - 1)


def _tracker(text: str, s: dict | None) -> str:
    if s and s.get("tracker"):
        return s["tracker"]
    if "dense texture" in text:
        return "dense"
    if "tracking         edges" in text:
        return "edges"
    return str(F.DEFAULTS["tracker"])


def _scale(text: str) -> float | None:
    m = re.search(r"^scale .*?([\d.]+) um/px", text, re.MULTILINE)
    return float(m[1]) if m else None


def _manual_inset(text: str) -> dict | None:
    m = re.search(r"^edge inset +(.*)$", text, re.MULTILINE)
    if not m or "drawing C0.1" not in m[1]:
        return None  # fitted insets (before the drawing chamfer was the default)
    v = {k.strip(): x for k, x in re.findall(r"([a-z ]+?) ([\d.]+) mm", m[1])}
    return {k: float(v[k.replace("_", " ")]) for k in R.INSET_ORDER}


def _gaps(csv_path: Path) -> dict | None:
    return R.medians(csv_path) if csv_path.exists() else None


def plan(case: Path) -> list[dict]:
    """What each old folder of one case becomes, oldest first."""

    items = []
    for p in sorted(case.iterdir()):
        if not p.is_dir() or NEW.match(p.name):
            continue
        text, s = _summary(p), _settings(p)
        if STAMP.match(p.name) and p.name.startswith("measure"):
            m = re.search(r"^frames +(\d+)", text, re.MULTILINE)
            tr = _tracker(text, s)
            ins = {**E.DEFAULT_INSET_MM, **((s or {}).get("edge_inset_mm") or {})}
            items.append(
                dict(
                    kind="measure",
                    old=p,
                    frames=int(m[1]),
                    tags=(tr, R.inset_tag(ins) if tr == "edges" else None),
                    inset=ins if tr == "edges" else None,
                    scale=_scale(text),
                    gaps=_gaps(p / "clearance_4.csv"),
                    note=f"추적 {tr}",
                    settings=s,
                )
            )
        elif STAMP.match(p.name):
            m = re.search(r"^contours +(\S+): (\d+) frames", text, re.MULTILINE)
            ins = _manual_inset(text)
            items.append(
                dict(
                    kind="manual",
                    old=p,
                    frames=int(m[2]),
                    tags=(R.inset_tag(ins),),
                    inset=ins if ins else "맞춤",
                    scale=_scale(text),
                    gaps=_gaps(p / "clearance_4.csv"),
                    note=f"수동 윤곽 {m[1]}",
                    settings=s,
                )
            )
        elif DECK.match(p.name):
            kind = DECK.match(p.name)[1]
            table = "clearance_manual_vs_auto" if kind == "comparison" else "edge_offset"
            src = p / f"{table}.csv"
            items.append(dict(kind=kind, old=p, frames=_rows(src) if src.exists() else 0))
    loose = case / "summary.txt"
    if loose.exists():
        text = loose.read_text(encoding="utf-8")
        m = re.search(r"^frames +(\d+)", text, re.MULTILINE)
        tr = _tracker(text, None)
        items.append(
            dict(
                kind="measure",
                old=None,
                when=R._fmt_time(loose.stat().st_mtime),
                frames=int(m[1]),
                tags=(tr,),
                scale=_scale(text),
                note=f"추적 {tr}; 첫 kit 배치 (케이스 폴더에 바로 저장된 결과)",
            )
        )
    for it in items:
        it.setdefault("when", R.started(it["old"]) if it["old"] else None)
    stamped = [it["when"] for it in items if it["old"] and STAMP.match(it["old"].name)]
    for it in items:
        if it["old"] is None and stamped and it["when"] >= min(stamped):
            # the first kit layout predates every measure_<time> folder: a later mtime is a copy
            t0 = time.mktime(time.strptime(min(stamped), "%Y-%m-%d %H:%M:%S")) - 1
            it["when"] = R._fmt_time(t0)
            it["note"] += "; 복사본이라 원래 시각 불명 (가장 오래된 측정 직전으로 둠)"
    items.sort(key=lambda it: it["when"])
    # deck folders: the inset of the newest measurement when they were written
    for it in items:
        if it["kind"] in ("comparison", "contour_check"):
            src = [m for m in items if m["kind"] == "measure" and m["when"] <= it["when"]]
            ins = src[-1].get("inset") if src else None
            it["tags"] = (R.inset_tag(ins) if isinstance(ins, dict) else None,)
            it["inset"] = ins
            it["note"] = f"자동 측정 {src[-1]['old'].name if src and src[-1]['old'] else '-'} 기준"
    return items


def tidy(case: Path, dry: bool = False) -> None:
    items = plan(case)
    if not items:
        return
    taken = {p.name for p in case.iterdir()}
    lines = R.read_log(case)
    last: dict[str, tuple[str, dict]] = {}  # kind -> (folder, settings) of the previous run
    for it in items:
        base = R.name(it["kind"], it["frames"], *it["tags"])
        new, k = base, 2
        while new in taken:
            new, k = f"{base}_{k}", k + 1
        taken.add(new)
        old = it["old"].name if it["old"] else "(케이스 폴더의 summary.txt, crank_angle.csv)"
        print(f"  renamed {old:<44} -> {new}", flush=True)
        s, diff = it.get("settings"), ""
        if s is not None and it["kind"] in last:
            c = R.changed(last[it["kind"]][1], s)
            diff = f"{last[it['kind']][0]} 대비 설정 변경: {c}" if c else ""
        if s is not None:
            last[it["kind"]] = (new, s)
        note = "; ".join(x for x in (it.get("note"), diff, f"이전 이름 {old}") if x)
        lines.append(
            R.line(
                it["when"],
                new,
                frames=it["frames"],
                inset=it.get("inset"),
                scale_um=it.get("scale"),
                gaps=it.get("gaps"),
                note=note,
            )
        )
        if dry:
            continue
        dest = case / new
        if it["old"]:
            it["old"].rename(dest)
        else:
            dest.mkdir()
            for f in ("summary.txt", "crank_angle.csv"):
                if (case / f).exists():
                    (case / f).rename(dest / f)
        cj = dest / "case.json"
        meta = json.loads(cj.read_text(encoding="utf-8")) if cj.exists() else {}
        if "rpm" not in meta:
            meta["rpm"] = F.rpm_of(case)
        cj.write_text(json.dumps({**meta, "started": it["when"]}), encoding="utf-8")
    if not dry:
        R.write_log(case, lines)


def main(argv: list[str]) -> int:
    dry = "--dry-run" in argv
    args = [a for a in argv if a != "--dry-run"]
    root = Path(args[0]) if args else Path(__file__).resolve().parents[1] / "field_kit" / "results"
    t0 = time.time()
    for cond, rpm, case in F.case_folders(root, results=True):
        print(f"[{cond + ' / ' if cond else ''}{rpm} rpm] {case}")
        tidy(case, dry)
    print(f"{'planned' if dry else 'done'} in {time.time() - t0:.1f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
