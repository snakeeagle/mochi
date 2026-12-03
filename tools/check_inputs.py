"""Check the input registry (``inputs/``) and write its lock.

``docs/INPUT_REGISTRY_SPEC.md`` §6.5.

    PYTHONPATH=src python tools/check_inputs.py          # folder check + lock match
    PYTHONPATH=src python tools/check_inputs.py --lock   # write inputs/registry.lock

The folder check reads every file through ``mochi.common.inputs.load`` (format, required keys,
unit suffixes, references, ``check_*`` against the derived values, every case) and then
compares the content digest with ``registry.lock``. ``--lock`` refuses unless
``inputs/CHANGELOG.md`` has a ``## <version>`` entry for the registry version.

    PYTHONPATH=src python tools/check_inputs.py --results [folder]   # stale results
    PYTHONPATH=src python tools/check_inputs.py --scan-scripts [--strict]

``--results`` lists every model result under ``results/`` (or the folder given): a JSON file
that carries a physics fingerprint or an ``inputs`` stamp, one dict or a list of cached rows.
Each is "최신" (stamp matches today's registry), "값 다름" or "기록 없음" (made before the
stamps of 2026-12-03). It also flags a fingerprint other than today's. ``--scan-scripts`` runs
``tools/scan_scripts.py`` (spec 6.6).
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common import inputs  # noqa: E402


def _changelog_has(root: Path, version: str) -> bool:
    log = root / "CHANGELOG.md"
    if not log.is_file():
        return False
    pattern = re.compile(rf"^##\s+{re.escape(version)}\s*$", re.MULTILINE)
    return bool(pattern.search(log.read_text(encoding="utf-8")))


def write_lock(root: Path) -> int:
    loaded = inputs.load(root)  # refuses a folder that does not pass the checks
    if not _changelog_has(loaded.root, loaded.version):
        print(
            f"[입력 점검] 잠금 거절: {loaded.root / 'CHANGELOG.md'} 에 '## {loaded.version}' "
            "항목이 없습니다. 바뀐 키, 이전 값 → 새 값, 이유, 근거를 먼저 쓰세요."
        )
        return 1
    full, per_file = inputs.content_digest(loaded.root)
    lock = {
        "version": loaded.version,
        "digest": full,
        "files": per_file,
        "written": dt.datetime.now().isoformat(timespec="seconds"),
        "note": "tools/check_inputs.py --lock 만 이 파일을 쓴다. 손으로 고치지 않는다.",
    }
    path = loaded.root / inputs.LOCK_NAME
    path.write_text(json.dumps(lock, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"[입력 점검] 잠금 기록: version {loaded.version}, digest {full[:12]} -> {path}")
    return 0


def check(root: Path) -> int:
    try:
        loaded = inputs.load(root)
    except inputs.InputError as exc:
        print(f"[입력 점검] 멈춤: {exc}")
        return 1
    print(
        f"[입력 점검] 폴더 검사 통과: {loaded.root} (version {loaded.version}, "
        f"digest {loaded.digest}, 케이스 {len(loaded.cases)}개, 기본 {loaded.default_case})"
    )
    ok, message = loaded.lock_status()
    if not ok:
        print(f"[입력 점검] 잠금 불일치: {message}")
        return 1
    print("[입력 점검] 잠금 일치")
    return 0


def results(folder: Path) -> int:
    from mochi.common import preflight
    from mochi.film9.io import physics_fingerprint

    fingerprint = physics_fingerprint()
    counts = {"ok": 0, "stale": 0, "missing": 0}
    old_fp = 0
    by_folder: dict[str, dict[str, int]] = {}
    stale_lines: list[str] = []
    for path in preflight.result_files([folder]):
        entries = preflight.result_status(path)
        if not entries:
            continue
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except ValueError:
            data = None
        rows = data if isinstance(data, list) else [data]
        fps = {r.get("fingerprint") for r in rows if isinstance(r, dict) and "fingerprint" in r}
        if fps and fps != {fingerprint}:
            old_fp += 1
        rel = path.parent.relative_to(folder).as_posix()
        top = rel.split("/")[0] if rel != "." else "."
        tally = by_folder.setdefault(top, {"ok": 0, "stale": 0, "missing": 0, "old_fp": 0})
        tally["old_fp"] += int(bool(fps and fps != {fingerprint}))
        for label, status, diffs in entries:
            counts[status] += 1
            tally[status] += 1
            if status == "stale":
                keys = ", ".join(k for k, _, _ in diffs[:4])
                stale_lines.append(f"  {path.relative_to(folder)} [{label}]: {keys}")
    total = sum(counts.values())
    version = inputs.current().version
    print(f"[입력 점검] 결과 {total}개 ({folder}), 물리 지문 {fingerprint}, inputs {version}")
    print(f"  최신 {counts['ok']} / 값 다름 {counts['stale']} / 기록 없음 {counts['missing']}"
          f"; 지금과 다른 물리 지문을 가진 파일 {old_fp}개")  # fmt: skip
    print(f"  {'폴더':<34s} {'최신':>5s} {'값다름':>6s} {'기록없음':>8s} {'옛지문':>6s}")
    for top, t in sorted(by_folder.items()):
        print(f"  {top:<36s} {t['ok']:5d} {t['stale']:6d} {t['missing']:8d} {t['old_fp']:6d}")
    if stale_lines:
        print("  값이 다른 결과:")
        print(chr(10).join(stale_lines))
    return 0 if counts["stale"] == counts["missing"] == 0 else 1


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=None, help="inputs folder (default: found)")
    parser.add_argument("--lock", action="store_true", help="write registry.lock")
    parser.add_argument("--results", nargs="?", const="results", help="list stale results")
    parser.add_argument("--scan-scripts", action="store_true", help="scan scripts/ (spec 6.6)")
    parser.add_argument("--strict", action="store_true", help="with --scan-scripts: exit 1")
    args = parser.parse_args(argv)
    if args.results is not None:
        folder = Path(args.results)
        return results((folder if folder.is_absolute() else ROOT / folder).resolve())
    if args.scan_scripts:
        sys.path.insert(0, str(ROOT / "tools"))
        import scan_scripts

        return scan_scripts.main(["--strict"] if args.strict else [])
    root = inputs.find_root() if args.root is None else args.root.resolve()
    return write_lock(root) if args.lock else check(root)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
