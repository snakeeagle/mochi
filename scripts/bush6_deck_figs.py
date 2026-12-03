"""Table and summary figures for deck section 5 (spec 9.4, 9.6), from ``summary.json``.

    PYTHONPATH=src python scripts/bush6_deck_figs.py

Writes ``results/bush6_contact/figures/deck/*.png`` (tables drawn as figures, the E_var phase
curves) with the numbers in ``.dat`` / ``.csv`` beside them.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import bush6_compare as C  # noqa: E402

from mochi.common import preflight  # noqa: E402

FIG = C.FIG / "deck"
VERDICT_COLOUR = {"쓸 수 있음": "#cfe8cf", "부분적": "#fbe7b5", "쓸 수 없음": "#f4c7c3"}


def table_png(path: Path, header: list[str], rows: list[list[str]], widths: list[float], *,
              cell_colours: list[list[str]] | None = None, size=(6.4, 2.6), font=12) -> None:
    plt = C._plt()
    fig, ax = plt.subplots(figsize=size)
    ax.axis("off")
    tbl = ax.table(cellText=rows, colLabels=header, colWidths=widths, loc="center", cellLoc="center")
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(font)
    tbl.scale(1.0, 1.45)
    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor("#888888")
        cell.set_linewidth(0.6)
        if r == 0:
            cell.set_facecolor("#1B2530")
            cell.get_text().set_color("white")
            cell.get_text().set_fontweight("bold")
        elif cell_colours is not None:
            cell.set_facecolor(cell_colours[r - 1][c])
        s = cell.get_text().get_text()
        if "$" in s and any("가" <= ch <= "힣" for ch in s):
            cell.get_text().set_fontfamily(C.KR)  # mixed Hangul + mathtext (no fallback)
    C.fix_mixed_fonts(fig)
    for t in fig.findobj(lambda a: hasattr(a, "get_text") and hasattr(a, "set_fontfamily")):
        s = t.get_text() if callable(getattr(t, "get_text", None)) else ""
        if isinstance(s, str) and "$" not in s and any("가" <= ch <= "힣" for ch in s):
            t.set_fontfamily(C.KR)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    with open(path.with_suffix(".csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


def model_table() -> None:
    header = ["", "현재 9 자유도", "M0", "M1", "M2"]
    rows = [
        ["자유도", "9", "6", "7", "6 (+ 입력 3)"],
        ["롤러 위치", "저널 유막 (Ocvirk)", "처방", "처방 ($O_b = O_c$)", "9 자유도 재생"],
        ["롤러 자세", "모멘트 평형", "처방", "모멘트 평형", "9 자유도 재생"],
        ["부시 힘", "Reynolds 막 + G–T", "G–T 절점", "G–T 절점", "G–T 절점"],
        ["감쇠", "압착 막", "–", "접촉 감쇠 $\\chi$", "접촉 감쇠 $\\chi$"],
    ]
    table_png(FIG / "model_table.png", header, rows, [0.15, 0.31, 0.13, 0.22, 0.19], size=(6.6, 2.4), font=11)


def verdict_table(summary: dict) -> None:
    header = ["조건", "면", "M1-A 일치", "M1-B 일치", "M1-B 전환각 차", "M1-B 판정"]
    rows, colours = [], []
    for key in C.B.CONDITION_KEYS:
        cond = summary[key]
        for face in C.FACES:
            a = cond["faces"].get("M1-A", {}).get(face)
            b = cond["faces"].get("M1-B", {}).get(face)
            v = cond["verdicts"].get("M1-B", {}).get(face, "–")
            dth = b["transition_diff_deg"] if b else float("nan")
            rows.append([
                C.COND_KO[key], C.FACE_KO[face],
                f"{a['agreement'] * 100:.0f} %" if a else "–",
                f"{b['agreement'] * 100:.0f} %" if b else "–",
                ("대응 없음" if not np.isfinite(dth) else f"{dth:.1f}°") if b else "–",
                v,
            ])
            colours.append(["white"] * 5 + [VERDICT_COLOUR.get(v, "white")])
    table_png(FIG / "verdict_table.png", header, rows, [0.13, 0.15, 0.15, 0.15, 0.2, 0.17], cell_colours=colours, size=(6.6, 3.4), font=11)


def exp_table(exp: dict) -> None:
    models = [m for m in C.MODELS if m in exp["faces"][C.FACES[0]]["metrics"]]
    header = ["면"] + [C.LABEL[m] if m != "9dof" else "현재" for m in models] + ["1위"]
    rows, colours = [], []
    for face in C.FACES:
        f = exp["faces"][face]
        row = [C.FACE_KO[face]]
        for m in models:
            met = f["metrics"][m]
            row.append(f"{met['E_var_um']:.1f} / {met['r_min']:.2f}")
        first = f["rank"]["first"]
        tag = C.LABEL[first] if first != "9dof" else "현재"
        if f["rank"]["tie"]:
            second = f["rank"]["higher_r_min_of_top2"]
            tag = f"구별 불가 ({C.LABEL[second] if second != '9dof' else '현재'})"
        row.append(tag)
        rows.append(row)
        colours.append(["white"] + ["#e8f0e0" if m == first else "white" for m in models] + ["white"])
    table_png(FIG / "exp_table.png", header, rows, [0.13] + [0.15] * len(models) + [0.2], cell_colours=colours, size=(6.6, 2.2), font=10)


def exp_phase_figs(key: str = "pc2") -> None:
    path = C.OUT / key / "exp_compare.csv"
    if not path.exists():
        return
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    plt = C._plt()
    for face in C.FACES:
        fig, ax = plt.subplots(figsize=(4.8, 3.0))
        cols = {}
        for m in C.MODELS:
            sel = [r for r in rows if r["face"] == face and r["model"] == m]
            if not sel:
                continue
            sh = np.array([float(r["shift_deg"]) for r in sel])
            ev = np.array([float(r["E_var_um"]) for r in sel])
            ax.plot(sh, ev, label=C.LABEL[m], **C.STYLE[m])
            cols["shift_deg"] = sh
            cols[m.replace("-", "_")] = ev
        ax.set_xlabel("실험 크랭크각 이동 (°)")
        ax.set_ylabel(r"$E_\mathrm{var}$ ($\mu$m)")
        C._legend_above(ax, ncol=3)
        C._save(fig, FIG / f"exp_phase_{face}.png", cols, f"E_var vs experiment phase shift, {face}")


def validation_table(val: dict) -> None:
    def fmt(name, crit, got):
        r = val.get(name, {})
        ok = r.get("pass")
        return [name, crit, got(r) if r and r.get("pass") is not None else "–", "통과" if ok else ("실패" if ok is False else "–")]

    rows = [
        fmt("V1", r"$|F|<10^{-6}$ N, $|M|<10^{-9}$ N·m", lambda r: f"{r['max_force_n']:.0e} N, {r['max_moment_nm']:.0e} N·m"),
        fmt("V2", "위치 $10^{-3}$ µm", lambda r: f"{r['max_position_um']:.1e} µm"),
        fmt("V3", "상대 오차 $<10^{-6}$", lambda r: f"{r['max_relative_error']:.0e}"),
        fmt("V4", "$c_e$ 0.7–0.9", lambda r: f"$c_e$ = {r['c_e_at_300']:.3f}"),
        fmt("V5", "0.2 µm, 0.02 mrad", lambda r: f"{r['max_position_diff_um']:.2g} µm, {r['max_angle_diff_mrad']:.2g} mrad"),
        fmt("V5_friction_free_control", "마찰 끔, 기준 같음", lambda r: f"{r['max_position_diff_um']:.2g} µm, {r['max_angle_diff_mrad']:.2g} mrad"),
        fmt("V6_pc2", r"$<10^{-6}$ N·m", lambda r: f"{r['max_rotor_residual_nm']:.0e} N·m"),
        fmt("V6_seer_a", r"$<10^{-6}$ N·m", lambda r: f"{r['max_rotor_residual_nm']:.0e} N·m"),
        fmt("V7", "$10^{-9}$ m", lambda r: f"{r['max_gap_diff_m']:.0e} m"),
        fmt("V8", "중앙값 < 0.5 µm", lambda r: f"{max(r[f]['median_abs_diff_um'] for f in C.FACES):.1e} µm"),
    ]
    rows = [[r[0].replace("_friction_free_control", " 대조"), *r[1:]] for r in rows]
    colours = [["white", "white", "white", "#cfe8cf" if r[3] == "통과" else "#f4c7c3"] for r in rows]
    table_png(FIG / "validation_table.png", ["검증", "기준", "결과", "판정"], rows, [0.16, 0.34, 0.36, 0.12], cell_colours=colours, size=(6.6, 3.6), font=10)


def case_table(summary: dict) -> None:
    header = ["케이스", "SEER A 판정", "제품압력 판정", "판정 뒤집힘"]
    rows, colours = [], []
    for cid in ["M1-B"] + list(C.B.SENSITIVITY):
        r = [cid.replace("M1-B_", "M1-B ")]
        flip = []
        col = ["white"]
        for key in C.B.CONDITION_KEYS:
            s = summary[key].get("sensitivity", {}).get(cid)
            r.append(s["overall"] if s else "–")
            col.append(VERDICT_COLOUR.get(s["overall"], "white") if s else "white")
            if s and s["flips_verdict"]:
                flip.append(C.COND_KO[key])
        r.append(", ".join(flip) if flip else "–")
        col.append("white")
        rows.append(r)
        colours.append(col)
    table_png(FIG / "sensitivity_table.png", header, rows, [0.28, 0.22, 0.22, 0.22], cell_colours=colours, size=(6.6, 3.8), font=10)


def main() -> int:
    preflight.guard_results([C.OUT], label="bush6_deck_figs")
    summary = json.loads((C.OUT / "summary.json").read_text(encoding="utf-8"))
    model_table()
    verdict_table(summary)
    exp_path = C.OUT / "pc2" / "exp_rank.json"
    if exp_path.exists():
        exp_table(json.loads(exp_path.read_text(encoding="utf-8")))
    exp_phase_figs()
    if summary.get("validation"):
        validation_table(summary["validation"])
    case_table(summary)
    print("written to", FIG)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
