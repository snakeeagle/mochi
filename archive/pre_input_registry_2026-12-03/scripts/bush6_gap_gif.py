"""Gap GIFs of the film-less contact model vs the 9-DOF model (spec 9.3) and print stills (A5).

    PYTHONPATH=src python scripts/bush6_gap_gif.py

Reads ``results/bush6_contact/<cond>/gap_field.npz`` (``bush6_compare.py``) and, for the product
pressure, the phase-binned experiment. Slides: the GIF pair ``gap_<face>_h.gif`` (h(s)) and
``gap_<face>_hmin.gif`` (h_min(theta), moving theta), film 9-DOF vs G-T 7 statics, one fixed y range
per face (GROOVE_ARC_GAS_FIX 9). Appendix: ``results/bush6_contact/<cond>/gif/gap_<face>.gif``
(72 frames from theta = 45 deg, 5 deg steps, 10 frame/s, loop), the variation-component GIFs
``gap_<face>_variation.gif`` (pc2), the first-frame PNG of each, and the 3 x 4 print stills used
in the deck appendix (``results/bush6_contact/<cond>/stills/gap_<face>_stills.png``).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import bush6_compare as C  # noqa: E402

OUT = C.OUT
ROOT = C.ROOT
FRAMES_DEG = (45.0 + 5.0 * np.arange(72)) % 360.0
FPS = 10
NOTE = "M0–M2의 접촉 중 간극은 G–T 거칠기 접촉이 정하는 값이며 막 두께가 아니다"


def load_fields(key: str):
    z = np.load(OUT / key / "gap_field.npz")
    fields = {}
    for m in C.MODELS:
        tag = m.replace("-", "_")
        if f"{tag}__in_curved" in z:
            fields[m] = {face: z[f"{tag}__{face}"] for face in C.FACES}
    return z["theta_deg"], z["s_curved_mm"], z["s_flat_mm"], fields


def exp_binned(key: str):
    if key != "pc2":
        return None
    model = C.datum_model(key)
    exp = C.load_experiment("flat_plate", model)
    if exp is None:
        return None
    out = {}
    for face in C.FACES:
        med, q1, q3 = C.bin_experiment(exp[face])
        out[face] = (med * 1e6, q1 * 1e6, q3 * 1e6)
    return out


def _frame_index(theta_deg):
    return int(round(theta_deg / 0.5)) % 720


def make_gif(key: str, face: str, theta, s, fields, exp, variation: bool = False) -> Path:
    plt = C._plt()
    from PIL import Image

    gif_dir = OUT / key / "gif"
    gif_dir.mkdir(parents=True, exist_ok=True)
    models = [m for m in C.MODELS if m in fields]
    h = {m: fields[m][face] * 1e6 for m in models}
    ex = None
    if exp is not None:
        med, q1, q3 = exp[face]
        ex = (med, q1, q3)
    if variation:
        for m in models:
            h[m] = h[m] - np.nanmedian(h[m])
        if ex is not None:
            c = np.nanmedian(ex[0])
            ex = (ex[0] - c, ex[1] - c, ex[2] - c)
    vals = [h[m] for m in models]
    if ex is not None:
        vals += [ex[1], ex[2]]
    lo = min(np.nanmin(v) for v in vals)
    hi = max(np.nanmax(v) for v in vals)
    lo = min(lo, 0.0)
    pad = 0.1 * (hi - lo)
    ylim = (lo - pad, hi + pad)
    hmin = {m: np.nanmin(h[m], axis=1) for m in models}
    exp_hmin = np.array([np.nanmin(r) if np.isfinite(r).any() else np.nan for r in ex[0]]) if ex is not None else None
    hm_lo = min(np.nanmin(v) for v in hmin.values())
    hm_hi = max(np.nanmax(v) for v in hmin.values())
    if exp_hmin is not None:
        hm_lo, hm_hi = min(hm_lo, np.nanmin(exp_hmin)), max(hm_hi, np.nanmax(exp_hmin))
    hm_pad = 0.1 * (hm_hi - hm_lo + 1e-9)
    images = []
    first_png = None
    for k, tdeg in enumerate(FRAMES_DEG):
        j = _frame_index(tdeg)
        fig = plt.figure(figsize=(4.9, 3.8))
        ax = fig.add_axes([0.15, 0.38, 0.82, 0.40])
        ax2 = fig.add_axes([0.15, 0.09, 0.82, 0.15])
        ax.axhline(0.0, color="black", lw=0.6)
        if not variation:
            ax.axhline(C.FOUR_SIGMA_UM, color="#888888", lw=0.9, ls="-.")
        if ex is not None:
            b = int(round(tdeg / 5.0)) % 72
            ax.fill_between(s, ex[1][b], ex[2][b], color="#cccccc", lw=0, label="실험 IQR")
            ax.plot(s, ex[0][b], "o", ms=2.5, color="#444444", label="실험 중앙값")
        for m in models:
            ax.plot(s, h[m][j], label=C.LABEL[m], **C.STYLE[m])
        ax.set_xlim(s[0], s[-1])
        ax.set_ylim(*ylim)
        ax.set_ylabel(r"$h$ ($\mu$m)" if not variation else r"$h-\tilde h$ ($\mu$m)", fontsize=12)
        ax.tick_params(labelsize=10)
        ax.set_xlabel(r"$s$ (mm)" + ("    리세스 쪽 ← → 마우스 쪽"), fontsize=10)
        ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=4, fontsize=7.5, borderaxespad=0.0,
                  handlelength=1.6, columnspacing=0.8, frameon=False)
        fig.text(0.15, 0.985, f"{C.COND_KO[key]}  {C.FACE_KO[face]}   " + rf"$\theta$ = {tdeg:5.1f}°", fontsize=11, va="top")
        zone = "토출 제트 구간 0–90°" if tdeg < 90 else ("흡입 제트 구간 180–270°" if 180 <= tdeg < 270 else "")
        if zone:
            fig.text(0.97, 0.985, zone, fontsize=9, va="top", ha="right", color="#a0522d" if tdeg < 90 else "#1f4fbf")
        if ex is not None:
            fig.text(0.97, 0.005, "실험: 절대 수준 ±수십 µm 불확실, 위상 nominal", fontsize=7, ha="right", va="bottom", color="#444444")
        fig.text(0.15, 0.005, "간극: G–T 접촉 값, 막 두께 아님", fontsize=7, ha="left", va="bottom", color="#444444")
        C._shade_jets(ax2)
        for m in models:
            ax2.plot(theta, hmin[m], **{**C.STYLE[m], "lw": 0.9 * C.STYLE[m]["lw"]})
        if exp_hmin is not None:
            ax2.plot(C.BIN_DEG, exp_hmin, "o", ms=1.8, color="#444444")
        ax2.axvline(tdeg, color="black", lw=0.8)
        ax2.set_xlim(0, 360)
        ax2.set_ylim(hm_lo - hm_pad, hm_hi + hm_pad)
        ax2.set_xticks(range(0, 361, 90))
        ax2.tick_params(labelsize=8)
        ax2.set_ylabel(r"$h_\mathrm{min}$", fontsize=9)
        C.fix_mixed_fonts(fig)
        fig.canvas.draw()
        rgba = np.asarray(fig.canvas.buffer_rgba())
        img = Image.fromarray(rgba[:, :, :3])
        if k == 0:
            first_png = gif_dir / f"gap_{face}{'_variation' if variation else ''}_first.png"
            fig.savefig(first_png, dpi=200, facecolor="white")
        plt.close(fig)
        images.append(img.convert("P", palette=Image.ADAPTIVE, colors=128))
    path = gif_dir / f"gap_{face}{'_variation' if variation else ''}.gif"
    images[0].save(path, save_all=True, append_images=images[1:], duration=int(1000 / FPS), loop=0, optimize=True)
    return path


#: Models of the slide GIF pair (GROOVE_ARC_GAS_FIX 9.1): film 9-DOF and G-T 7 DOF statics.
PAIR_MODELS = ("9dof", "M1-A")
PAIR_LABEL = {"9dof": "유막 9 자유도", "M1-A": "G-T 7 자유도 (정역학)"}
PAIR_STYLE = {
    "9dof": {"color": "#000000", "ls": "-", "lw": 1.8},
    "M1-A": {"color": "#1f4fbf", "ls": "--", "lw": 1.6},
}
EXP_GRAY = "#8a8a8a"
FRAME_MS = int(1000 / FPS)
THETA = np.arange(720) * 0.5


def _tick_step(lo: float, hi: float) -> float:
    """1, 2 or 5 um, whichever gives 4-6 ticks (else the one closest to 5 ticks)."""

    best = None
    for step in (1.0, 2.0, 5.0, 10.0, 20.0):
        n = int(np.floor(hi / step) - np.ceil(lo / step)) + 1
        if 4 <= n <= 6:
            return step
        score = abs(n - 5)
        if best is None or score < best[0]:
            best = (score, step)
    return best[1]


def pair_range(h: dict, hmin: dict, frames) -> tuple[float, float, float]:
    """Model y range of one face, fixed for both GIFs (spec 9.4, rule fixed before the result)."""

    vals = np.concatenate([np.ravel(h[m][frames]) for m in h] + [np.ravel(hmin[m]) for m in hmin])
    vals = vals[np.isfinite(vals)]
    lo = min(0.0, float(np.percentile(vals, 1))) - 0.5
    hi = max(float(np.percentile(vals, 99)) * 1.1, 5.0)
    return lo, hi, _tick_step(lo, hi)


def exp_range(ex) -> tuple[float, float]:
    vals = np.concatenate([np.ravel(a) for a in ex])
    vals = vals[np.isfinite(vals)]
    lo, hi = float(np.percentile(vals, 1)), float(np.percentile(vals, 99))
    pad = 0.1 * (hi - lo)
    return lo - pad, hi + pad


def _clip_marks(ax, x, y, hi):
    over = np.isfinite(y) & (y > hi)
    if over.any():
        ax.plot(np.asarray(x)[over], np.full(int(over.sum()), hi), "^", ms=4, color="#c00000",
                clip_on=False, zorder=6)


def _to_gif_frame(fig, dpi=200):
    import io

    from PIL import Image

    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, facecolor="white")
    buf.seek(0)
    img = Image.open(buf).convert("RGB")
    return img.convert("P", palette=Image.ADAPTIVE, colors=64)


def _twin_exp(ax, elo, ehi):
    a2 = ax.twinx()
    a2.set_ylim(elo, ehi)
    a2.set_ylabel("실험 h (µm)", color=EXP_GRAY, fontsize=10, fontfamily=C.KR)
    a2.tick_params(axis="y", colors=EXP_GRAY, labelsize=9)
    a2.spines["right"].set_color(EXP_GRAY)
    ax.set_zorder(a2.get_zorder() + 1)
    ax.patch.set_visible(False)
    return a2


def make_gif_pair(key: str, face: str, theta, s, fields, exp) -> dict:
    """h(s) GIF and h_min(theta) GIF on the same 72 frames and the same model y range."""

    plt = C._plt()
    gif_dir = OUT / key / "gif"
    gif_dir.mkdir(parents=True, exist_ok=True)
    models = [m for m in PAIR_MODELS if m in fields]
    h = {m: fields[m][face] * 1e6 for m in models}
    hmin = {m: np.nanmin(h[m], axis=1) for m in models}
    frames = [_frame_index(t) for t in FRAMES_DEG]
    lo, hi, step = pair_range(h, hmin, frames)
    ex = exp[face] if exp is not None else None
    exp_hmin = None
    elo = ehi = None
    if ex is not None:
        elo, ehi = exp_range(ex)
        with np.errstate(all="ignore"):
            exp_hmin = np.array([np.nanmin(r) if np.isfinite(r).any() else np.nan for r in ex[0]])
    ticks = np.arange(np.ceil(lo / step) * step, hi + 1e-9, step)
    clipped = {}
    for m in models:
        top_h = float(np.nanmax(h[m][frames]))
        top_m = float(np.nanmax(hmin[m]))
        if max(top_h, top_m) > hi:
            if top_m >= top_h:
                where = float(THETA[int(np.nanargmax(hmin[m]))])
            else:
                where = float(FRAMES_DEG[int(np.nanargmax(np.nanmax(h[m][frames], axis=1)))])
            clipped[m] = {"max_um": max(top_h, top_m), "theta_deg": where}

    def zone_of(t):
        if t < 90:
            return "토출 제트 구간 0–90°", "#a0522d"
        if 180 <= t < 270:
            return "흡입 제트 구간 180–270°", "#1f4fbf"
        return "", ""

    left, right = [], []
    for tdeg in FRAMES_DEG:
        j = _frame_index(tdeg)
        b = int(round(tdeg / 5.0)) % 72
        # ---- left: h(s) ----
        fig = plt.figure(figsize=(3.35, 2.6))
        ax = fig.add_axes([0.19, 0.21, 0.63 if ex is not None else 0.77, 0.60])
        if ex is not None:
            a2 = _twin_exp(ax, elo, ehi)
            a2.fill_between(s, ex[1][b], ex[2][b], color="#e3e3e3", lw=0, zorder=0)
            a2.plot(s, ex[0][b], "o", ms=2.0, color=EXP_GRAY, zorder=1)
        ax.axhline(0.0, color="black", lw=0.6)
        ax.axhline(C.FOUR_SIGMA_UM, color="#888888", lw=0.8, ls="-.")
        for m in models:
            ax.plot(s, np.clip(h[m][j], None, hi), **PAIR_STYLE[m])
            _clip_marks(ax, s, h[m][j], hi)
        ax.set_xlim(s[0], s[-1])
        ax.set_ylim(lo, hi)
        ax.set_yticks(ticks)
        ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=12)
        ax.tick_params(labelsize=9)
        ax.set_xlabel(r"$s$ (mm)   리세스 쪽 ← → 마우스 쪽", fontsize=9)
        fig.text(0.02, 0.985, f"{C.COND_KO[key]} {C.FACE_KO[face]}  " + rf"$\theta$ = {tdeg:.0f}°",
                 fontsize=10, va="top")
        z, zc = zone_of(tdeg)
        if z:
            fig.text(0.98, 0.905, z, fontsize=8, va="top", ha="right", color=zc)
        C.fix_mixed_fonts(fig)
        left.append(_to_gif_frame(fig))
        plt.close(fig)
        # ---- right: h_min(theta), moving theta ----
        fig = plt.figure(figsize=(3.9, 2.7))
        ax = fig.add_axes([0.16, 0.18, 0.67 if ex is not None else 0.80, 0.62])
        C._shade_jets(ax)
        if exp_hmin is not None:
            a2 = _twin_exp(ax, elo, ehi)
            a2.plot(C.BIN_DEG, exp_hmin, "o", ms=2.2, color="#bdbdbd", zorder=1)
            a2.plot([C.BIN_DEG[b]], [exp_hmin[b]], "o", ms=5, color="#4d4d4d", zorder=2)
        ax.axhline(0.0, color="black", lw=0.6)
        ax.axhline(C.FOUR_SIGMA_UM, color="#888888", lw=0.8, ls="-.")
        for m in models:
            ax.plot(THETA, np.clip(hmin[m], None, hi), label=PAIR_LABEL[m], **PAIR_STYLE[m])
            _clip_marks(ax, THETA, hmin[m], hi)
            ax.plot([tdeg], [min(hmin[m][j], hi)], "o", ms=6, color=PAIR_STYLE[m]["color"], zorder=7)
        ax.axvline(tdeg, color="#c00000", lw=1.0)
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 90))
        ax.set_ylim(lo, hi)
        ax.set_yticks(ticks)
        ax.set_xlabel(r"$\theta$ (°)", fontsize=12)
        ax.set_ylabel(r"$h_\mathrm{min}$ ($\mu$m)", fontsize=12)
        ax.tick_params(labelsize=9)
        ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=2, fontsize=8, frameon=False,
                  borderaxespad=0.0, handlelength=1.8, columnspacing=0.8)
        C.fix_mixed_fonts(fig)
        right.append(_to_gif_frame(fig))
        plt.close(fig)
    paths = {}
    for name, imgs in (("h", left), ("hmin", right)):
        path = gif_dir / f"gap_{face}_{name}.gif"
        imgs[0].save(path, save_all=True, append_images=imgs[1:], duration=FRAME_MS, loop=0, optimize=True)
        paths[name] = path
    return {
        "face": face,
        "condition": key,
        "y_range_um": [lo, hi],
        "tick_um": step,
        "exp_range_um": [elo, ehi] if ex is not None else None,
        "clipped": clipped,
        "files": {k: str(v.relative_to(ROOT)) for k, v in paths.items()},
        "size_mb": {k: v.stat().st_size / 1e6 for k, v in paths.items()},
    }


def check_pair(paths: dict) -> dict:
    """Frame count, per-frame duration and loop of the two GIFs must match (spec 9.5)."""

    from PIL import Image

    info = {}
    for k, rel in paths.items():
        im = Image.open(ROOT / rel)
        durs = []
        for i in range(im.n_frames):
            im.seek(i)
            durs.append(im.info.get("duration"))
        info[k] = {"frames": im.n_frames, "durations": sorted(set(durs)), "loop": im.info.get("loop")}
    a, b = info["h"], info["hmin"]
    info["match"] = bool(
        a["frames"] == b["frames"] == 72 and a["durations"] == b["durations"] and a["loop"] == b["loop"] == 0
    )
    return info


def contact_sheet(key: str, face: str, paths: dict) -> Path:
    """theta = 45, 135, 225, 315 deg frames of both GIFs side by side (LibreOffice shows frame 0)."""

    from PIL import Image

    rows = []
    for tdeg in (45.0, 135.0, 225.0, 315.0):
        k = int(round((tdeg - 45.0) / 5.0)) % 72
        pair = []
        for name in ("h", "hmin"):
            im = Image.open(ROOT / paths[name])
            im.seek(k)
            pair.append(im.convert("RGB"))
        row = Image.new("RGB", (pair[0].width + pair[1].width, max(p.height for p in pair)), "white")
        row.paste(pair[0], (0, 0))
        row.paste(pair[1], (pair[0].width, 0))
        rows.append(row)
    sheet = Image.new("RGB", (max(r.width for r in rows), sum(r.height for r in rows)), "white")
    y = 0
    for r in rows:
        sheet.paste(r, (0, y))
        y += r.height
    out = OUT / key / "gif" / f"check_{face}_pair.png"
    sheet.save(out)
    return out


def make_stills(key: str, face: str, s, fields) -> Path:
    """3 x 4 print panel, theta = 0..330 deg every 30 deg, 4 models (no M2) -- deck appendix."""

    plt = C._plt()
    folder = OUT / key / "stills"
    folder.mkdir(parents=True, exist_ok=True)
    models = [m for m in C.STILL_MODELS if m in fields]
    allv = [fields[m][face][_frame_index(t)] * 1e6 for m in models for t in range(0, 360, 30)]
    lo = min(min(np.nanmin(v) for v in allv), 0.0)
    hi = max(np.nanmax(v) for v in allv)
    pad = 0.1 * (hi - lo)
    fig, axes = plt.subplots(3, 4, figsize=(9.6, 5.6), sharex=True, sharey=True)
    for i, t in enumerate(range(0, 360, 30)):
        ax = axes[i // 4, i % 4]
        ax.axhline(0, color="black", lw=0.5)
        ax.axhline(C.FOUR_SIGMA_UM, color="#888888", lw=0.7, ls="-.")
        for m in models:
            ax.plot(s, fields[m][face][_frame_index(t)] * 1e6, label=C.LABEL[m], **{**C.STYLE[m], "lw": 0.8 * C.STYLE[m]["lw"]})
        ax.set_title(rf"$\theta$ = {t}°", fontsize=10)
        ax.set_ylim(lo - pad, hi + pad)
        ax.tick_params(labelsize=8)
    for ax in axes[-1]:
        ax.set_xlabel(r"$s$ (mm)", fontsize=10)
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$h$ ($\mu$m)", fontsize=10)
    axes[0, 0].legend(loc="lower left", bbox_to_anchor=(0.0, 1.25, 4.4, 0.2), mode="expand", ncol=4, fontsize=9, borderaxespad=0.0)
    C.fix_mixed_fonts(fig)
    fig.tight_layout()
    path = folder / f"gap_{face}_stills.png"
    fig.savefig(path, dpi=200, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    return path


def main() -> int:
    import json

    report = []
    for key in C.B.CONDITION_KEYS:
        theta, s_c, s_f, fields = load_fields(key)
        exp = exp_binned(key)
        for face in C.FACES:
            s = s_c if face.endswith("curved") else s_f
            info = make_gif_pair(key, face, theta, s, fields, exp)
            info["check"] = check_pair(info["files"])
            info["contact_sheet"] = str(contact_sheet(key, face, info["files"]).relative_to(ROOT))
            report.append(info)
            print(json.dumps(info, ensure_ascii=False, default=float), flush=True)
            # Appendix forms are kept: variation GIFs (A5-12..15) and print stills (A5-3..10).
            if exp is not None:
                print(make_gif(key, face, theta, s, fields, exp, variation=True), flush=True)
            print(make_stills(key, face, s, fields), flush=True)
    (OUT / "gif_pair_report.json").write_text(
        json.dumps(report, indent=1, ensure_ascii=False, default=float), encoding="utf-8"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
