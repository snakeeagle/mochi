"""Discharge side of the test shots: the vane flank and the bush flat, both edges from the image.

    python scripts/discharge_edges_testshot.py ["field_kit/results/Pressure condition 2/2700 RPM"]

In the C001H001S*.bmp test shots (no manual points) the discharge bush flat and the vane flank run
side by side for most of the image height, separated by a dark band (both chamfers + the gap). If
the bow of the vane flank comes from the optics, a straight edge next to it (the bush flat) bends
the same way at the same rows; if it is the vane's own edge, the bush flat stays straight. Per
block of N image rows (N = 9): the darkest column of the band, then the dark-gap onset on each side
(first crossing of I_dark + q (I_bright - I_dark), q = 0.2, scanning out of the band; I_bright =
median of the face 8-20 px beyond). Each edge gets its own straight-line fit; residuals, the band
width and the correlation of the two bows are compared, and the vane-flank bow is set against the
mean bow of the 2700 rpm footage (vane_bow_10f_q0.2). Writes a work folder (bench/runs.py naming),
each PNG with its Tecplot .dat.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

from bench import field as F  # noqa: E402
from bench import runs as R  # noqa: E402

Q = 0.2
NB = 9
STEP = 0.25
FACE = (8.0, 20.0)  # px beyond the band edge: face brightness
SEARCH = (380, 470)  # image columns holding the band


def _cross(x, p, lev):
    """First sub-pixel position along x where p rises above lev (x ordered away from the band)."""

    above = p > lev
    if not above.any() or above[0]:
        return np.nan
    j = int(np.argmax(above))
    return float(x[j - 1] + (lev - p[j - 1]) / (p[j] - p[j - 1]) * (x[j] - x[j - 1]))


def edges(img: np.ndarray, centre: np.ndarray, nb: int = NB) -> np.ndarray:
    """Rows of [row, col_bush_edge, col_vane_edge, I_dark, I_bush, I_vane] per block."""

    cols = np.arange(img.shape[1])
    out = []
    for r0 in range(0, img.shape[0] - nb + 1, nb):
        blk = np.arange(r0, r0 + nb)
        rc = float(blk.mean())
        c0 = float(np.interp(rc, np.arange(len(centre)), centre))
        t = np.arange(-30.0, 30.0 + STEP / 2, STEP)
        p = np.mean([np.interp(c0 + t, cols, img[r]) for r in blk], axis=0)
        core = np.abs(t) <= 8
        i0 = np.flatnonzero(core)[np.argmin(p[core])]
        dark = float(np.percentile(p[np.abs(t - t[i0]) <= 3], 20))
        res = [rc]
        lv = {}
        for side, sgn in (("bush", -1), ("vane", 1)):
            x = sgn * (t - t[i0])  # distance out of the band on this side
            o = np.argsort(x)
            xs, ps = x[o], p[o]
            keep = xs >= 0
            xs, ps = xs[keep], ps[keep]
            e = _cross(xs, ps, dark + Q * (np.median(ps[xs >= FACE[0]]) - dark))
            if not np.isnan(e):
                face = ps[(xs >= e + FACE[0]) & (xs <= e + FACE[1])]
                bright = float(np.median(face)) if len(face) else np.nan
                e = _cross(xs, ps, dark + Q * (bright - dark))
            else:
                bright = np.nan
            res.append(c0 + t[i0] + sgn * e if not np.isnan(e) else np.nan)
            lv[side] = bright
        out.append(res + [dark, lv["bush"], lv["vane"]])
    return np.array(out)


def band_centre(img: np.ndarray) -> np.ndarray:
    """Column of the dark band per row: minimum of the 31-row mean profile, smoothed by a line."""

    lo, hi = SEARCH
    rows = np.arange(img.shape[0])
    m = np.array(
        [img[max(0, r - 15) : r + 16, lo:hi].mean(0).argmin() + lo for r in rows], float
    )
    good = np.abs(m - np.median(m)) < 15
    return np.polyval(np.polyfit(rows[good], m[good], 1), rows)


def line_fit(y, x, cut=None):
    keep = ~np.isnan(x)
    for _ in range(10):
        c = np.polyfit(y[keep], x[keep], 1)
        e = x - np.polyval(c, y)
        if cut is None:
            break
        new = ~np.isnan(x) & (np.abs(e) <= cut)
        if (new == keep).all():
            break
        keep = new
    return c, e, keep


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    t0 = time.time()
    files = sorted(case.glob("C001H001S*.bmp"))
    s = dict(F.DEFAULTS)
    out = R.new_dir(case, R.name("discharge_edges", len(files), "testshot", f"q{Q:g}"))
    plt = F._pyplot()
    plt.rcParams["font.size"] = 11

    ref = None
    bow_ref = case / "old" / "vane_bow_10f_q0.2" / "bow_Vane_D.csv"
    if bow_ref.exists():
        a = np.genfromtxt(bow_ref, delimiter=",", names=True, encoding="utf-8-sig")
        ref = (a["row_px"], a["mean"])

    per = []
    for path in files:
        img = F.read_frame(path, s).astype(float)
        e = edges(img, band_centre(img))
        y = e[:, 0]
        # bush flat: rows where the bush face is bright enough to show (fillets excluded below)
        bush_ok = (e[:, 4] - e[:, 3] > 15) & (y > 300) & (y < 880)
        xb = np.where(bush_ok, e[:, 1], np.nan)
        cb, eb, kb = line_fit(y, xb, cut=4.0)
        cv, ev, kv = line_fit(y, e[:, 2], cut=6.0)
        per.append((path, e, cb, eb, kb, cv, ev, kv))

    # residuals of both edges (bush flat, vane flank) and the band width, per shot
    names = [p.stem for p in files]
    for key, lab in (("bush", "토출 부시 평면"), ("vane", "베인 토출 쪽 측면")):
        fig, ax = plt.subplots(figsize=(6.4, 3.8))
        tab = []
        for i, (path, e, cb, eb, kb, cv, ev, kv) in enumerate(per):
            y = e[:, 0]
            r, k = (eb, kb) if key == "bush" else (ev, kv)
            ax.plot(y[k], r[k], "-", lw=1.0, color=f"C{i}", label=path.stem[-3:])
            tab += [[i + 1, float(a), float(b), int(c)] for a, b, c in zip(y, r, k, strict=True)
                    if not np.isnan(b)]
        if key == "vane" and ref is not None:
            ax.plot(ref[0], ref[1] - np.nanmean(ref[1]), "k--", lw=1.2, label="2700 rpm 영상 평균")
        ax.axhline(0, color="k", lw=0.6)
        ax.set_xlabel("영상 세로 위치 (px)")
        ax.set_ylabel("직선에서 벗어난 양 (px)")
        ax.set_title(lab, fontsize=11)
        ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=9)
        fig.tight_layout()
        fig.savefig(out / f"residual_{key}.png", dpi=170)
        plt.close(fig)
        F._write_table(
            out / f"residual_{key}",
            f"{lab}: dark-gap onset (q = {Q}, {NB}-row blocks) minus its straight-line fit (px); "
            f"shot 1-{len(files)} = {', '.join(names)}; kept 1 = used in the fit",
            ["shot", "row_px", "resid_px", "kept"],
            tab,
        )

    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    tab = []
    for i, (path, e, *_rest) in enumerate(per):
        y = e[:, 0]
        w = e[:, 2] - e[:, 1]
        m = (y > 300) & (y < 880)
        ax.plot(y[m], w[m], "-", lw=1.0, color=f"C{i}", label=path.stem[-3:])
        tab += [[i + 1, float(a), float(b)] for a, b in zip(y[m], w[m], strict=True) if not np.isnan(b)]
    ax.set_xlabel("영상 세로 위치 (px)")
    ax.set_ylabel("어두운 띠 폭 (px)")
    ax.set_title("부시 평면 경계 → 베인 경계", fontsize=11)
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "band_width.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "band_width",
        "Dark band between the bush-flat edge and the vane-flank edge, column difference (px)",
        ["shot", "row_px", "width_px"],
        tab,
    )

    for path, e, cb, eb, kb, cv, ev, kv in per:
        y = e[:, 0]
        both = kb & kv
        q2 = lambda r, k: np.ptp(np.polyval(np.polyfit(y[k], r[k], 2), y[k]))  # noqa: E731
        corr = np.corrcoef(eb[both], ev[both])[0, 1]
        w = (e[:, 2] - e[:, 1])[both]
        print(f"{path.name}")
        print(f"  bush flat : rows {kb.sum()}, slope {cb[0]:+.5f}, RMS {np.sqrt(np.mean(eb[kb] ** 2)):.2f} px, "
              f"bow (2nd order) p-p {q2(eb, kb):.2f} px")
        print(f"  vane flank: rows {kv.sum()}, slope {cv[0]:+.5f}, RMS {np.sqrt(np.mean(ev[kv] ** 2)):.2f} px, "
              f"bow p-p {q2(ev, kv):.2f} px; same rows as bush: RMS {np.sqrt(np.mean(ev[both] ** 2)):.2f}")
        print(f"  correlation bush vs vane residual (common rows) {corr:+.2f}; band width "
              f"{np.mean(w):.2f} +- {np.std(w):.2f} px")
        if ref is not None:
            rr = np.interp(ref[0], y[kv], ev[kv], left=np.nan, right=np.nan)
            ok = ~np.isnan(rr) & ~np.isnan(ref[1])
            print(f"  vane bow vs 2700 rpm footage mean bow: correlation "
                  f"{np.corrcoef(rr[ok], ref[1][ok])[0, 1]:+.2f}")
    R.record(
        out,
        "discharge_edges",
        t0,
        {"rpm": 2700},
        frames=len(files),
        note="시험 촬영 BMP, 토출 쪽만: 부시 평면 경계와 베인 측면 경계 직선성 비교 (어두운 경계 q=0.2)",
    )
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
