"""Chamfer band width w of the vane and the roller groove from the photos with a 100 um reticle film
(Component_profile/Components_with_ref_length/{Vane,Ruler}; 'Ruler' = the roller, 2026-11-16).

Per photo: scale from the reticle ticks (100 um pitch): FFT of the high-passed image zero-padded to 2048,
strongest peak with a period of 12-19 px, parabolic refinement -> um/px. Band: chamfer_band.analyse
(E_edge / E_wall); reticle marks are removed by requiring a dark background beside the band
(face - background >= BG_MIN grey levels) and a band wider than W_MIN_PX; segments by chamfer_w_map.label_chain.
Outputs -> results/chamfer_profile/ref_length_w/ (summary.json, per-point csv, overlay PNGs)
"""
from __future__ import annotations
import csv, json, sys
from pathlib import Path
import numpy as np, cv2
sys.path.insert(0, str(Path(__file__).resolve().parent))
import chamfer_band as B  # noqa: E402
import chamfer_w_map as W  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "Component_profile/Components_with_ref_length"
OUT = ROOT / "results/chamfer_profile/ref_length_w"; (OUT / "overlay").mkdir(parents=True, exist_ok=True)
PITCH_UM = 100.0
PREV = {"Vane": dict(w_med=85, w_p10=72, w_p90=141, scale="11.19 um/px borrowed"),
        "Ruler": dict(w_med=66, w_p10=55, w_p90=75, scale="11.19 um/px borrowed")}


def tick_scale(g):
    g = g.astype(np.float32); g = g - cv2.GaussianBlur(g, (0, 0), 8)
    h, w = g.shape; N = 2048
    F = np.abs(np.fft.fft2(g * np.outer(np.hanning(h), np.hanning(w)), s=(N, N)))
    f = np.fft.fftfreq(N); FX, FY = np.meshgrid(f, f); fr = np.hypot(FX, FY)
    m = (fr > 1 / 19) & (fr < 1 / 12) & (FY >= 0)
    k = np.argmax(np.where(m, F, 0)); i, j = np.unravel_index(k, F.shape)
    def par(a, b, c):
        den = a - 2 * b + c; return 0.5 * (a - c) / den if den < 0 else 0.0
    di = par(F[(i - 1) % N, j], F[i, j], F[(i + 1) % N, j]); dj = par(F[i, (j - 1) % N], F[i, j], F[i, (j + 1) % N])
    fy = f[i] + di / N; fx = f[j] + dj / N
    per = 1 / np.hypot(fx, fy)
    snr = F[i, j] / np.median(F[m])
    return float(per), float(np.degrees(np.arctan2(fy, fx)) % 180), float(snr)


def main():
    BG_MIN, W_MIN_PX = float(sys.argv[1]) if len(sys.argv) > 1 else 40.0, 5.0
    rows, summ = [], {}
    for part in ("Vane", "Ruler"):
        per_photo = []
        for f in sorted((SRC / part).glob("*.jpg")):
            g = cv2.imread(str(f), 0)
            per, ang, snr = tick_scale(g); s_um = PITCH_UM / per
            pts = B.analyse(f)
            keep = [p for p in pts if p["ok"] and p["Iface"] - p["Ibg"] >= BG_MIN and p["w_px"] >= W_MIN_PX]
            labs = []
            for c in B.chain(keep):
                lab, _, _ = W.label_chain(c)
                labs += list(zip(c, lab))
            good_scale = snr >= 15
            ww = np.array([p["w_px"] for p, l in labs if l != "short"]) * s_um
            per_photo.append(dict(file=f.name, period_px=per, um_px=s_um, tick_dir_deg=ang, tick_snr=snr, scale_ok=bool(good_scale),
                                  n=int(len(ww)), w_med_um=float(np.median(ww)) if len(ww) else None))
            for p, l in labs:
                rows.append([part, f.name, l, p["ex"], p["ey"], p["wx"], p["wy"], p["w_px"], p["w_px"] * s_um, s_um, int(good_scale)])
            # overlay
            im = cv2.cvtColor(g, cv2.COLOR_GRAY2BGR)
            for p in pts:
                if p["ok"]:
                    cv2.circle(im, (int(p["x"]), int(p["y"])), 1, (120, 120, 120), -1)
            for p, l in labs:
                col = {"flat": (0, 200, 0), "arc_convex": (0, 0, 255), "arc_concave": (255, 160, 0), "fillet": (255, 0, 255)}.get(l, (0, 200, 255))
                cv2.line(im, (int(round(p["ex"])), int(round(p["ey"]))), (int(round(p["wx"])), int(round(p["wy"]))), col, 1)
            cv2.putText(im, f"{s_um:.3f} um/px  snr {snr:.0f}  n {len(ww)}  w med {np.median(ww) if len(ww) else float('nan'):.0f} um",
                        (8, 22), cv2.FONT_HERSHEY_SIMPLEX, 0.6, (0, 0, 255), 2)
            cv2.imwrite(str(OUT / "overlay" / f"{part}_{f.stem}.png"), im)
            print(f"{part:5s} {f.name[13:21]} {s_um:6.3f} um/px (period {per:6.2f}, snr {snr:5.1f}) pts {len(ww):4d} w med {np.median(ww) if len(ww) else float('nan'):6.1f} um", flush=True)
        summ[part] = per_photo
    with open(OUT / "w_points.csv", "w", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh); wr.writerow(["part", "photo", "segment", "ex", "ey", "wx", "wy", "w_px", "w_um", "um_px", "scale_ok"]); wr.writerows(rows)
    (OUT / "per_photo.json").write_text(json.dumps(summ, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
