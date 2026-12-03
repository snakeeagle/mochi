"""Before / after the 2026-10-10 flat-film tilt mirror on the IN (suction) piece.

The flat film is h(s) = h_c - side * phi_k * s (s along world +y on both pieces); before the fix
both pieces were solved with + phi_k * s and the film moment was added unmirrored, which is
right on OUT and inverts the wedge and its moment on IN. This reads the production orbits saved
before the fix (``results/pre_flat_tilt_fix_2026-10-10/cache_speed_sweep``) and after it
(``results/cache/speed_sweep``) and compares, at each speed:

* piece attitude range, flat and curved minimum separations, flat normal force and moment;
* the friction losses (bush films, seal contact, journal).

Writes ``results/data/flat_tilt_fix/compare_<rpm>rpm.dat`` (per-crank-angle traces, both
states) and ``results/data/flat_tilt_fix/summary.dat``, plus one figure per quantity in
``results/flat_tilt_fix/``.

Usage::

    python scripts/compare_flat_tilt_fix.py 1800 7200
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.film9.io import point_zone, write_dat  # noqa: E402

BEFORE = ROOT / "results/pre_flat_tilt_fix_2026-10-10/cache_speed_sweep"
AFTER = ROOT / "results/cache/speed_sweep"
DATA = ROOT / "results/data/flat_tilt_fix"
FIG = ROOT / "results/flat_tilt_fix"
KR = "Malgun Gothic"
UM, DEG = 1.0e6, 180.0 / np.pi

#: (key, label for the table, scale) -- scalar summary rows
SCALARS = [
    ("bush_friction_power_w", "bush films (W)", 1.0),
    ("flat_friction_power_w", "flat films (W)", 1.0),
    ("curved_friction_power_w", "curved films (W)", 1.0),
    ("seal_contact_friction_power_w", "seal contact (W)", 1.0),
    ("journal_friction_power_w", "journal (W)", 1.0),
    ("mean_seal_normal_force_n", "mean seal normal (N)", 1.0),
    ("mean_flat_asperity_load_n", "mean flat asperity load (N)", 1.0),
]
#: (npz key, short name, label, scale) -- per-crank-angle traces
TRACES = [
    ("in_piece_attitude_rad", "in_attitude_deg", r"흡입부 부시 자세각 $\varphi_s$ (°)", DEG),
    ("out_piece_attitude_rad", "out_attitude_deg", r"토출부 부시 자세각 $\varphi_d$ (°)", DEG),
    ("in_flat_separation_m", "in_flat_sep_um", "흡입부 평면 최소 분리 (µm)", UM),
    ("out_flat_separation_m", "out_flat_sep_um", "토출부 평면 최소 분리 (µm)", UM),
    ("in_curved_separation_m", "in_curved_sep_um", "흡입부 곡면 최소 분리 (µm)", UM),
    ("out_curved_separation_m", "out_curved_sep_um", "토출부 곡면 최소 분리 (µm)", UM),
    ("ch_in_flat_normal_n", "in_flat_normal_n", "흡입부 평면막 법선력 (N)", 1.0),
    ("ch_in_flat_moment_nm", "in_flat_moment_nm", "흡입부 평면막 모멘트 (N·m)", 1.0),
    ("seal_normal_force_n", "seal_normal_n", "롤러–실린더 실 법선력 (N)", 1.0),
]


def load(folder: Path, rpm: int) -> dict[str, np.ndarray]:
    z = np.load(folder / f"orbit_{rpm}rpm.npz")
    return {k: z[k] for k in z.files}


def total_w(d: dict[str, np.ndarray]) -> float:
    return float(
        d["bush_friction_power_w"]
        + d["seal_contact_friction_power_w"]
        + d["journal_friction_power_w"]
    )


def figure(
    theta: np.ndarray, before: np.ndarray, after: np.ndarray, label: str, path: Path
) -> None:
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ax.plot(
        theta, before, color="#7f7f7f", lw=1.6, ls="--", label="수정 전 (흡입부 +$s\\varphi_k$)"
    )
    ax.plot(theta, after, color="#1f4e79", lw=1.8, label="수정 후 (흡입부 $-s\\varphi_k$)")
    ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily=KR)
    ax.set_ylabel(label, fontfamily=KR)
    ax.set_xlim(0.0, 360.0)
    ax.set_xticks(np.arange(0, 361, 60))
    ax.grid(True, color="#e2e5ea", lw=0.7)
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.18),
        ncol=2,
        frameon=False,
        prop={"family": KR, "size": 9},
    )
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main(argv: list[str]) -> int:
    plt.rcParams["font.family"] = ["Times New Roman", KR]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    rpms = [int(a) for a in argv] or [1800, 7200]
    DATA.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    summary_rows = []
    for rpm in rpms:
        b, a = load(BEFORE, rpm), load(AFTER, rpm)
        # the last revolution starts mid-cycle; order by crank angle in [0, 360)
        theta_b, theta_a = (d["crank_angle_rad"] * DEG % 360.0 for d in (b, a))
        ob, oa = np.argsort(theta_b), np.argsort(theta_a)
        if not np.allclose(theta_b[ob], theta_a[oa]):
            raise ValueError("the two orbits are sampled at different crank angles")
        theta = theta_a[oa]
        cols = {"theta_deg": theta}
        print(f"\n=== {rpm} rpm (fingerprint {b['fingerprint']} -> {a['fingerprint']}) ===")
        print(f"{'quantity':34s} {'before':>12s} {'after':>12s}")
        for key, name, label, scale in TRACES:
            vb, va = b[key][ob] * scale, a[key][oa] * scale
            cols[f"{name}_before"], cols[f"{name}_after"] = vb, va
            figure(theta, vb, va, label, FIG / f"{name}_{rpm}rpm.png")
            print(f"{name + ' min / max':34s} {vb.min():+12.4g} {va.min():+12.4g}")
            print(f"{'':34s} {vb.max():+12.4g} {va.max():+12.4g}")
        for key, label, scale in SCALARS:
            print(f"{label:34s} {float(b[key]) * scale:12.3f} {float(a[key]) * scale:12.3f}")
        print(f"{'total friction (W)':34s} {total_w(b):12.3f} {total_w(a):12.3f}")
        write_dat(
            DATA / f"compare_{rpm}rpm.dat",
            list(cols),
            [point_zone(f"{rpm} rpm", list(cols.values()))],
            title=f"Flat tilt mirror on the IN piece, before vs after, {rpm} rpm",
        )
        for state, d in (("before", b), ("after", a)):
            summary_rows.append(
                [float(rpm), 0.0 if state == "before" else 1.0]
                + [float(d[key]) * s for key, _, s in SCALARS]
                + [total_w(d)]
                + [
                    float(np.ptp(d["in_piece_attitude_rad"])) * DEG,
                    float(np.ptp(d["out_piece_attitude_rad"])) * DEG,
                    float(d["in_flat_separation_m"].min()) * UM,
                    float(d["out_flat_separation_m"].min()) * UM,
                    float(d["in_curved_separation_m"].min()) * UM,
                    float(d["out_curved_separation_m"].min()) * UM,
                ]  # fmt: skip
            )
    names = (
        ["rpm", "state_after"]
        + [k for k, _, _ in SCALARS]
        + [
            "total_friction_w",
            "in_attitude_span_deg",
            "out_attitude_span_deg",
            "in_flat_sep_min_um",
            "out_flat_sep_min_um",
            "in_curved_sep_min_um",
            "out_curved_sep_min_um",
        ]  # fmt: skip
    )
    write_dat(
        DATA / "summary.dat",
        names,
        [point_zone("summary", list(np.array(summary_rows).T))],
        title="Flat tilt mirror on the IN piece: summary (state_after 0 = before, 1 = after)",
    )
    print(f"\nwrote {DATA.relative_to(ROOT)} and {FIG.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
