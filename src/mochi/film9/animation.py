"""Bush clearance animation and the vane-fixed observation window (matplotlib).

One file per component (2026-10-04). Merged from: ``bush_gui``, ``window_view``.
Each section below starts with that module's original documentation.
"""

from __future__ import annotations

import argparse
from collections.abc import Callable
from dataclasses import dataclass, replace
from functools import partial
from math import cos, degrees, pi, sin
from pathlib import Path
from typing import TYPE_CHECKING, Any

import matplotlib
import numpy as np

from mochi.common import frames
from mochi.common.chamber import build_cycle_trace
from mochi.common.films import flat_contact_length_m
from mochi.common.geometry import (
    MM,
    RotaryGeometry,
    SwingBush,
    bush_piece_outline_mm,
    prescribed_state,
    rotor_contour,
    vane_outline_mm,
)
from mochi.common.rigid_body import rotor_land_interval
from mochi.film9.dynamics import integrate_rotor_bush_orbit
from mochi.film9.io import PRODUCTION, physics_fingerprint

if TYPE_CHECKING:
    import tkinter as tk

    from matplotlib.axes import Axes
    from matplotlib.figure import Figure


# ================================================================================================
# bush_gui -- Bush-focused animation: the rotor chamber-side opening (real rotor shape) with a x60
# clearance inset.
# ================================================================================================
# A **separate** viewer from :mod:`mochi.gui` (the prescribed-motion test GUI). This one
# animates the **coupled 9-DOF rotor+bush orbit** over one revolution and shows, for every
# crank angle:
#
# * **Main panel (zoomed out, true scale):** the real rotor contour at the chamber-side opening
#   (:func:`mochi.common.geometry.rotor_contour`, whose groove *is* part of the rotor shape),
#   the fixed vane, and the two swing-bush pieces -- so the rotor behaviour near the bush is
#   visible as the machine turns. Clearances are micrometre-scale and invisible here by design.
# * **Inset (x60 exaggerated):** the same tight, vane-centred view as the
#   ``assembly/bush_clearance`` figure -- the two pieces' curved (rotor-groove) and flat (vane)
#   films and the centre offsets ``O_h``, ``O_p(IN/OUT)`` blown up by a uniform factor so the
#   clearance behaviour is legible.
#
# The orbit is expensive (~minutes); it is computed once (optionally cached to ``.npz``) and the
# GUI/animation then scrubs the cached frames. Two entry points share one drawing routine:
#
# * :func:`render_bush_cycle_gif` -- write an animated GIF (matplotlib ``PillowWriter``).
# * :class:`BushViewerApp` / :func:`main` -- a Tk window embedding the same figure, with a
#   crank-angle slider, play/pause, and a *Save GIF* button.

# Uniform clearance/centre-offset exaggeration in the inset, matching the static
# ``assembly/bush_clearance`` figure (``generate_results._ASM_K``). Held fixed for every
# crank angle so frames are comparable.
#
# It was 60, and 60 tears the drawing. The caricature magnifies three things that are not
# independent: the piece centre offset (``cx = kk*op[0]``), the attitude (``base = kk*phi_k``),
# and the flat gap the vane-side chord is drawn at -- while SHRINKING the drawn outer radius by
# the exaggerated curved gap (``r_prime = rcut - kk*curved_gap``). Past some kk the arc's end
# falls INSIDE the chord, the half-moon polygon folds, and the piece is drawn with a beak
# reaching into the vane. Measured over both cached orbits, worst case over every frame and
# both pieces, as (arc end - chord) along the vane normal:
#
#     kk        60        50        40        30        20
#     margin  -0.26mm  -0.11mm  +0.06mm  +0.24mm  +0.42mm
#
# The binding frame is a large-attitude one (phi = +0.055 deg), which is why the ATTITUDE
# exaggeration dominates: at kk=60 it swings the arc end 3.3 deg, worth 0.28 mm of the 0.32 mm
# swing. 40 clears by 0.06 mm, which is a hairline and would not survive a slightly larger
# tilt; 30 clears by 0.24 mm and still opens a 1e-3 rad tilt to ~0.35 mm on the page.
EXAGGERATION = 30

# Film-model presets the animation can be run under, as OVERRIDES on
# :data:`mochi.film9.io.PRODUCTION` rather than a second copy of it -- the flags were spelt
# out here once and drifted from what the measurements ran, so a preset says what it changes
# and nothing else. ``"mixed"`` is production exactly, and it is now the only preset.
#
# There used to be a ``"hydro"`` one: pure hydrodynamic films with the clearance clamp, the
# configuration the ~22 W friction total was measured on, kept so a GIF pair could isolate what
# the contact model does to the *motion*. It is gone because it can no longer be integrated.
# The gas boundary is unconditional now -- the chamber and crank-side pressures, the sealing land
# that follows from them, and the cavitation floor are the machine, not a modelling layer -- and
# with the gas load imposed but Greenwood-Tripp switched off there is nothing to carry the piece,
# so the arc closes over its whole wetted land and the solver raises. To compare against an
# earlier revision, cache its orbit and pass it to ``--compare-cache``; the pre-revision numbers
# themselves are frozen in docs/bush_film_revision_2026-08.md.
FILM_MODELS: dict[str, dict[str, bool]] = {
    "mixed": {},
}

#: Banner text per preset. The friction figure is NOT written here -- it was, and it went stale
#: by an order of magnitude (the "mixed" line claimed 6.15 W against a measured 55.2 W). It is
#: read off the orbit at render time instead.
_MODEL_BANNERS = {
    "mixed": "신 모델 — 총압 캐비테이션 + 가스 경계 + G-T 접촉 (생산 설정)",
}

_COLORS = {
    "rotor": "#d9d9d9",
    "rotor_edge": "#555555",
    "bush": "#aeb8c7",
    "vane": "#5a5a5a",
    "groove": "#c0392b",
    "in": "#2166ac",
    "out": "#e8752a",
    "guide": "#8a8f98",
}


def _set_korean_font() -> None:
    """Prefer a Hangul-capable font so the Korean labels render (falls back to DejaVu)."""

    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    installed = {f.name for f in font_manager.fontManager.ttflist}
    for name in ("Malgun Gothic", "Gulim", "NanumGothic", "AppleGothic"):
        if name in installed:
            plt.rcParams["font.family"] = [name, "DejaVu Sans"]
            break
    plt.rcParams["axes.unicode_minus"] = False


# ---------------------------------------------------------------------------
# Orbit data (compute once, optionally cached)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class BushOrbitData:
    """The per-frame coupled-orbit fields the animation needs (SI units)."""

    crank: np.ndarray
    ejx: np.ndarray
    ejy: np.ndarray
    rdev: np.ndarray
    inx: np.ndarray
    iny: np.ndarray
    inphi: np.ndarray
    outx: np.ndarray
    outy: np.ndarray
    outphi: np.ndarray
    inc: np.ndarray
    inf: np.ndarray
    outc: np.ndarray
    outf: np.ndarray
    cj: float
    #: TRUE separation per piece, negative where the surfaces have closed. The film fields
    #: above are the SOLVED film, whose domain ends at the closure threshold (docs 6.10) --
    #: so they bottom out at 0.05 um and can never show contact. Empty on caches written
    #: before this was carried; the drawing falls back to the film and says nothing it
    #: cannot know.
    insep: np.ndarray | None = None
    outsep: np.ndarray | None = None
    infsep: np.ndarray | None = None
    outfsep: np.ndarray | None = None
    #: Cycle-mean losses, so a banner never has to hardcode a number that can go stale.
    bush_w: float = 0.0
    total_w: float = 0.0
    #: Which physics produced this. A cached orbit from an older revision is still perfectly
    #: good *as that revision* -- it just must not be mistaken for the current one, and it is
    #: exactly what you want on the other side of a comparison.
    fingerprint: str = ""
    label: str = ""

    @property
    def frames(self) -> int:
        return int(self.crank.size)

    @property
    def stale(self) -> bool:
        """True unless this orbit is known to come from the physics loaded now.

        A MISSING fingerprint counts as stale, not as current. An unstamped cache predates the
        stamp, so it cannot be verified -- and an unverifiable number that is quietly treated
        as current is the failure this whole mechanism exists to prevent.
        """

        return self.fingerprint != physics_fingerprint()


def compute_orbit_data(
    geometry: RotaryGeometry,
    *,
    revolutions: int = 4,
    samples: int = 180,
    cache_path: str | Path | None = None,
    recompute: bool = False,
    film_model: str = "mixed",
) -> BushOrbitData:
    """Coupled 9-DOF orbit fields, loaded from ``cache_path`` if present else computed.

    The coupled integration takes minutes; pass ``cache_path`` to persist the extracted
    arrays as an ``.npz`` and reuse them on later launches (``recompute=True`` forces a
    fresh integration and overwrites the cache).

    ``film_model`` selects a key of :data:`FILM_MODELS`. Only ``"mixed"`` (production: gas
    boundary, curved shear moment and Greenwood-Tripp contact) remains -- see there for why
    the pure-hydrodynamic preset is gone. Caches are per-model -- keep separate
    ``cache_path`` files.
    """

    if film_model not in FILM_MODELS:
        raise ValueError(f"Unknown film_model {film_model!r}; expected one of {[*FILM_MODELS]}.")
    flags = FILM_MODELS[film_model]

    if cache_path is not None:
        cache_path = Path(cache_path)
        if cache_path.exists() and not recompute:
            cached = load_orbit_cache(cache_path)
            if not cached.stale:
                return cached
            print(
                f"  {cache_path.name}: integrated by physics {cached.fingerprint}, now "
                f"{physics_fingerprint()} -- recomputing. Pass it to --compare-cache to keep it."
            )

    trace = build_cycle_trace(geometry)
    # PRODUCTION is the single description of the shipped configuration; a preset is the
    # difference from it, so this call cannot drift from what the measurements run.
    orbit = integrate_rotor_bush_orbit(
        geometry,
        trace=trace,
        **{**PRODUCTION, "revolutions": revolutions, "samples": samples, **flags},
    )
    result = BushOrbitData(
        crank=np.array(orbit.crank_angle_rad),
        ejx=np.array(orbit.eccentricity_x_m),
        ejy=np.array(orbit.eccentricity_y_m),
        rdev=np.array(orbit.rotor_attitude_deviation_rad),
        inx=np.array(orbit.in_piece_x_m),
        iny=np.array(orbit.in_piece_y_m),
        inphi=np.array(orbit.in_piece_attitude_rad),
        outx=np.array(orbit.out_piece_x_m),
        outy=np.array(orbit.out_piece_y_m),
        outphi=np.array(orbit.out_piece_attitude_rad),
        inc=np.array(orbit.in_curved_film_m),
        inf=np.array(orbit.in_flat_film_m),
        outc=np.array(orbit.out_curved_film_m),
        outf=np.array(orbit.out_flat_film_m),
        insep=np.array(orbit.in_curved_separation_m),
        outsep=np.array(orbit.out_curved_separation_m),
        infsep=np.array(orbit.in_flat_separation_m),
        outfsep=np.array(orbit.out_flat_separation_m),
        cj=float(orbit.journal_clearance_m),
        bush_w=float(orbit.bush_friction_power_w),
        total_w=float(
            orbit.bush_friction_power_w
            + orbit.seal_contact_friction_power_w
            + orbit.journal_friction_power_w
        ),
        fingerprint=physics_fingerprint(),
        label=film_model,
    )
    if cache_path is not None:
        np.savez(
            cache_path,
            **{f.name: getattr(result, f.name) for f in result.__dataclass_fields__.values()},
        )
    return result


def load_orbit_cache(path: str | Path, label: str = "") -> BushOrbitData:
    """Read a cached orbit, whatever physics wrote it.

    Deliberately does not judge: an orbit from an older revision loads fine and reports itself
    through :attr:`BushOrbitData.stale`. Callers that need the current model check that flag;
    the comparison path wants the old one precisely because it is old.
    """

    data = np.load(Path(path))
    scalars = {"cj", "bush_w", "total_w"}
    text = {"fingerprint", "label"}
    fields: dict[str, Any] = {}
    for field in BushOrbitData.__dataclass_fields__.values():
        if field.name not in data.files:
            continue
        if field.name in scalars:
            fields[field.name] = float(data[field.name])
        elif field.name in text:
            fields[field.name] = str(data[field.name])
        else:
            fields[field.name] = data[field.name]
    if label:
        fields["label"] = label
    return BushOrbitData(**fields)


# ---------------------------------------------------------------------------
# Per-frame geometric state
#
# The bush-piece and vane outlines (mm) are shared with the static ``results/`` figures via
# :mod:`mochi.common.geometry`. This viewer draws the vane with ``close_bore_arc=False`` so the
# zoomed-out tongue closes with a straight chord, as it always has.
# ---------------------------------------------------------------------------


def _separation(values: np.ndarray | None, j: int) -> float | None:
    """True separation in um at frame ``j``, or None if the cache does not carry it."""

    if values is None or getattr(values, "size", 0) <= j:
        return None
    return float(values[j]) * 1e6


def _groove_travel_mm(geometry: RotaryGeometry, data: BushOrbitData) -> tuple[float, float]:
    """The ``y`` span O_h sweeps along the vane, in mm.

    It is the crank throw doubled -- the groove centre is held on the vane centreline by the
    bush, so its across-vane coordinate is identically zero and every millimetre of its motion
    is this travel. The 9-DOF deviations ride on top at a few tens of micrometres.
    """

    span = [float(prescribed_state(geometry, float(t)).cutout_center_m[1]) for t in data.crank]
    return min(span) / MM, max(span) / MM


def _film_label(prefix: str, film_um: float, separation_um: float | None) -> str:
    """Label one film, reporting **zero** where the surfaces have closed.

    The film value alone cannot say this. Its domain ends where the gap falls to
    ``_MIN_FILM_M`` (docs 6.10), so on the OUT arc it sits at exactly 0.05 um for 83 of 180
    crank angles -- which reads as a thin oil film and is really metal contact. There is no
    film there at all: the right thickness to draw is 0, with the interference beside it,
    because that is the number a wear margin is measured on.

    ``separation_um`` is ``None`` for caches written before the true gap was carried. Then the
    film value is shown unqualified, since nothing here can tell whether it has closed.
    """

    if separation_um is not None and separation_um <= 0.0:
        return f"{prefix} 0.00 µm (접촉 {separation_um:+.2f})"
    return f"{prefix} {film_um:.2f} µm"


def _frame_state(geometry: RotaryGeometry, data: BushOrbitData, j: int) -> dict[str, Any]:
    """Lab-frame positions (mm) and clearances (um) for frame ``j`` of the orbit."""

    mm = 1.0 / MM
    theta = float(data.crank[j])
    state = prescribed_state(geometry, theta)
    phi = state.rotor_orientation_rad + float(data.rdev[j])
    throw = geometry.eccentricity_m
    pin = np.array(frames.crank_pin_position(throw, theta))
    bore = pin + np.array([data.ejx[j], data.ejy[j]])
    groove = np.array(
        frames.groove_centre(
            frames.BodyState(bore[0], bore[1], phi, 0.0, 0.0, 0.0), geometry.cutout_offset_m
        )[0]
    )
    return {
        "theta_deg": (theta * 180.0 / pi) % 360.0,
        "state": state,
        # Rotor attitude, which is what the sealing lands hang off -- the inset draws the
        # groove wall only where a land actually is, so it needs the same angle the solver
        # restricted the film and the contact to.
        "phi": phi,
        "groove": groove * mm,
        "in_op": np.array([data.inx[j], data.iny[j]]) * mm,
        "out_op": np.array([data.outx[j], data.outy[j]]) * mm,
        "in_c": float(data.inc[j]) * 1e6,
        "in_c_sep": _separation(data.insep, j),
        "out_c_sep": _separation(data.outsep, j),
        "in_f_sep": _separation(data.infsep, j),
        "out_f_sep": _separation(data.outfsep, j),
        "in_f": float(data.inf[j]) * 1e6,
        "out_c": float(data.outc[j]) * 1e6,
        "out_f": float(data.outf[j]) * 1e6,
        "in_phi": float(data.inphi[j]),
        "out_phi": float(data.outphi[j]),
        "vane_tip_y_m": state.vane_tip_m[1],
        # Effective pad length on the vane flank at this angle -- the span the piece attitude
        # acts over, needed to draw the flat film as a wedge rather than a parallel gap.
        "flat_len": flat_contact_length_m(geometry, theta) * mm,
    }


# ---------------------------------------------------------------------------
# Drawing (one crank angle onto the two axes)
# ---------------------------------------------------------------------------


def _main_window_mm(
    geometry: RotaryGeometry, data: BushOrbitData
) -> tuple[float, float, float, float]:
    """Fixed zoomed-out window (mm) framing the rotor chamber-side opening over the cycle."""

    mm = 1.0 / MM
    gy = []
    for j in range(data.frames):
        s = _frame_state(geometry, data, j)
        gy.append(s["groove"][1])
    rcut = geometry.cutout_radius_m * mm
    y_lo = min(gy) - rcut - 5.0
    y_hi = geometry.cylinder_radius_m * mm + 3.0
    half_w = 0.5 * (y_hi - y_lo) * 1.02  # keep the aspect near square
    return -half_w, half_w, y_lo, y_hi


def draw_main(
    ax: Axes,
    geometry: RotaryGeometry,
    data: BushOrbitData,
    j: int,
    window: tuple[float, float, float, float],
) -> None:
    """Zoomed-out, true-scale lab view: rotor at the chamber-side opening, vane, bush pieces."""

    from matplotlib.patches import Circle

    mm = 1.0 / MM
    s = _frame_state(geometry, data, j)
    theta_rad = float(data.crank[j])
    c = _COLORS
    ax.clear()
    ax.set_aspect("equal")
    ax.grid(True, color="#eef0f3", lw=0.6)

    # Cylinder wall (context; only the top arc lands in the window).
    ax.add_patch(Circle((0, 0), geometry.cylinder_radius_m * mm, fill=False, ec="#333", lw=1.4))

    # Real rotor contour -- the groove pocket is part of this shape.
    contour = rotor_contour(geometry, theta_rad)
    mat = np.array(contour.material) * mm
    ax.fill(mat[:, 0], mat[:, 1], facecolor=c["rotor"], ec="none", zorder=1)
    for edge in (contour.od_arc, contour.inlet_flat, contour.mouth_path):
        e = np.array(edge) * mm
        ax.plot(e[:, 0], e[:, 1], color=c["rotor_edge"], lw=1.6, zorder=2, solid_joinstyle="round")

    # Fixed vane.
    vx, vy = vane_outline_mm(geometry, s["vane_tip_y_m"], close_bore_arc=False)
    ax.fill(vx, vy, facecolor=c["vane"], ec="#333", lw=1.0, zorder=4)

    # Two swing-bush pieces at the prescribed cutout centre (true scale, aligned with the
    # rotor contour above; the micrometre orbit offset is the inset's job).
    groove_x_m, groove_y_m = s["state"].cutout_center_m
    bush = SwingBush()
    for side in (1.0, -1.0):
        bx, by = bush_piece_outline_mm(groove_x_m + side * bush.piece_shift_m, groove_y_m, side)
        ax.fill(bx, by, facecolor=c["bush"], ec="#222", lw=1.0, zorder=5)

    # Centre marker O_h (groove centre).
    ox_mm, oy_mm = groove_x_m / MM, groove_y_m / MM
    ax.plot(ox_mm, oy_mm, "D", color=c["groove"], ms=6, mec="white", zorder=6)
    ax.annotate("O_h", (ox_mm, oy_mm), (ox_mm + 0.8, oy_mm + 1.2), fontsize=8.5, color=c["groove"])

    x0, x1, y0, y1 = window
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_xlabel("x (mm, 실린더 좌표)")
    ax.set_ylabel("y (mm)")
    ax.set_title(
        f"로터 챔버 쪽 개구 실척 — θ = {s['theta_deg']:.0f}°  (로터·부시 실제 거동)",
        fontsize=11,
        fontweight="bold",
    )


def _wedge_face_x(
    y_rel_mm: float,
    *,
    side: float,
    vane_half: float,
    gap_center_um: float,
    tilt: float,
) -> float:
    """Drawn x (mm) of a piece's flat face ``y_rel_mm`` above the pad centre.

    The film along the pad is ``h(s) = h_c + s*tilt`` (the :mod:`mochi.common.films`
    convention, ``s`` measured along the vane), and the gap is drawn at the inset's uniform
    :data:`EXAGGERATION`. ``mm * rad`` is micrometres times ``1e3``, and ``um -> mm`` is
    ``1e-3``.
    """

    gap_um = gap_center_um + y_rel_mm * tilt * 1e3
    return side * (vane_half + EXAGGERATION * gap_um * 1e-3)


def draw_inset(
    ax: Axes,
    geometry: RotaryGeometry,
    data: BushOrbitData,
    j: int,
    *,
    on_vane: bool = False,
) -> None:
    """Clearance caricature: films and O_h/O_p offsets magnified by :data:`EXAGGERATION`.

    Two framings of one drawing, differing only in where O_h is put.

    Default (``on_vane=False``) pins O_h at the origin. That is the tight vane-centred
    inset, and it subtracts out the machine's largest motion: O_h rides the vane centreline
    over 9 mm, twice the crank throw.

    ``on_vane=True`` puts O_h at its TRUE height instead, so the assembly travels the whole
    vane as it does in the machine, and draws the vane at its real extent rather than as a
    band filling the frame. Only quantities measured FROM O_h stay exaggerated -- the film
    gaps and the piece offsets -- so one rule covers the picture: O_h true, everything about
    O_h x60. The piece then wanders a couple of millimetres inside a groove that is itself
    sliding nine, which is the coupling the two-scale split could only show side by side.
    """

    from matplotlib.patches import Rectangle

    s = _frame_state(geometry, data, j)
    bush = SwingBush()
    mm = 1.0 / MM
    rcut = geometry.cutout_radius_m * mm
    vane_half = 0.5 * geometry.vane_width_m * mm
    groove = s["groove"]
    c, kk = _COLORS, EXAGGERATION

    # Rigid caricature: the piece keeps a CONSTANT shape (outer radius, arc span, flat height)
    # and only translates to follow O_p (eccentricity x60) / rotates by phi_k. Shrinking the
    # drawn outer radius by the exaggerated *nominal* gap makes the film a visible band while the
    # two circles (groove rcut @ O_h, piece r_prime @ O_p) reproduce the true film x60 as their
    # gap. Contrast the old schematic, which set the radius from the live film -> the piece
    # appeared to breathe and sat on O_h instead of O_p.
    curved_gap_mm = (geometry.cutout_radius_m - bush.piece_outer_radius_m) * mm
    half_arc = bush.half_arc_rad()
    r_prime = rcut - kk * curved_gap_mm  # constant caricature outer radius
    ax.clear()
    ax.set_aspect("equal")
    ax.grid(True, color="#eef0f3", lw=0.6)

    ogx = kk * groove[0]  # O_h offset from the vane centre-line, exaggerated
    # O_h's height: its own, or the origin. Everything below is drawn relative to this, so
    # the two framings differ in this one number.
    oy = float(groove[1]) if on_vane else 0.0
    # The groove wall exists only on the two sealing LANDS. Between them the groove is OPEN --
    # radially outward to the chamber (the chamber-side opening, +-48.5 deg) and inward to the
    # crank-side channel
    # (+-45 deg) -- so a full circle draws a wall across both openings, and a wall is exactly
    # what is not there: this is why the curved film and the contact are both restricted to the
    # land. Drawing the same interval the solver uses keeps the picture and the model honest.
    #
    # It is also the only thing this view can show that a static figure cannot. The lands ride
    # the ROTOR, so over a revolution they sweep 19.5 deg past pieces that stay put (section
    # 6.5). As a circle that motion was invisible.
    for land_side in (1.0, -1.0):
        land = rotor_land_interval(s["phi"], land_side)
        span = np.linspace(land[0], land[1], 96)
        ax.plot(
            ogx + rcut * np.cos(span),
            oy + rcut * np.sin(span),
            color=c["groove"],
            lw=1.8,
            solid_capstyle="round",
            zorder=1,
        )
        # Tick the land ends, so the gaps read as openings rather than as a broken drawing.
        for edge in land:
            ax.plot(
                [ogx + (rcut - 0.35) * cos(edge), ogx + (rcut + 0.35) * cos(edge)],
                [oy + (rcut - 0.35) * sin(edge), oy + (rcut + 0.35) * sin(edge)],
                color=c["groove"],
                lw=1.0,
                alpha=0.55,
                zorder=1,
            )
    if on_vane:
        # The real vane, tip and all. Its tip rides with the crank, so the piece is seen to
        # travel along a part that is itself moving -- the band below can only stand for a
        # vane of unstated length, which is exactly the context this framing exists to give.
        vx, vy = vane_outline_mm(geometry, s["vane_tip_y_m"], close_bore_arc=False)
        ax.fill(vx, vy, facecolor=c["vane"], ec="#333", lw=1.0, zorder=2)
    else:
        ax.add_patch(
            Rectangle(
                (-vane_half, -rcut - 1),
                2 * vane_half,
                2 * rcut + 2,
                facecolor=c["vane"],
                ec="#333",
                lw=1,
                zorder=2,
            )
        )
    ax.axvline(0.0, color="#f2c200", ls="--", lw=1.0, zorder=3)  # vane centre-line
    pieces = (
        (
            1.0,
            s["in_op"],
            s["in_c"],
            s["in_f"],
            s["in_phi"],
            c["in"],
            "O_p(IN)",
            s["in_c_sep"],
            s["in_f_sep"],
        ),
        (
            -1.0,
            s["out_op"],
            s["out_c"],
            s["out_f"],
            s["out_phi"],
            c["out"],
            "O_p(OUT)",
            s["out_c_sep"],
            s["out_f_sep"],
        ),
    )
    for side, op, cf, ff, phi_k, pcolor, plabel, c_sep, f_sep in pieces:
        # Piece (arc) centre = O_p, with its eccentricity from O_h magnified x60.
        cx = kk * op[0]
        cy = oy + kk * (op[1] - groove[1])
        # Rotate the rigid piece by the EXAGGERATED attitude, matching the kk applied to every
        # gap in this inset: the flat face's wedge slope below is kk*phi_k, so the arc has to
        # turn by the same amount or the half-moon reads as a deformed body. The arc is drawn
        # at a constant radius about O_p, so turning it leaves the curved-film picture (the
        # gap between the two circles) untouched -- only which angular span is drawn shifts.
        base = (0.0 if side > 0 else pi) + kk * phi_k
        ts = np.linspace(-half_arc, half_arc, 80)
        arc_x = cx + r_prime * np.cos(base + ts)
        arc_y = cy + r_prime * np.sin(base + ts)

        # The flat face carries the piece attitude as a WEDGE, not a parallel gap: along the
        # vane (world y, the pad's ``s``) the film is h(s) = h_c - side*s*phi_k, exactly the
        # convention mochi.common.films solves. ``ff`` is the reported *minimum* over the
        # pad,
        # so the centre gap is h_c = ff + |phi_k| * L_f/2.
        #
        # Exaggerating the two ends' gaps by the same kk is what makes the attitude legible:
        # at kk = 60 a 1e-3 rad tilt over the ~12 mm pad opens ~0.7 mm on the page, whereas
        # rotating the near-circular piece body by 1e-3 rad shows nothing at all. (Drawing
        # only a single gap, as this inset used to, hid the attitude entirely.) Reconstructing
        # h_c from the minimum is exact because the tilt clamp in
        # ``rotor_bush_dynamics._flat_film_on_piece`` never binds over a revolution -- see
        # docs/reference_bush_validation.md section 3.
        half_pad = 0.5 * s["flat_len"]  # mm
        gap_center = ff + abs(phi_k) * half_pad * 1e3  # um; mm * rad -> um is x1e3
        face_x = partial(
            # pad-local tilt is mirrored: h = h_c - side*phi_k*s (mochi.film9.dynamics, 2026-10-10)
            _wedge_face_x, side=side, vane_half=vane_half, gap_center_um=gap_center,
            tilt=-side * phi_k,
        )

        y_lo, y_hi = float(arc_y[0]), float(arc_y[-1])
        ax.fill(
            list(arc_x) + [face_x(y_hi - cy), face_x(y_lo - cy)],
            list(arc_y) + [y_hi, y_lo],  # tilted chord on the vane side = the wedge
            facecolor=c["bush"],
            ec="#222",
            lw=1.1,
            zorder=4,
        )
        # Anchor the flat callout on the THIN end, which is where ``ff`` is measured.
        thin_y = y_lo if phi_k >= 0.0 else y_hi
        fx = face_x(thin_y - cy)
        ha = "left" if side > 0 else "right"
        ax.annotate(
            _film_label("곡면", cf, c_sep),
            (cx + r_prime * cos(base), cy + r_prime * sin(base)),
            (side * (rcut + 0.4), oy + 4.4),
            fontsize=8,
            color=c["groove"],
            ha=ha,
            arrowprops={"arrowstyle": "->", "color": c["groove"], "lw": 0.8},
        )
        # Keep the callout on the same side as the thin end so the leader stays short and
        # does not cross the piece body (the wedge itself is now the visual cue).
        ax.annotate(
            f"{_film_label('평면', ff, f_sep)}\nφ = {degrees(phi_k):+.3f}°",
            (fx, thin_y),
            (side * (vane_half + 2.2), thin_y - 2.9 if thin_y < oy else thin_y + 2.9),
            fontsize=8,
            color=c["in"],
            ha=ha,
            arrowprops={"arrowstyle": "->", "color": c["in"], "lw": 0.8},
        )
        ax.plot(cx, cy, "o", color=pcolor, ms=6, mec="white", zorder=6)
        # O_p sits within the vane's half-width, so the label lands on the dark vane patch --
        # give it a light plate so it stays readable there.
        ax.annotate(
            plabel,
            (cx, cy),
            (cx + side * 0.5, cy + 2.4),
            fontsize=8,
            color=pcolor,
            ha=ha,
            zorder=7,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.75, "pad": 1.2},
        )
    ax.plot(ogx, oy, "D", color="#111", ms=6, zorder=6)
    ax.annotate("O_h", (ogx, oy), (ogx - 0.6, oy + 1.5), fontsize=8, ha="right", color="#111")
    ax.set_xlim(-rcut - 4.5, rcut + 4.5)
    if on_vane:
        low, high = _groove_travel_mm(geometry, data)
        # The whole travel plus a piece radius either side, held FIXED across frames so the
        # assembly is seen to move rather than the axes sliding under it.
        ax.set_ylim(low - rcut - 2.0, high + rcut + 2.0)
        # Above the vane, not behind it: the travel runs straight up the vane's own centreline,
        # so anything drawn under the vane fill is invisible -- and this span is the reason for
        # the framing. Ticked at both ends so the moving diamond has something to move between.
        ax.plot([0.0, 0.0], [low, high], color=c["groove"], lw=2.0, alpha=0.55, zorder=3)
        for end in (low, high):
            ax.plot([-0.9, 0.9], [end, end], color=c["groove"], lw=1.6, alpha=0.8, zorder=3)
        # Pinned to the panel, not to the data. It is a caption about the whole view, and the
        # assembly it would otherwise sit beside sweeps 9 mm through the frame -- placed in
        # data coordinates it collided with the piece labels at one end of the travel or the
        # other, whichever end it was anchored to.
        ax.text(
            0.02,
            0.98,
            f"O_h 행정 {high - low:.1f} mm",
            transform=ax.transAxes,
            fontsize=8.5,
            color=c["groove"],
            ha="left",
            va="top",
            zorder=7,
        )
        ax.set_ylabel("y (mm, 실린더 좌표)")
    else:
        ax.set_ylim(-rcut - 3.4, rcut + 3.2)
        ax.annotate(
            "베인", (0, -rcut - 0.2), (0, -rcut - 0.9), fontsize=8.5, color="#eee", ha="center"
        )
    ax.set_xlabel("x (mm, 베인 중선 기준)")
    ax.set_title(
        f"부시 클리어런스 ×{kk} 확대 (개념) — O_p·O_h 치우침", fontsize=10.5, fontweight="bold"
    )


def _build_figure(
    geometry: RotaryGeometry, data: BushOrbitData, banner: str = ""
) -> tuple[Figure, Callable[[int], None]]:
    """Create the two-panel figure and return ``(fig, update)`` where ``update(j)`` redraws.

    ``banner`` is an optional strip along the top naming the film model, so GIFs rendered
    under different :data:`FILM_MODELS` presets are distinguishable side by side.
    """

    import matplotlib.pyplot as plt

    _set_korean_font()
    window = _main_window_mm(geometry, data)
    fig = plt.figure(figsize=(12.4, 6.6), dpi=120)
    top = 0.84 if not banner else 0.79
    ax_main = fig.add_axes((0.06, 0.09, 0.50, top))
    ax_inset = fig.add_axes((0.62, 0.09, 0.36, top))
    if banner:
        fig.text(
            0.5,
            0.965,
            banner,
            ha="center",
            va="top",
            fontsize=12,
            fontweight="bold",
            color="#1b2b3a",
            bbox={"facecolor": "#eaf1f8", "edgecolor": "#7f9db9", "boxstyle": "round,pad=0.35"},
        )

    def update(j: int) -> None:
        draw_main(ax_main, geometry, data, j, window)
        draw_inset(ax_inset, geometry, data, j)

    update(0)
    return fig, update


# ---------------------------------------------------------------------------
# GIF export
# ---------------------------------------------------------------------------


def render_bush_cycle_gif(
    path: str | Path,
    *,
    geometry: RotaryGeometry | None = None,
    data: BushOrbitData | None = None,
    cache_path: str | Path | None = None,
    fps: int = 30,
    film_model: str = "mixed",
    banner: str | None = None,
) -> Path:
    """Render the full-cycle animation to an animated GIF at ``path``.

    ``film_model`` picks the :data:`FILM_MODELS` preset for the orbit (ignored when a
    pre-computed ``data`` is supplied); ``banner`` overrides the model caption.
    """

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter

    geometry = RotaryGeometry.default() if geometry is None else geometry
    if data is None:
        data = compute_orbit_data(geometry, cache_path=cache_path, film_model=film_model)
    if banner is None:
        banner = _MODEL_BANNERS.get(film_model, "")
    fig, update = _build_figure(geometry, data, banner)
    anim = FuncAnimation(fig, update, frames=data.frames, interval=1000 / fps)  # type: ignore[arg-type]
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    anim.save(str(path), writer=PillowWriter(fps=fps))
    plt.close(fig)
    return path


def _panel_title(data: BushOrbitData) -> str:
    """Name one panel from the orbit itself: preset, measured loss, and whose physics.

    Nothing here is written down in advance. The banner used to carry a hardcoded friction
    figure and it went stale by an order of magnitude; and once the two panels can come from
    different revisions, a shared caption would be actively wrong about one of them.
    """

    base = _MODEL_BANNERS.get(data.label, data.label or "저장된 궤도")
    parts = [base]
    if data.bush_w:
        parts.append(f"부시 {data.bush_w:.2f} W")
    if data.stale:
        parts.append(f"이전 물리 {data.fingerprint or '미기록'}")
    return "  —  ".join(parts)


def render_model_comparison_gif(
    path: str | Path,
    *,
    geometry: RotaryGeometry | None = None,
    left: BushOrbitData | None = None,
    right: BushOrbitData | None = None,
    cache_dir: str | Path | None = None,
    fps: int = 30,
) -> Path:
    """Render two orbits' clearance insets side by side at the same crank angle.

    The zoomed-out panel is omitted: the two differ by micrometres, which is invisible at true
    scale, so putting the two x60 insets next to each other is the view that actually shows the
    difference in motion. Both panels share the frame index, so every frame compares the same
    crank angle.

    The pair is whatever the caller hands in. Defaulting to the two film-model presets is the
    original use, but the interesting comparison is often across **revisions** rather than
    presets -- an orbit cached before a physics change against the current one -- and that is
    what ``--compare-cache`` feeds in here. Each panel is titled from its own orbit, so a
    stored one announces the physics that produced it rather than borrowing today's label.
    """

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter

    geometry = RotaryGeometry.default() if geometry is None else geometry
    cache = Path(cache_dir) if cache_dir is not None else None
    if left is None:
        raise ValueError(
            "No left-hand orbit to compare against. The pure-hydrodynamic preset that used to "
            "fill this panel is gone (see FILM_MODELS), so the left panel must be a stored "
            "orbit from another revision -- pass one with --compare-cache."
        )
    if right is None:
        right = compute_orbit_data(
            geometry,
            cache_path=None if cache is None else cache / "orbit_mixed.npz",
            film_model="mixed",
        )
    if left.frames != right.frames:
        raise ValueError("The two orbits must be sampled at the same crank angles to compare.")

    _set_korean_font()
    fig = plt.figure(figsize=(12.6, 8.6), dpi=115)
    ax_l = fig.add_axes((0.06, 0.06, 0.42, 0.80))
    ax_r = fig.add_axes((0.55, 0.06, 0.42, 0.80))
    header = fig.text(0.5, 0.985, "", ha="center", va="top", fontsize=13, fontweight="bold")

    left_title, right_title = _panel_title(left), _panel_title(right)

    def update(j: int) -> None:
        # One panel per revision, each on the vane: O_h at its true height, everything measured
        # from O_h exaggerated. The assembly therefore travels the vane as it does in the
        # machine while the clearances stay legible, instead of the motion being split off into
        # a separate true-scale panel that the reader has to recombine by eye.
        draw_inset(ax_l, geometry, left, j, on_vane=True)
        draw_inset(ax_r, geometry, right, j, on_vane=True)
        ax_l.set_title(
            left_title.replace("  --  ", chr(10)).replace("  —  ", chr(10)),
            fontsize=9,
            fontweight="bold",
            color="#4a5058",
        )
        ax_r.set_title(
            right_title.replace("  --  ", chr(10)).replace("  —  ", chr(10)),
            fontsize=9,
            fontweight="bold",
            color="#1b4f80",
        )
        header.set_text(
            f"부시 거동 비교  —  θ = "
            f"{_frame_state(geometry, left, j)['theta_deg']:.0f}°"
            f"   (O_h 는 실척으로 베인을 오르내리고, O_h 기준 클리어런스만 ×{EXAGGERATION})"
        )

    anim = FuncAnimation(fig, update, frames=left.frames, interval=1000 / fps)  # type: ignore[arg-type]
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    anim.save(str(path), writer=PillowWriter(fps=fps))
    plt.close(fig)
    return path


# ---------------------------------------------------------------------------
# Tk viewer (embeds the same figure)
# ---------------------------------------------------------------------------


class BushViewerApp:
    """Tk window embedding the bush figure with a crank-angle slider, play, and Save GIF."""

    def __init__(self, root: tk.Tk, geometry: RotaryGeometry, data: BushOrbitData) -> None:
        import tkinter as tk
        from tkinter import ttk

        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

        self.root = root
        self.data = data
        self.geometry = geometry
        self.frame = 0
        self.playing = False
        root.title("mochi — 부시 클리어런스 / 로터 챔버 쪽 개구 애니메이션")

        self.fig, self.update_draw = _build_figure(geometry, data)
        self.canvas = FigureCanvasTkAgg(self.fig, master=root)  # type: ignore[no-untyped-call]
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)  # type: ignore[no-untyped-call]

        bar = ttk.Frame(root, padding=8)
        bar.pack(fill=tk.X)
        self.play_text = tk.StringVar(value="▶ 재생")
        ttk.Button(bar, textvariable=self.play_text, command=self._toggle).pack(side=tk.LEFT)
        self.slider = ttk.Scale(
            bar, from_=0, to=data.frames - 1, orient=tk.HORIZONTAL, command=self._on_slide
        )
        self.slider.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=10)
        self.angle_text = tk.StringVar()
        ttk.Label(bar, textvariable=self.angle_text, width=12).pack(side=tk.LEFT)
        ttk.Button(bar, text="GIF 저장", command=self._save_gif).pack(side=tk.LEFT, padx=(10, 0))

        self._show(0)
        self.root.after(33, self._tick)

    def _show(self, j: int) -> None:
        self.frame = int(j) % self.data.frames
        self.update_draw(self.frame)
        self.angle_text.set(
            f"θ = {_frame_state(self.geometry, self.data, self.frame)['theta_deg']:.0f}°"
        )
        self.canvas.draw_idle()  # type: ignore[no-untyped-call]

    def _on_slide(self, value: str) -> None:
        if not self.playing:
            self._show(int(float(value)))

    def _toggle(self) -> None:
        self.playing = not self.playing
        self.play_text.set("⏸ 일시정지" if self.playing else "▶ 재생")

    def _tick(self) -> None:
        if self.playing:
            self._show(self.frame + 1)
            self.slider.set(self.frame)
        self.root.after(33, self._tick)

    def _save_gif(self) -> None:
        from tkinter import filedialog

        path = filedialog.asksaveasfilename(
            defaultextension=".gif",
            initialfile="bush_clearance_cycle.gif",
            filetypes=[("GIF", "*.gif")],
        )
        if path:
            render_bush_cycle_gif(path, geometry=self.geometry, data=self.data)


def run_bush_gui(argv: list[str] | None = None) -> int:
    """Launch the bush viewer (computes the coupled orbit first, ~minutes)."""

    parser = argparse.ArgumentParser(
        description="Bush clearance / rotor chamber-side opening animation."
    )
    parser.add_argument("--gif", type=str, default=None, help="render a GIF to this path and exit")
    parser.add_argument(
        "--cache",
        type=str,
        default=None,
        help="orbit .npz cache (load or write); with --compare-gif, a directory holding both",
    )
    parser.add_argument(
        "--recompute", action="store_true", help="force re-integration of the orbit"
    )
    parser.add_argument(
        "--film-model",
        choices=sorted(FILM_MODELS),
        default="mixed",
        help="film model: only 'mixed' (production -- gas boundary + G-T contact) remains",
    )
    parser.add_argument(
        "--compare-gif",
        type=str,
        default=None,
        help="render two orbits' insets side by side to this path and exit",
    )
    parser.add_argument(
        "--compare-cache",
        type=str,
        default=None,
        help=(
            "with --compare-gif: an .npz orbit to put on the LEFT, against the current model "
            "on the right. Its physics fingerprint is read from the file, so an orbit stored "
            "before a change can be compared with what the change produced."
        ),
    )
    args = parser.parse_args(argv)

    geometry = RotaryGeometry.default()
    if args.compare_gif:
        left = right = None
        if args.compare_cache:
            left = load_orbit_cache(args.compare_cache)
            right = compute_orbit_data(
                geometry,
                cache_path=args.cache,
                recompute=args.recompute,
                film_model=args.film_model,
            )
            # An unstamped cache knows neither its physics nor its loss. Printing "0.00 W" for
            # a figure the file does not carry reports a measurement that was never made --
            # the panel titles already omit it, so the summary says the same thing.
            left_w = f"부시 {left.bush_w:.2f} W" if left.bush_w else "부시 미기록"
            print(
                f"  왼쪽: {args.compare_cache} (물리 {left.fingerprint or '미기록'}, {left_w})\n"
                f"  오른쪽: 현재 모델 (물리 {right.fingerprint}, 부시 {right.bush_w:.2f} W)"
            )
            if left.bush_w and right.bush_w:
                change = (right.bush_w / left.bush_w - 1.0) * 100.0
                print(f"  부시 손실 {change:+.1f} %  (궤도 잡음 바닥 0.6-2.8 %, docs 6.3)")
        out = render_model_comparison_gif(
            args.compare_gif, geometry=geometry, left=left, right=right, cache_dir=args.cache
        )
        print(f"wrote {out}")
        return 0
    if args.gif:
        out = render_bush_cycle_gif(
            args.gif, geometry=geometry, cache_path=args.cache, film_model=args.film_model
        )
        print(f"wrote {out}")
        return 0

    import tkinter as tk

    print("integrating the coupled 9-DOF orbit (a few minutes)...")
    data = compute_orbit_data(
        geometry, cache_path=args.cache, recompute=args.recompute, film_model=args.film_model
    )
    root = tk.Tk()
    BushViewerApp(root, geometry, data)
    root.mainloop()
    return 0


# ================================================================================================
# window_view
# ================================================================================================

_WINDOW_COLORS = {
    "rotor": "#d9d9d9",
    "rotor_edge": "#555555",
    "hole": "#e4ecf4",
    "bush_in": "#9fb3cc",
    "bush_out": "#e9b894",
    "bush_edge": "#222222",
    "vane": "#5a5a5a",
    "window": "#1a1a1a",
    "outside": "#e6e6e6",
    "groove": "#c0392b",
    "in": "#2166ac",
    "out": "#e8752a",
}


@dataclass(frozen=True)
class ObservationWindow:
    x_mm: float
    y_mm: float
    radius_mm: float


@dataclass
class ViewState:
    window: ObservationWindow
    marks: bool = False


def _rotate(points: np.ndarray, angle_rad: float) -> np.ndarray:
    c, s = cos(angle_rad), sin(angle_rad)
    return np.asarray(points @ np.array([[c, s], [-s, c]]))


def frame_parts(geometry: RotaryGeometry, data: BushOrbitData, j: int) -> dict[str, Any]:
    s = _frame_state(geometry, data, j)
    theta = float(data.crank[j])
    contour = rotor_contour(geometry, theta)
    pin = np.array(s["state"].rotor_center_m) / MM
    bore = pin + np.array([float(data.ejx[j]), float(data.ejy[j])]) / MM
    rdev = float(data.rdev[j])

    def place(points: tuple[tuple[float, float], ...]) -> np.ndarray:
        return _rotate(np.array(points) / MM - pin, rdev) + bore

    pieces = {}
    for name, side, op, phi in (
        ("in", 1.0, s["in_op"], s["in_phi"]),
        ("out", -1.0, s["out_op"], s["out_phi"]),
    ):
        bx, by = bush_piece_outline_mm(0.0, 0.0, side)
        pieces[name] = _rotate(np.column_stack([bx, by]), phi) + np.asarray(op)
    vx, vy = vane_outline_mm(geometry, s["vane_tip_y_m"])
    return {
        "theta_deg": s["theta_deg"],
        "rotor": place(contour.material),
        "rotor_edges": [place(e) for e in (contour.od_arc, contour.inlet_flat, contour.mouth_path)],
        "hole_center": s["groove"],
        "hole_radius": geometry.cutout_radius_m / MM,
        "bore_radius": geometry.cylinder_radius_m / MM,
        "in": pieces["in"],
        "out": pieces["out"],
        "in_op": np.asarray(s["in_op"]),
        "out_op": np.asarray(s["out_op"]),
        "vane": np.column_stack([vx, vy]),
        "films": {
            "in_c": s["in_c"],
            "in_f": s["in_f"],
            "out_c": s["out_c"],
            "out_f": s["out_f"],
            "in_c_sep": s["in_c_sep"],
            "in_f_sep": s["in_f_sep"],
            "out_c_sep": s["out_c_sep"],
            "out_f_sep": s["out_f_sep"],
        },
    }


def _draw_parts(ax: Axes, parts: dict[str, Any], clip: Any, marks: bool) -> None:
    from matplotlib.patches import Circle, Wedge

    c = _WINDOW_COLORS
    artists: list[Any] = []
    bore = parts["bore_radius"]
    housing = Wedge(
        (0.0, 0.0),
        4.0 * bore,
        0.0,
        360.0,
        width=3.0 * bore,
        facecolor=c["vane"],
        ec="#333",
        lw=1.0,
        zorder=3,
    )
    ax.add_patch(housing)
    artists.append(housing)
    hole = Circle(
        tuple(parts["hole_center"]),
        parts["hole_radius"],
        facecolor=c["hole"],
        ec="none",
        zorder=0.5,
    )
    ax.add_patch(hole)
    artists.append(hole)
    artists += ax.fill(
        parts["rotor"][:, 0], parts["rotor"][:, 1], facecolor=c["rotor"], ec="none", zorder=1
    )
    for e in parts["rotor_edges"]:
        artists += ax.plot(
            e[:, 0], e[:, 1], color=c["rotor_edge"], lw=1.5, zorder=2, solid_joinstyle="round"
        )
    for name in ("in", "out"):
        p = parts[name]
        artists += ax.fill(
            p[:, 0], p[:, 1], facecolor=c[f"bush_{name}"], ec=c["bush_edge"], lw=1.0, zorder=5
        )
    v = parts["vane"]
    artists += ax.fill(v[:, 0], v[:, 1], facecolor=c["vane"], ec="#333", lw=1.0, zorder=4)
    if marks:
        hx, hy = parts["hole_center"]
        artists += ax.plot(hx, hy, "D", color=c["groove"], ms=5, mec="white", zorder=7)
        for name in ("in", "out"):
            ox, oy = parts[f"{name}_op"]
            artists += ax.plot(ox, oy, "o", color=c[name], ms=5, mec="white", zorder=7)
    if clip is not None:
        for a in artists:
            a.set_clip_path(clip)


def draw_window(
    ax: Axes,
    geometry: RotaryGeometry,
    data: BushOrbitData,
    j: int,
    window: ObservationWindow,
    *,
    marks: bool = False,
) -> dict[str, Any]:
    from matplotlib.patches import Circle

    parts = frame_parts(geometry, data, j)
    r = window.radius_mm
    ax.clear()
    ax.set_aspect("equal")
    ax.set_facecolor(_WINDOW_COLORS["outside"])
    clip = Circle((window.x_mm, window.y_mm), r, transform=ax.transData)
    ax.add_patch(Circle((window.x_mm, window.y_mm), r, facecolor="white", ec="none", zorder=0))
    _draw_parts(ax, parts, clip, marks)
    ax.add_patch(
        Circle(
            (window.x_mm, window.y_mm), r, fill=False, ec=_WINDOW_COLORS["window"], lw=2.2, zorder=8
        )
    )
    ax.set_xlim(window.x_mm - 1.06 * r, window.x_mm + 1.06 * r)
    ax.set_ylim(window.y_mm - 1.06 * r, window.y_mm + 1.06 * r)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title(
        f"관측창 ({window.x_mm:g}, {window.y_mm:g}) R{window.radius_mm:g} mm"
        f"  —  θ = {round(parts['theta_deg']) % 360}°",
        fontsize=11,
        fontweight="bold",
    )
    return parts


def _overview_limits(geometry: RotaryGeometry, window: ObservationWindow) -> tuple[float, ...]:
    rcut = geometry.cutout_radius_m / MM
    top = max(geometry.cylinder_radius_m / MM + 2.0, window.y_mm + window.radius_mm + 2.0)
    ecc = geometry.eccentricity_m / MM
    low = min(
        geometry.cutout_offset_m / MM - ecc - rcut - 4.0, window.y_mm - window.radius_mm - 2.0
    )
    half = max(0.5 * (top - low), abs(window.x_mm) + window.radius_mm + 2.0)
    return -half, half, low, top


def draw_overview(
    ax: Axes,
    geometry: RotaryGeometry,
    data: BushOrbitData,
    j: int,
    window: ObservationWindow,
) -> None:
    from matplotlib.patches import Circle

    parts = frame_parts(geometry, data, j)
    ax.clear()
    ax.set_aspect("equal")
    ax.grid(True, color="#eef0f3", lw=0.6)
    _draw_parts(ax, parts, None, False)
    ax.add_patch(
        Circle(
            (window.x_mm, window.y_mm),
            window.radius_mm,
            fill=False,
            ec=_WINDOW_COLORS["window"],
            lw=1.6,
            ls="--",
            zorder=8,
        )
    )
    ax.plot(window.x_mm, window.y_mm, "+", color=_WINDOW_COLORS["window"], ms=8, zorder=8)
    x0, x1, y0, y1 = _overview_limits(geometry, window)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title("관측창 위치 (실린더 좌표, 실척)", fontsize=10)


def _film_text(films: dict[str, Any]) -> str:
    def one(label: str, film: float, sep: float | None) -> str:
        if sep is not None and sep <= 0.0:
            return f"{label} 접촉 ({sep:+.2f} µm)"
        return f"{label} {film:.2f} µm"

    return "\n".join(
        [
            one("IN 곡면", films["in_c"], films["in_c_sep"]),
            one("IN 평면", films["in_f"], films["in_f_sep"]),
            one("OUT 곡면", films["out_c"], films["out_c_sep"]),
            one("OUT 평면", films["out_f"], films["out_f_sep"]),
        ]
    )


def build_figure(
    geometry: RotaryGeometry,
    data: BushOrbitData,
    window: ObservationWindow,
    *,
    marks: bool = False,
) -> tuple[Figure, tuple[Callable[[int], None], ViewState]]:
    import matplotlib.pyplot as plt

    _set_korean_font()
    fig = plt.figure(figsize=(12.0, 6.4), dpi=120)
    ax_over = fig.add_axes((0.06, 0.30, 0.34, 0.62))
    ax_win = fig.add_axes((0.46, 0.04, 0.52, 0.88))
    info = fig.text(
        0.06,
        0.17,
        "",
        fontsize=9,
        va="top",
        ha="left",
        color="#333",
        bbox={"facecolor": "white", "edgecolor": "#aaa", "alpha": 0.9},
    )
    state = ViewState(window, marks)

    def update(j: int) -> None:
        draw_overview(ax_over, geometry, data, j, state.window)
        parts = draw_window(ax_win, geometry, data, j, state.window, marks=state.marks)
        info.set_text(_film_text(parts["films"]))

    update(0)
    return fig, (update, state)


def frame_order(data: BushOrbitData) -> np.ndarray:
    deg = np.degrees(np.asarray(data.crank)) % 360.0
    return np.argsort(deg)


def frame_at_angle(data: BushOrbitData, angle_deg: float) -> int:
    deg = np.degrees(np.asarray(data.crank)) % 360.0
    diff = np.abs((deg - angle_deg + 180.0) % 360.0 - 180.0)
    return int(np.argmin(diff))


def render_png(
    path: str | Path,
    *,
    geometry: RotaryGeometry,
    data: BushOrbitData,
    window: ObservationWindow,
    angle_deg: float,
    marks: bool = False,
) -> Path:
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (update, _) = build_figure(geometry, data, window, marks=marks)
    update(frame_at_angle(data, angle_deg))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)
    return path


def render_gif(
    path: str | Path,
    *,
    geometry: RotaryGeometry,
    data: BushOrbitData,
    window: ObservationWindow,
    fps: int = 30,
    marks: bool = False,
) -> Path:
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter

    fig, (update, _) = build_figure(geometry, data, window, marks=marks)
    order = frame_order(data)
    anim = FuncAnimation(
        fig, lambda k: update(int(order[k])), frames=data.frames, interval=1000 / fps
    )
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    anim.save(str(path), writer=PillowWriter(fps=fps))
    plt.close(fig)
    return path


class WindowViewerApp:
    def __init__(
        self,
        root: tk.Tk,
        geometry: RotaryGeometry,
        data: BushOrbitData,
        window: ObservationWindow,
    ) -> None:
        import tkinter as tk
        from tkinter import ttk

        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

        self.root = root
        self.geometry = geometry
        self.data = data
        self.order = frame_order(data)
        self.pos = 0
        self.playing = False
        self.syncing = False
        root.title("mochi — 베인 관측창 예측")

        self.fig, (self.update_draw, self.state) = build_figure(geometry, data, window)
        self.canvas = FigureCanvasTkAgg(self.fig, master=root)  # type: ignore[no-untyped-call]
        widget = self.canvas.get_tk_widget()  # type: ignore[no-untyped-call]
        widget.pack(fill=tk.BOTH, expand=True)

        bar = ttk.Frame(root, padding=6)
        bar.pack(fill=tk.X)
        self.play_text = tk.StringVar(value="▶ 재생")
        ttk.Button(bar, textvariable=self.play_text, command=self.toggle).pack(side=tk.LEFT)
        ttk.Button(bar, text="◀", width=3, command=lambda: self.step(-1)).pack(side=tk.LEFT)
        ttk.Button(bar, text="▶", width=3, command=lambda: self.step(1)).pack(side=tk.LEFT)
        self.slider = ttk.Scale(
            bar, from_=0.0, to=359.999, orient=tk.HORIZONTAL, command=self.on_slide
        )
        self.slider.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=8)
        self.angle_text = tk.StringVar()
        ttk.Label(bar, textvariable=self.angle_text, width=10).pack(side=tk.LEFT)
        ttk.Label(bar, text="θ 이동:").pack(side=tk.LEFT, padx=(8, 2))
        self.angle_entry = ttk.Entry(bar, width=7)
        self.angle_entry.pack(side=tk.LEFT)
        self.angle_entry.bind("<Return>", lambda _e: self.goto_entry())
        ttk.Button(bar, text="정지", command=self.goto_entry).pack(side=tk.LEFT, padx=(2, 8))

        bar2 = ttk.Frame(root, padding=(6, 0, 6, 6))
        bar2.pack(fill=tk.X)
        ttk.Label(bar2, text="관측창 x, y, R (mm):").pack(side=tk.LEFT)
        self.win_entries = []
        for value in (window.x_mm, window.y_mm, window.radius_mm):
            entry = ttk.Entry(bar2, width=7)
            entry.insert(0, f"{value:g}")
            entry.pack(side=tk.LEFT, padx=2)
            entry.bind("<Return>", lambda _e: self.apply_window())
            self.win_entries.append(entry)
        ttk.Button(bar2, text="적용", command=self.apply_window).pack(side=tk.LEFT, padx=(2, 12))
        self.marks_var = tk.BooleanVar(value=False)
        ttk.Checkbutton(
            bar2, text="중심 표시 (O_h, O_p)", variable=self.marks_var, command=self.redraw
        ).pack(side=tk.LEFT)
        ttk.Button(bar2, text="PNG 저장", command=self.save_png).pack(side=tk.RIGHT)
        ttk.Button(bar2, text="GIF 저장", command=self.save_gif).pack(side=tk.RIGHT, padx=6)

        root.bind("<Left>", lambda _e: self.step(-1))
        root.bind("<Right>", lambda _e: self.step(1))
        root.bind("<space>", lambda _e: self.toggle())
        widget.bind("<MouseWheel>", lambda e: self.step(1 if e.delta > 0 else -1))
        widget.bind("<Button-4>", lambda _e: self.step(1))
        widget.bind("<Button-5>", lambda _e: self.step(-1))

        self.show_pos(0)
        self.after_id = self.root.after(33, self.tick)
        root.protocol("WM_DELETE_WINDOW", self.close)

    @property
    def frame(self) -> int:
        return int(self.order[self.pos])

    def frame_angle(self, j: int) -> float:
        return float(np.degrees(self.data.crank[j]) % 360.0)

    def show_pos(self, pos: int) -> None:
        self.pos = int(pos) % self.data.frames
        self.state.marks = bool(self.marks_var.get())
        self.update_draw(self.frame)
        self.angle_text.set(f"θ = {self.frame_angle(self.frame) % 360.0:.1f}°")
        self.canvas.draw_idle()  # type: ignore[no-untyped-call]

    def redraw(self) -> None:
        self.show_pos(self.pos)

    def step(self, delta: int) -> None:
        self.playing = False
        self.play_text.set("▶ 재생")
        self.show_pos(self.pos + delta)
        self.sync_slider()

    def sync_slider(self) -> None:
        self.syncing = True
        self.slider.set(self.frame_angle(self.frame))
        self.syncing = False

    def on_slide(self, value: str) -> None:
        if self.playing or self.syncing:
            return
        j = frame_at_angle(self.data, float(value))
        self.show_pos(int(np.where(self.order == j)[0][0]))

    def goto_entry(self) -> None:
        try:
            angle = float(self.angle_entry.get())
        except ValueError:
            return
        self.playing = False
        self.play_text.set("▶ 재생")
        j = frame_at_angle(self.data, angle % 360.0)
        self.show_pos(int(np.where(self.order == j)[0][0]))
        self.sync_slider()

    def apply_window(self) -> None:
        try:
            x, y, r = (float(e.get()) for e in self.win_entries)
        except ValueError:
            return
        if r <= 0.0:
            return
        self.state.window = replace(self.state.window, x_mm=x, y_mm=y, radius_mm=r)
        self.redraw()

    def toggle(self) -> None:
        self.playing = not self.playing
        self.play_text.set("⏸ 일시정지" if self.playing else "▶ 재생")

    def tick(self) -> None:
        if self.playing:
            self.show_pos(self.pos + 1)
            self.sync_slider()
        self.after_id = self.root.after(33, self.tick)

    def close(self) -> None:
        self.root.after_cancel(self.after_id)
        self.root.destroy()

    def save_png(self) -> None:
        from tkinter import filedialog

        path = filedialog.asksaveasfilename(
            defaultextension=".png",
            initialfile=f"window_theta{self.frame_angle(self.frame):.0f}.png",
            filetypes=[("PNG", "*.png")],
        )
        if path:
            self.fig.savefig(path)

    def save_gif(self) -> None:
        from tkinter import filedialog

        path = filedialog.asksaveasfilename(
            defaultextension=".gif", initialfile="window_cycle.gif", filetypes=[("GIF", "*.gif")]
        )
        if path:
            render_gif(
                path,
                geometry=self.geometry,
                data=self.data,
                window=self.state.window,
                marks=bool(self.marks_var.get()),
            )


def run_window_view(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Vane-fixed observation window prediction.")
    parser.add_argument(
        "--window",
        type=float,
        nargs=3,
        metavar=("X", "Y", "R"),
        default=(0.0, 25.0, 6.0),
        help="window centre x, y and radius (mm)",
    )
    parser.add_argument("--cache", type=str, default="results/cache/orbit_window.npz")
    parser.add_argument("--recompute", action="store_true")
    parser.add_argument("--theta", type=float, default=None, help="crank angle (deg) for --png")
    parser.add_argument("--png", type=str, default=None)
    parser.add_argument("--gif", type=str, default=None)
    parser.add_argument("--marks", action="store_true")
    args = parser.parse_args(argv)

    geometry = RotaryGeometry.default()
    window = ObservationWindow(*args.window)
    data = compute_orbit_data(geometry, cache_path=args.cache, recompute=args.recompute)
    if args.png:
        out = render_png(
            args.png,
            geometry=geometry,
            data=data,
            window=window,
            angle_deg=args.theta or 0.0,
            marks=args.marks,
        )
        print(f"wrote {out}")
        return 0
    if args.gif:
        out = render_gif(args.gif, geometry=geometry, data=data, window=window, marks=args.marks)
        print(f"wrote {out}")
        return 0

    import tkinter as tk

    root = tk.Tk()
    app = WindowViewerApp(root, geometry, data, window)
    if args.theta is not None:
        app.angle_entry.insert(0, f"{args.theta:g}")
        app.goto_entry()
    root.mainloop()
    return 0


if __name__ == "__main__":
    # python -m mochi.film9.animation [--gif PATH] [--film-model NAME] ...: the bush animation.
    # The window viewer runs as: python -m mochi window [...]
    raise SystemExit(run_bush_gui())
