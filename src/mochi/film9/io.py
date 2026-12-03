"""Measurement runs, caches, physics fingerprint and Tecplot export.

One file per component (2026-10-04). Merged from: ``tecplot``, ``measurement``.
Each section below starts with that module's original documentation.
"""

from __future__ import annotations

import ast
import hashlib
import json
import pathlib
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from mochi.common import inputs, preflight
from mochi.common.chamber import build_cycle_trace
from mochi.common.geometry import RotaryGeometry
from mochi.film9.dynamics import integrate_rotor_bush_orbit

# ================================================================================================
# tecplot -- Minimal Tecplot ASCII (.dat) writer for exporting raw model data.
# ================================================================================================
# The ``results/`` PNGs are for *illustration*; the numbers behind them (film thickness,
# per-part forces and moments, validation curves) are exported here as Tecplot ASCII so they
# can be post-processed in Tecplot rather than read off a picture. Two zone shapes are
# supported, both in ``DATAPACKING=POINT`` layout:
#
# * **1-D point zone** -- one row per sample (e.g. a quantity vs crank angle). Built with
#   :func:`point_zone`.
# * **2-D ordered zone** -- a structured ``I x J`` grid (e.g. film thickness over
#   crank-angle x circumferential position), so Tecplot can draw a contour/surface. Built
#   with :func:`ordered_zone`; the point order is I-fastest (Tecplot's ordered convention).
#
# All zones in one file share a single ``VARIABLES`` list (a Tecplot file-level record), so a
# file is one dataset with one consistent column set. See ``docs/plotting_conventions.md`` and
# PHYSICS.md 4.14.


@dataclass(frozen=True)
class Zone:
    """One Tecplot zone: a title, POINT-ordered columns, and the ordered dimensions.

    ``columns`` holds one 1-D array per variable, already flattened in Tecplot POINT order
    (I-fastest for a 2-D zone). ``dims`` is ``(I,)`` for a line zone or ``(I, J)`` for a
    structured surface; ``prod(dims)`` must equal every column length.

    ``strand_id`` / ``solution_time`` tag the zone as one frame of a transient series: many
    single-line zones sharing a ``strand_id``, each at its own ``solution_time``, let Tecplot
    step/animate through them (e.g. one film-vs-position line per crank angle).
    """

    title: str
    columns: tuple[np.ndarray, ...]
    dims: tuple[int, ...]
    strand_id: int | None = None
    solution_time: float | None = None


def point_zone(
    title: str, columns: list, *, strand_id: int | None = None, solution_time: float | None = None
) -> Zone:
    """A 1-D point zone from equal-length columns (one per variable).

    Pass ``strand_id`` + ``solution_time`` to make this zone one frame of a transient series.
    """

    cols = tuple(np.asarray(c, dtype=float).ravel() for c in columns)
    if not cols:
        raise ValueError("A zone needs at least one column.")
    n = cols[0].size
    if any(c.size != n for c in cols):
        raise ValueError("All columns in a point zone must have the same length.")
    return Zone(
        title=title, columns=cols, dims=(n,), strand_id=strand_id, solution_time=solution_time
    )


def ordered_zone(
    title: str,
    i_values,
    j_values,
    fields: dict,
    *,
    i_name: str | None = None,
    j_name: str | None = None,
) -> tuple[list[str], Zone]:
    """A 2-D ordered (``I x J``) surface zone; returns ``(variable_names, zone)``.

    ``i_values`` (length I) and ``j_values`` (length J) are the two coordinate axes;
    ``fields`` maps each field name to an ``[I, J]`` array. The returned variable names are
    ``[i_name, j_name, *fields]`` -- pass them (once) as the file's ``variables``. Columns
    are flattened I-fastest so Tecplot reads the structured grid correctly.
    """

    i_values = np.asarray(i_values, dtype=float).ravel()
    j_values = np.asarray(j_values, dtype=float).ravel()
    ni, nj = i_values.size, j_values.size
    ii, jj = np.meshgrid(i_values, j_values, indexing="ij")  # both [I, J]
    columns = [ii.flatten(order="F"), jj.flatten(order="F")]
    names = [i_name or "i", j_name or "j"]
    for name, grid in fields.items():
        arr = np.asarray(grid, dtype=float)
        if arr.shape != (ni, nj):
            raise ValueError(f"Field {name!r} must have shape ({ni}, {nj}), got {arr.shape}.")
        columns.append(arr.flatten(order="F"))
        names.append(name)
    return names, Zone(title=title, columns=tuple(columns), dims=(ni, nj))


def physics_stamp() -> str:
    """Digest of the physics source that is current right now.

    Imported lazily: this module is a writer and must not drag the measurement harness in at
    import time (and a file written outside a model run should still be writable).
    """

    return physics_fingerprint()


def read_physics_stamp(path: str | Path) -> str | None:
    """The physics digest a ``.dat`` was written with, or ``None`` if it carries none.

    ``None`` means *unverifiable*, not *current*: files written before the stamp existed look
    exactly like files written by today's model, which is the whole reason for the stamp.
    Callers should treat the two the same way.
    """

    with Path(path).open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("DATASETAUXDATA"):
                _, _, rest = line.partition('physics="')
                return rest.partition('"')[0] or None
            if line.startswith("ZONE"):
                return None  # file-level records are all above the first zone
    return None


def write_dat(
    path: str | Path,
    variables: list[str],
    zones: list[Zone],
    *,
    title: str | None = None,
    stamp: bool = True,
) -> Path:
    """Write a Tecplot ASCII ``.dat`` file (POINT format) and return its path.

    ``variables`` is the file-level column list (shared by every zone); each zone's column
    count must match ``len(variables)``. Parent folders are created as needed.

    ``stamp`` writes a ``DATASETAUXDATA physics="..."`` record naming the physics source that
    produced the file. Every ``.dat`` in this project comes through here, so stamping in one
    place is what lets an exported file say where it came from -- the ``.npz`` orbit caches
    have carried that since they started silently answering with numbers from a superseded
    model, and a ``.dat`` on disk had no way to be checked at all. Tecplot reads AUXDATA as
    metadata and ignores it for plotting. Pass ``stamp=False`` only for a file that is not
    model output (a fixture, a hand-built example).
    """

    path = Path(path)
    if not zones:
        raise ValueError("Need at least one zone to write.")
    nvar = len(variables)
    for zone in zones:
        if len(zone.columns) != nvar:
            raise ValueError(
                f"Zone {zone.title!r} has {len(zone.columns)} columns but {nvar} variables."
            )
        expected = int(np.prod(zone.dims))
        if any(c.size != expected for c in zone.columns):
            raise ValueError(f"Zone {zone.title!r} column length does not match dims {zone.dims}.")

    path.parent.mkdir(parents=True, exist_ok=True)
    var_record = " ".join(f'"{v}"' for v in variables)
    with path.open("w", encoding="utf-8") as handle:
        if title is not None:
            handle.write(f'TITLE = "{title}"\n')
        handle.write(f"VARIABLES = {var_record}\n")
        if stamp:
            handle.write(f'DATASETAUXDATA physics="{physics_stamp()}"\n')
        for zone in zones:
            if len(zone.dims) == 2:
                header = (
                    f'ZONE T="{zone.title}", I={zone.dims[0]}, J={zone.dims[1]}'
                    ", ZONETYPE=ORDERED, DATAPACKING=POINT"
                )
            else:
                header = (
                    f'ZONE T="{zone.title}", I={zone.dims[0]}, ZONETYPE=ORDERED, DATAPACKING=POINT'
                )
            if zone.strand_id is not None:
                header += f", STRANDID={zone.strand_id}"
            if zone.solution_time is not None:
                header += f", SOLUTIONTIME={zone.solution_time:.9g}"
            handle.write(header + "\n")
            rows = np.column_stack(zone.columns)
            np.savetxt(handle, rows, fmt="%.9g", delimiter=" ")
    return path


# ================================================================================================
# measurement -- Shared harness for the expensive coupled-orbit measurements.
# ================================================================================================
# Every physics change in this project has to be paid for with an A-B: the same set of scalars
# before and after, on converged orbits. Doing that by hand went wrong in three specific ways,
# and this module exists to close each one.
#
# **Stale caches.** A coupled orbit is minutes of stiff integration, so results get cached --
# and then the physics changes and the cache silently keeps answering. That is the dangerous
# failure, because nothing about a stale number looks wrong. Entries here are stamped with a
# fingerprint of the physics source, and any entry whose fingerprint no longer matches is
# dropped on load rather than returned.
#
# **Interrupted runs.** A four-case sweep is well past any single sitting. Cases are written
# the moment each finishes and :func:`run_cases` resumes from what is already there, so an
# interrupted sweep costs the case it was in and nothing else. ``only`` runs exactly one case,
# which is what keeps each invocation bounded.
#
# **Drifting channel sets.** Every ad-hoc comparison re-picked which scalars to report, so two
# measurements taken a day apart could not be put in one table. :data:`ORBIT_CHANNELS` fixes
# the set, and it is the full one: all four friction channels and their total, plus the
# kinematic state that explains them.
#
# Usage::
#
#     from mochi.film9.io import CaseSpec, PRODUCTION, run_cases, render_table
#
#     cases = [
#         CaseSpec("0 MPa (production)", {}),
#         CaseSpec("4.0 MPa", {"cavitation_pressure_pa": 4.0e6}),
#     ]
#     rows = run_cases(cases, cache_path, only=1)   # one bounded step
#     print(render_table(rows))

#: One measured case: a label, the source fingerprint, and the scalar channels.
Row = dict[str, Any]

#: The production configuration -- the full methodology, matching every A-B in
#: ``docs/bush_film_revision_2026-08.md`` sections 6.2-6.9. A case is this plus overrides, so
#: a case description is exactly the list of things it changes.
#: Grids and sample counts come from inputs/numerics.toml [film9_production]; the model switches
#: below are methodology and stay here.
_GRID = inputs.current().numerics.film9_production
PRODUCTION: dict[str, Any] = {
    "revolutions": _GRID.revolutions,
    "samples": _GRID.samples,
    "grid_samples": _GRID.grid_samples,
    "n_beta": _GRID.n_beta,
    "n_s": _GRID.n_s,
    "seal_contact": True,
    "curved_shear_moment": True,
    "flat_mixed_lubrication": True,
    "cm_coupling": True,
}

#: Where the physics starts: the coupled-orbit integrator, and the prescribed chamber trace it
#: is handed. Everything these two reach through imports is physics; everything else (plotting,
#: export, GUI) cannot move a number and is deliberately outside, so a relabelled axis does not
#: throw away good measurements. Since 2026-10-04 the unit is a component file, so the physics
#: is geometry, chamber, films, journal, contact and dynamics as whole files (plus
#: rigid_body since the 2026-11-27 split; G-T's bush_contact6 is not a root).
_PHYSICS_ROOTS = ("dynamics", "chamber")


def _package_sources() -> dict[str, pathlib.Path]:
    """Every module of the package by name (``geometry`` -> its file), subpackages included.

    Module names stay unique across ``common/``, ``film9/`` and ``gt7/`` (2026-11-27 split), so
    the digest keys on the bare name as before.
    """

    root = pathlib.Path(__file__).resolve().parents[1]
    out: dict[str, pathlib.Path] = {}
    for p in sorted(root.rglob("*.py")):
        if p.stem in ("__init__", "__main__"):
            continue
        if p.stem in out:
            raise RuntimeError(f"two modules named {p.stem!r}: {out[p.stem]} and {p}")
        out[p.stem] = p
    return out


def _physics_modules() -> tuple[str, ...]:
    """Modules the coupled orbit actually reaches, found by walking the imports.

    This was a hand-written list, and a hand-written list of what some code depends on is a
    thing that silently stops being true. It had: ``reynolds_1d``, which the orbit never
    touches, and it was **missing** ``true_gas_force`` (the gas load itself, called from
    ``rotor_bush_dynamics``), ``rotor_dynamics`` (the rotor equations of motion), ``ports``
    (port timing, so the pressure trace) and ``rotor_profile`` (the contour, so the chamber
    volume). Editing any of those four changed the physics and left every cached measurement
    looking current -- exactly the failure the fingerprint exists to prevent.

    Nested imports count: several of these are function-local. The criterion is mechanical --
    reachable by import from the roots -- which over-includes a little (a diagnostic helper
    that cannot move an answer still invalidates a cache) and that is the right way to be
    wrong here.
    """

    sources = _package_sources()
    available = set(sources)
    edges: dict[str, set[str]] = {}
    for name, path in sources.items():
        tree = ast.parse(path.read_bytes())
        found: set[str] = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.module:
                # ``from mochi.common import inputs`` names the module in the alias, not in
                # ``node.module`` (missed until 2026-12-03, when common/inputs.py arrived)
                modules = [node.module] + [f"{node.module}.{a.name}" for a in node.names]
            elif isinstance(node, ast.Import):
                modules = [alias.name for alias in node.names]
            else:
                continue
            for module in modules:
                parts = module.split(".")
                if parts[0] == "mochi" and parts[-1] in available:
                    found.add(parts[-1])
        edges[name] = found - {name}

    seen = set(_PHYSICS_ROOTS)
    stack = list(_PHYSICS_ROOTS)
    while stack:
        for dependency in edges[stack.pop()]:
            if dependency not in seen:
                seen.add(dependency)
                stack.append(dependency)
    return tuple(sorted(f"{name}.py" for name in seen))


#: Reported for every case, in this order. Friction channels first (the four the compressor
#: has, then their sum), then the kinematic state that explains them.
ORBIT_CHANNELS: tuple[str, ...] = (
    "curved_w",
    "flat_w",
    "flat_boundary_w",
    "flat_viscous_w",
    "curved_couette_w",
    "curved_poiseuille_w",
    "curved_boundary_w",
    "flat_poiseuille_w",
    "bush_w",
    "seal_w",
    "journal_w",
    "total_w",
    "asperity_n",
    "ecc_ratio",
    "curved_sep_um",
    "flat_sep_um",
)


@dataclass(frozen=True, slots=True)
class CaseSpec:
    """One named orbit: the production configuration plus ``overrides``."""

    label: str
    overrides: dict[str, Any] = field(default_factory=dict)

    def options(self) -> dict[str, Any]:
        return {**PRODUCTION, **self.overrides}


def physics_fingerprint() -> str:
    """Short digest of the physics source, so a cached row knows what produced it.

    Hashing the source rather than a version number means nobody has to remember to bump
    anything -- the check cannot be forgotten, which is the point.
    """

    sources = _package_sources()
    digest = hashlib.sha256()
    for name in _physics_modules():
        digest.update(name.encode("utf-8"))
        digest.update(sources[name.removesuffix(".py")].read_bytes())
    current = digest.hexdigest()[:12]
    source = _SAME_PHYSICS_AS.get(current, current)
    # Since 2026-12-03 the values live in inputs/*.toml, outside the hashed source: fold the
    # input digest in (docs/INPUT_REGISTRY_SPEC.md stage 2), or an edited input would leave every
    # cache looking current. Under the inputs that were still written in the source when
    # ``source`` was made, the fingerprint is unchanged, so those caches stay valid.
    physics_inputs = inputs.current().physics_digest
    if _INPUTS_IN_SOURCE.get(source) == physics_inputs:
        return source
    combined = hashlib.sha256(f"{source}+inputs:{physics_inputs}".encode()).hexdigest()
    return combined[:12]


#: Source digests proven to be the same physics as an earlier digest, so caches made under the
#: earlier one stay valid. Each entry needs a bitwise-identical orbit before and after; it is
#: keyed on the exact new digest, so any later edit to a physics file falls out of it.
#:
#: * 2026-11-27 package split (src/mochi -> common/, film9/, gt7/; mass data and reference
#:   kinematics cut from dynamics.py into common/rigid_body.py, code unchanged): a 1-revolution
#:   orbit and six G-T static frames matched to the last bit
#:   (scripts/check_code_move_equivalence.py).
#: * 2026-12-03 input registry stage 1 (constant values moved from src to inputs/*.toml and read
#:   back through common/inputs.py, formulas unchanged): the same 1-revolution orbit and six G-T
#:   static frames, 80 arrays, matched to the last bit against the pre-move backup.
#:   NOTE until stage 2: the source hash does not see inputs/*.toml, so an edit there does not
#:   move this fingerprint yet (INPUT_REGISTRY_SPEC stage 2 folds the input digest in).
#: Source fingerprint -> ``Inputs.physics_digest`` of the values that were written into that
#: source. ``e49c0fee2131`` is the source the stage-1 move started from; its values are exactly
#: today's ``inputs/`` (bitwise check of 2026-12-03), so they map onto it.
_INPUTS_IN_SOURCE: dict[str, str] = {
    "e49c0fee2131": "fff31f31dedd",
}

_SAME_PHYSICS_AS: dict[str, str] = {
    "07438ea38c38": "e49c0fee2131",  # 2026-11-27 package split
    "c36fb23462f9": "e49c0fee2131",  # 2026-12-03 input registry stage 1 (inputs.py now hashed)
    # 2026-12-03 stage 2: preflight + stamps (common/preflight.py, probe params); no formula
    # touched, the same 80 arrays bitwise identical again
    "8fe7ddfc72f4": "e49c0fee2131",
    # 2026-12-03 direction audit stages 1-2: coordinates moved to common/frames.py (now hashed),
    # loads evaluable at any KinematicState, load ledger; the same 80 arrays bitwise identical
    "3d9a19eca78b": "e49c0fee2131",
    # 2026-12-03 audit stage 1, remaining sites: frames.flat_moment_to_world (the three -side*M
    # mirrors in film9/gt7) and frames.groove_height_on_vane; the same 80 arrays bitwise identical
    "a78afe8b7ff9": "e49c0fee2131",
    # 2026-12-03 wording only: mouth/recess -> chamber/crank side in comments, docstrings and
    # messages (identifiers kept); the 80 arrays bitwise identical to the s-unified reference
    # (tests/data/equivalence_reference_2026-12-03_flat_s.npz), whose source digest is a086c6778deb
    "c446675e3f7c": "a086c6778deb",
}


def load_cache(path: pathlib.Path, *, quiet: bool = False) -> dict[str, Row]:
    """Cached rows still valid for the current physics, keyed by label.

    Rows stamped with a different fingerprint are **dropped**, not returned: a stale number
    is worse than a missing one, because it will be quoted.
    """

    if not path.exists():
        return {}
    stored = json.loads(path.read_text(encoding="utf-8"))
    current = physics_fingerprint()

    def valid(row: Row) -> bool:
        # The fingerprint covers the source, the case-independent inputs and the default case;
        # a row run at another case or with declared overrides also carries its stamp, which
        # must still match the registry. Rows from before the stamps (2026-12-03) have none:
        # the fingerprint alone vouches for them, as it always did.
        if row.get("fingerprint") != current:
            return False
        return "inputs" not in row or preflight.stamp_status(row["inputs"])[0] == "ok"

    fresh = {r["label"]: r for r in stored if valid(r)}
    stale = len(stored) - len(fresh)
    if stale and not quiet:
        print(f"  physics changed -- discarding {stale} stale cached case(s) in {path.name}")
    return fresh


def _measure(case: CaseSpec, geometry: RotaryGeometry, trace: Any) -> Row:
    reason = f"run_cases {case.label}: {case.overrides}" if case.overrides else None
    orbit = integrate_rotor_bush_orbit(
        geometry, trace=trace, label=f"run_cases {case.label}", declare_reason=reason,
        **case.options(),
    )  # fmt: skip
    row: Row = {
        "label": case.label,
        "fingerprint": physics_fingerprint(),
        "inputs": orbit.inputs_stamp,
        "curved_w": orbit.curved_friction_power_w,
        "flat_w": orbit.flat_friction_power_w,
        "flat_boundary_w": orbit.flat_boundary_friction_power_w,
        "flat_viscous_w": orbit.flat_viscous_friction_power_w,
        # Both films split three ways -- Couette, Poiseuille, boundary -- so a total can be
        # read as what it is made of. All six are already inside curved_w / flat_w.
        "curved_couette_w": orbit.curved_couette_friction_power_w,
        "curved_poiseuille_w": orbit.curved_poiseuille_friction_power_w,
        "curved_boundary_w": orbit.curved_boundary_friction_power_w,
        "flat_poiseuille_w": orbit.flat_poiseuille_friction_power_w,
        # ... and every one of the six again per piece. IN faces suction, OUT faces
        # compression to discharge, and the OUT arc closes onto its land for ~40% of the
        # cycle where IN never does: a bush total conceals which side produced it.
        **{f"{k}_w": v for k, v in orbit.piece_friction_power_w.items()},
        **{f"{k}_asperity_n": v for k, v in orbit.piece_asperity_load_n.items()},
        "bush_w": orbit.bush_friction_power_w,
        "seal_w": orbit.seal_contact_friction_power_w,
        "journal_w": orbit.journal_friction_power_w,
        "asperity_n": orbit.mean_flat_asperity_load_n,
        "ecc_ratio": orbit.peak_curved_eccentricity_ratio,
        "curved_sep_um": orbit.minimum_curved_separation_m * 1e6,
        "flat_sep_um": orbit.minimum_flat_separation_m * 1e6,
    }
    row["total_w"] = float(row["bush_w"]) + float(row["seal_w"]) + float(row["journal_w"])
    return row


def run_cases(
    cases: Sequence[CaseSpec],
    cache_path: pathlib.Path,
    *,
    only: int | None = None,
    geometry: RotaryGeometry | None = None,
) -> list[Row]:
    """Measure every case, resuming from cache and saving each row as it lands.

    ``only`` (1-based) restricts the work to a single case, which is how a sweep longer than
    one sitting gets done: call it once per case. Cached cases are always returned whether or
    not ``only`` selects them, so the table fills in as the sweep proceeds.
    """

    geometry = RotaryGeometry.default() if geometry is None else geometry
    trace = build_cycle_trace(geometry)
    done = load_cache(cache_path)
    rows: list[Row] = []
    for index, case in enumerate(cases, start=1):
        if case.label in done:
            rows.append(done[case.label])
            continue
        if only is not None and index != only:
            continue
        changed = ", ".join(f"{k}={v}" for k, v in case.overrides.items()) or "production"
        print(f"  case {index}/{len(cases)}: {case.label}  [{changed}] ...", flush=True)
        rows.append(_measure(case, geometry, trace))
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(json.dumps(rows, indent=2, ensure_ascii=False), encoding="utf-8")
    return rows


#: Column header, width, and format for the default table. Kept beside the channel list so
#: the two cannot drift.
_TABLE: tuple[tuple[str, str, int, str], ...] = (
    ("curved_w", "곡면막", 9, "9.3f"),
    ("flat_w", "평면막", 9, "9.3f"),
    ("bush_w", "부시계", 9, "9.3f"),
    ("seal_w", "씰", 8, "8.3f"),
    ("journal_w", "저널", 8, "8.3f"),
    ("total_w", "합계", 10, "10.3f"),
    ("asperity_n", "F_asp(N)", 10, "10.1f"),
    ("ecc_ratio", "편심비", 8, "8.3f"),
    ("curved_sep_um", "최소곡면", 11, "9.4f"),
)


def render_table(rows: Sequence[Row], *, label_width: int = 22) -> str:
    """The standard comparison table: one row per case, channels in a fixed order."""

    header = f"{'case':{label_width}}" + "".join(f"{name:>{w}}" for _, name, w, _ in _TABLE)
    lines = [header, "-" * len(header)]
    for row in rows:
        cells = "".join(f"{row[key]:{fmt}}" for key, _, _, fmt in _TABLE)
        lines.append(f"{row['label']:{label_width}}{cells}")
    return "\n".join(lines)


#: Label, and the component key it sums. Order is film-major so the two films read as blocks.
_PIECE_ROWS: tuple[tuple[str, str], ...] = (
    ("곡면 Couette", "curved_couette"),
    ("곡면 Poiseuille", "curved_poiseuille"),
    ("곡면 경계(접촉)", "curved_boundary"),
    ("평면 Couette", "flat_couette"),
    ("평면 Poiseuille", "flat_poiseuille"),
    ("평면 경계(접촉)", "flat_boundary"),
)


def render_piece_table(rows: Sequence[Row]) -> str:
    """Each case split by mechanism AND by piece: IN faces suction, OUT faces discharge.

    A bush total says how much is lost, not where or by what. These two questions are the ones
    the total cannot answer:

    * **By mechanism.** Couette scales with sliding speed, Poiseuille with the pressure
      gradient, boundary with the asperity load. A curved film that is mostly boundary is a
      rubbing contact wearing metal; the same watts as Couette would be an oil film doing its
      job. Only the split tells them apart.
    * **By piece.** IN and OUT are not variations on one another. IN faces suction for the
      whole cycle; OUT faces compression rising to discharge, and its arc closes onto the
      sealing land for about 40% of the revolution where IN never closes at all.

    The two are printed together because the interesting reading is a cell, not a margin --
    which mechanism, on which side.
    """

    if not rows:
        return "(no cases measured)"
    out: list[str] = []
    for row in rows:
        header = f"{row['label']:26}{'IN (흡입)':>14}{'OUT (토출)':>14}{'합계':>12}{'IN 비중':>10}"
        out.append(header)
        out.append("-" * 76)
        for label, key in _PIECE_ROWS:
            a, b = row.get(f"in_{key}_w"), row.get(f"out_{key}_w")
            if a is None or b is None:
                continue
            total = a + b
            share = f"{a / total:9.1%}" if abs(total) > 1e-12 else f"{'--':>9}"
            out.append(f"  {label:24}{a:14.4f}{b:14.4f}{total:12.4f}{share}")
        asp_in, asp_out = row.get("in_asperity_n"), row.get("out_asperity_n")
        if asp_in is not None and asp_out is not None:
            total = asp_in + asp_out
            share = f"{asp_in / total:9.1%}" if abs(total) > 1e-12 else f"{'--':>9}"
            out.append(
                f"  {'평면 조도 하중 (N)':24}{asp_in:14.1f}{asp_out:14.1f}{total:12.1f}{share}"
            )
        out.append(f"  {'부시계 (W)':24}{'':14}{'':14}{row['bush_w']:12.4f}")
        out.append("")
    out.append(
        "경계(접촉) 항 둘은 mu_b = 0.10 에 선형이다 -- 그 상수의 감도가 곧 이 두 행의 감도다."
    )
    return "\n".join(out)


def compare(rows: Sequence[Row], *, baseline: int = 0) -> str:
    """The same rows as changes against one of them -- the A-B this project reports.

    Percentages are omitted where the baseline is near zero, and a reminder of the noise
    floor is printed: a 1 ULP perturbation moves bush loss by 0.6-2.8 % (docs section 6.3),
    so a few percent is not a result.
    """

    if not rows:
        return "(no cases measured)"
    base = rows[baseline]
    keys = ("bush_w", "seal_w", "journal_w", "total_w", "asperity_n", "ecc_ratio")
    header = f"{'case vs ' + base['label']:34}" + "".join(f"{k:>14}" for k in keys)
    lines = [header, "-" * len(header)]
    for row in rows:
        if row is base:
            continue
        cells = ""
        for key in keys:
            ref = base[key]
            cells += f"{(row[key] / ref - 1.0) * 100:+13.1f}%" if abs(ref) > 1e-9 else f"{'--':>14}"
        lines.append(f"{row['label']:34}{cells}")
    lines.append("")
    lines.append("궤도 잡음 바닥은 부시 손실 기준 0.6-2.8 % (docs 6.3) -- 그 아래는 결과가 아니다.")
    return "\n".join(lines)


def stale_exports(directory: pathlib.Path) -> list[tuple[pathlib.Path, str]]:
    """Exported ``.dat`` files under ``directory`` that the current physics did not produce.

    Returns ``(path, stamp)`` pairs, ``stamp`` being what the file claims (``"unstamped"`` when
    it claims nothing -- which counts as stale, because an unverifiable file is exactly the one
    that gets quoted as current).

    This is the ``.dat`` half of what :func:`load_cache` does for measurement rows. It reports
    rather than deletes: regenerating ``results/`` is minutes of integration, so the decision
    belongs to whoever is looking at the list.
    """

    current = physics_fingerprint()
    stale: list[tuple[pathlib.Path, str]] = []
    for path in sorted(directory.rglob("*.dat")):
        stamp = read_physics_stamp(path)
        if stamp != current:
            stale.append((path, stamp or "unstamped"))
    return stale
