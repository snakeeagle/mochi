"""What a run actually uses, what the registry says it should use, and the result check.

``docs/INPUT_REGISTRY_SPEC.md`` §5–6. The two model entry points call this before they compute:
:func:`mochi.film9.dynamics.integrate_rotor_bush_orbit` (유막 9 자유도) and
:class:`mochi.gt7.bush_contact6.Bush6Model` (G-T contact model). Each builds a flat dictionary of
the input values it is about to use (``used``) from its *actual arguments*, and the same builder
applied to the registry defaults of the declared case gives ``expected``. Their difference must
be empty apart from the declared overrides (:func:`mochi.common.inputs.verify_run`).

Stamp keys (dotted; SI units)::

    case.suction_pa  case.discharge_pa  case.recess_pa  case.polytropic_exponent
    lubricant.viscosity_pa_s  lubricant.cavitation_pressure_pa
    contact.curved.<AsperityParams field>  contact.flat.<AsperityParams field>
    contact.pressure_cap_pa  contact.seal_palmgren_coeff
    contact.mu.bush_boundary  contact.mu.seal  contact.mu.journal_equivalent (G-T)
    contact.gt7.<winkler_length_m | winkler_modulus_pa | chi_s_per_m | seal_normal_n> (G-T)
    parts.roller_mass_kg  parts.roller_polar_inertia_kg_m2  parts.bush_piece_mass_kg
    parts.bush_piece_polar_inertia_kg_m2 (NaN = derived from the mass)
    parts.roller_cm_offset_n_m  parts.roller_cm_offset_tau_m
    geometry.rotary.<RotaryGeometry field, not frequency_hz>  geometry.bush.<SwingBush field>
    geometry.journal.clearance_m  geometry.axial.clearance_per_side_m

Grids, revolutions, rpm and the model switches are recorded (``recorded``) but not compared:
they are the run's own choices, and a result keeps them next to its numbers.

If a run does not declare a case, the case is *inferred*: the first registered case (default
first) whose four case values equal the run's. Every other deviation still has to be declared.
"""

from __future__ import annotations

import json
import os
import sys
from collections.abc import Iterable, Mapping
from dataclasses import fields, replace
from pathlib import Path
from typing import Any

from mochi.common import films as _films
from mochi.common import inputs
from mochi.common.contact import (
    _MAX_ASPERITY_PRESSURE_PA,
    BUSH_CURVED_ASPERITY,
    BUSH_FLAT_ASPERITY,
    COMPOSITE_ROUGHNESS_M,
    ROTOR_CYLINDER_FRICTION_COEFF,
    SEAL_PALMGREN_COEFF,
    AsperityParams,
)
from mochi.common.films import AXIAL_CLEARANCE_M
from mochi.common.geometry import RotaryGeometry, SwingBush
from mochi.common.journal import JOURNAL_CLEARANCE_M, ROTOR_MASS_KG
from mochi.common.rigid_body import (
    BUSH_PIECE_MASS_KG,
    FLAT_BOUNDARY_COEFF,
    ROTOR_CM_OFFSET_N_M,
    ROTOR_CM_OFFSET_TAU_M,
    ROTOR_POLAR_INERTIA_KG_M2,
)

NAN = float("nan")
CASE_KEYS = ("case.suction_pa", "case.discharge_pa", "case.recess_pa", "case.polytropic_exponent")


def _num(value: float | None) -> float:
    return NAN if value is None else float(value)


def _asperity(prefix: str, params: AsperityParams) -> dict[str, float]:
    return {f"{prefix}.{f.name}": float(getattr(params, f.name)) for f in fields(params)}


def _geometry(geometry: RotaryGeometry, bush: SwingBush) -> dict[str, float]:
    out = {
        f"geometry.rotary.{f.name}": float(getattr(geometry, f.name))
        for f in fields(geometry)
        if f.name != "frequency_hz"
    }
    out.update({f"geometry.bush.{f.name}": float(getattr(bush, f.name)) for f in fields(bush)})
    return out


def case_values(name: str) -> dict[str, float]:
    case = inputs.current().case(name)
    return {
        "case.suction_pa": case.suction_pa,
        "case.discharge_pa": case.discharge_pa,
        "case.recess_pa": case.recess_pa,
        "case.polytropic_exponent": case.polytropic_exponent,
    }


# ------------------------------------------------------------------------------------------------
# 유막 9 자유도 (film9.dynamics.integrate_rotor_bush_orbit)
# ------------------------------------------------------------------------------------------------


def film9_used(
    geometry: RotaryGeometry,
    bush: SwingBush,
    *,
    rotor_mass_kg: float,
    rotor_inertia_kg_m2: float,
    piece_mass_kg: float,
    piece_inertia_kg_m2: float | None,
    journal_clearance_m: float,
    seal_friction_coefficient: float,
    recess_pressure_pa: float,
    suction_port_pressure_pa: float,
    discharge_port_pressure_pa: float,
    polytropic_exponent: float,
    cavitation_pressure_pa: float | None,
    asperity_curved: AsperityParams,
    asperity_flat: AsperityParams,
    rotor_cm_n_m: float,
    rotor_cm_tau_m: float,
) -> dict[str, float]:
    """The input values one 9-DOF run uses, as stamp keys."""

    out = {
        "case.suction_pa": float(suction_port_pressure_pa),
        "case.discharge_pa": float(discharge_port_pressure_pa),
        "case.recess_pa": float(recess_pressure_pa),
        "case.polytropic_exponent": float(polytropic_exponent),
        # the film solvers take the viscosity as a default argument bound at import time
        "lubricant.viscosity_pa_s": float(_films.LUBRICANT_VISCOSITY_PA_S),
        "lubricant.cavitation_pressure_pa": _num(cavitation_pressure_pa),
        "contact.pressure_cap_pa": float(_MAX_ASPERITY_PRESSURE_PA),
        "contact.seal_palmgren_coeff": float(SEAL_PALMGREN_COEFF),
        "contact.mu.bush_boundary": float(FLAT_BOUNDARY_COEFF),
        "contact.mu.seal": float(seal_friction_coefficient),
        "parts.roller_mass_kg": float(rotor_mass_kg),
        "parts.roller_polar_inertia_kg_m2": float(rotor_inertia_kg_m2),
        "parts.bush_piece_mass_kg": float(piece_mass_kg),
        "parts.bush_piece_polar_inertia_kg_m2": _num(piece_inertia_kg_m2),
        "parts.roller_cm_offset_n_m": float(rotor_cm_n_m),
        "parts.roller_cm_offset_tau_m": float(rotor_cm_tau_m),
        "geometry.journal.clearance_m": float(journal_clearance_m),
        "geometry.axial.clearance_per_side_m": float(AXIAL_CLEARANCE_M),
    }
    out.update(_asperity("contact.curved", asperity_curved))
    out.update(_asperity("contact.flat", asperity_flat))
    out.update(_geometry(geometry, bush))
    return out


def film9_expected(case: str) -> dict[str, float]:
    """``film9_used`` of the production defaults at ``case``."""

    c = case_values(case)
    return film9_used(
        RotaryGeometry.default(),
        SwingBush(),
        rotor_mass_kg=ROTOR_MASS_KG,
        rotor_inertia_kg_m2=ROTOR_POLAR_INERTIA_KG_M2,
        piece_mass_kg=BUSH_PIECE_MASS_KG,
        piece_inertia_kg_m2=None,
        journal_clearance_m=JOURNAL_CLEARANCE_M,
        seal_friction_coefficient=ROTOR_CYLINDER_FRICTION_COEFF,
        recess_pressure_pa=c["case.recess_pa"],
        suction_port_pressure_pa=c["case.suction_pa"],
        discharge_port_pressure_pa=c["case.discharge_pa"],
        polytropic_exponent=c["case.polytropic_exponent"],
        cavitation_pressure_pa=float(inputs.current().lubricant.cavitation_pressure_pa),
        asperity_curved=replace(BUSH_CURVED_ASPERITY, roughness_m=COMPOSITE_ROUGHNESS_M),
        asperity_flat=replace(BUSH_FLAT_ASPERITY, roughness_m=COMPOSITE_ROUGHNESS_M),
        rotor_cm_n_m=ROTOR_CM_OFFSET_N_M,
        rotor_cm_tau_m=ROTOR_CM_OFFSET_TAU_M,
    )


# ------------------------------------------------------------------------------------------------
# G-T contact model (gt7.bush_contact6.Bush6Model)
# ------------------------------------------------------------------------------------------------


def gt7_used(geometry: RotaryGeometry, bush: SwingBush, config: Any) -> dict[str, float]:
    """The input values one G-T model uses (``config`` is a ``Bush6Config``), as stamp keys."""

    out = {
        "case.suction_pa": float(config.suction_port_pressure_pa),
        "case.discharge_pa": float(config.discharge_port_pressure_pa),
        "case.recess_pa": float(config.recess_pressure_pa),
        "case.polytropic_exponent": float(config.polytropic_exponent),
        "contact.pressure_cap_pa": float(_MAX_ASPERITY_PRESSURE_PA),
        "contact.mu.bush_boundary": float(config.mu_b),
        "contact.mu.journal_equivalent": float(config.mu_j),
        "contact.mu.seal": float(config.mu_s),
        "contact.gt7.winkler_length_m": float(config.winkler_length_m),
        "contact.gt7.winkler_modulus_pa": float(config.winkler_modulus_pa),
        "contact.gt7.chi_s_per_m": float(config.chi_s_per_m),
        "contact.gt7.seal_normal_n": float(config.seal_normal_n),
        "parts.roller_mass_kg": float(ROTOR_MASS_KG),
        "parts.roller_polar_inertia_kg_m2": float(ROTOR_POLAR_INERTIA_KG_M2),
        "parts.bush_piece_mass_kg": float(BUSH_PIECE_MASS_KG),
        "parts.roller_cm_offset_n_m": float(ROTOR_CM_OFFSET_N_M),
        "parts.roller_cm_offset_tau_m": float(ROTOR_CM_OFFSET_TAU_M),
        "geometry.axial.clearance_per_side_m": float(AXIAL_CLEARANCE_M),
    }
    out.update(_asperity("contact.curved", config.asperity_curved))
    out.update(_asperity("contact.flat", config.asperity_flat))
    out.update(_geometry(geometry, bush))
    return out


def gt7_expected(case: str) -> dict[str, float]:
    from mochi.gt7.bush_contact6 import Bush6Config  # gt7 imports this module

    c = case_values(case)
    config = Bush6Config(
        recess_pressure_pa=c["case.recess_pa"],
        suction_port_pressure_pa=c["case.suction_pa"],
        discharge_port_pressure_pa=c["case.discharge_pa"],
        polytropic_exponent=c["case.polytropic_exponent"],
    )
    return gt7_used(RotaryGeometry.default(), SwingBush(), config)


_EXPECTED = {"film9": film9_expected, "gt7": gt7_expected}


def probe_params(
    stamp: Mapping[str, Any], asperity_curved: AsperityParams, asperity_flat: AsperityParams
) -> dict[str, Any]:
    """The ``params`` block of every 9-DOF film-probe record (spec 5): the per-face G-T
    parameters and the oil viscosity the run used, and which inputs it ran under. Built here so
    the dynamics module itself never names a viscosity (the film solvers own it)."""

    def as_dict(params: AsperityParams) -> dict[str, float]:
        return {f.name: getattr(params, f.name) for f in fields(params)}

    return {
        "asperity_curved": as_dict(asperity_curved),
        "asperity_flat": as_dict(asperity_flat),
        "viscosity_pa_s": stamp["resolved"]["lubricant.viscosity_pa_s"],
        "inputs": {k: stamp[k] for k in ("version", "digest", "case", "overrides")},
    }


# ------------------------------------------------------------------------------------------------
# declaring, checking, stamping
# ------------------------------------------------------------------------------------------------


def infer_case(used: Mapping[str, float]) -> str | None:
    """The registered case (default first) whose case values equal the run's, else None."""

    cur = inputs.current()
    names = [cur.default_case] + sorted(n for n in cur.cases if n != cur.default_case)
    for name in names:
        case = cur.cases[name]
        if not case.has("recess") or "polytropic_exponent" not in case.data:
            continue
        if not inputs.differences({k: used[k] for k in CASE_KEYS}, case_values(name)):
            return name
    return None


def declare(
    model: str, used: Mapping[str, float], *, case: str | None = None, reason: str
) -> inputs.Resolved:
    """Declare everything in which ``used`` differs from ``case`` as an override, with ``reason``.

    For a run whose deviations are its purpose and are named elsewhere (a sensitivity case of
    :func:`mochi.film9.io.run_cases`, a dug bush of the clearance study): the reason says why.
    """

    name = inputs.current().case(case).name
    expected = _EXPECTED[model](name)
    overrides = {k: a for k, a, _ in inputs.differences(used, expected) if a is not None}
    return inputs.resolve(name, overrides, reason if overrides else "")


def check(
    model: str,
    used: Mapping[str, float],
    *,
    declared: inputs.Resolved | None,
    allow_stale: bool,
    label: str,
    recorded: Mapping[str, Any],
    declare_reason: str | None = None,
) -> dict[str, Any]:
    """Preflight of one run; returns its stamp (see :func:`mochi.common.inputs.verify_run`).

    ``declare_reason``: the caller declares every deviation of this run as an override with
    that reason (a named sensitivity or sweep case); the stamp lists them.
    """

    if declared is None and declare_reason:
        inferred = infer_case(used)
        declared = replace(
            declare(model, used, case=inferred, reason=declare_reason),
            inferred=inferred is not None,
        )
    if declared is None:
        inferred = infer_case(used)
        name = inputs.current().default_case if inferred is None else inferred
        declared = inputs.Resolved(name, {}, "", inferred=inferred is not None)
    return inputs.verify_run(
        used,
        _EXPECTED[model](declared.case),
        declared=declared,
        allow_stale=allow_stale,
        label=label,
        model=model,
        recorded=recorded,
    )


# ------------------------------------------------------------------------------------------------
# results (spec 6.2 case 3, tools/check_inputs.py --results)
# ------------------------------------------------------------------------------------------------


def _stamps(data: Any) -> Iterable[tuple[str, Any]]:
    """``(label, stamp-or-None)`` for a result JSON: one dict, or a list of cached rows."""

    if isinstance(data, list):
        for i, row in enumerate(data):
            if isinstance(row, Mapping):
                yield str(row.get("label", i)), row.get("inputs")
    elif isinstance(data, Mapping):
        yield str(data.get("case", data.get("label", ""))), data.get("inputs")


def _is_model_result(data: Any) -> bool:
    rows = data if isinstance(data, list) else [data]
    # 유막 9 자유도 results carry a physics fingerprint; G-T meta.json files carry their
    # Bush6Config as "config" (no fingerprint before the stamps)
    keys = ("fingerprint", "inputs", "config")
    return any(isinstance(r, Mapping) and any(k in r for k in keys) for r in rows)


def stamp_status(stamp: Mapping[str, Any] | None) -> tuple[str, list]:
    """``("ok" | "stale" | "missing", differences)`` of one stamp against today's inputs."""

    if not stamp:
        return "missing", []
    model, case = stamp.get("model"), stamp.get("case")
    if model not in _EXPECTED or case not in inputs.current().cases:
        return "stale", [(f"model/case {model}/{case}", None, None)]
    target = {**_EXPECTED[model](case), **stamp.get("overrides", {})}
    diffs = inputs.differences(stamp.get("resolved", {}), target)
    return ("stale" if diffs else "ok"), diffs


def result_status(path: Path, *, model_result: bool = False) -> list[tuple[str, str, list]]:
    """``(label, status, differences)`` per result in a JSON file.

    ``model_result``: the caller knows the file is a model result (a reader naming its own
    inputs), so a missing stamp is "missing". Otherwise (scanning ``results/``) only files that
    carry a physics fingerprint or a stamp count, and the rest return [].
    """

    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return [("(읽을 수 없음)", "missing", [])] if model_result else []
    if not (model_result or _is_model_result(data)):
        return []
    return [(label, *stamp_status(stamp)) for label, stamp in _stamps(data)]


def result_files(paths: Iterable[Path], pattern: str = "*.json") -> list[Path]:
    """Files matching ``pattern`` under ``paths`` (files or folders)."""

    out: list[Path] = []
    for p in map(Path, paths):
        out.extend(sorted(p.rglob(pattern)) if p.is_dir() else [p])
    return out


def verify_results(
    paths: list[Path], *, allow_stale: bool = False, pattern: str = "meta.json"
) -> list[dict[str, Any]]:
    """Stop before reading results whose ``inputs`` stamp is missing or differs (spec 6.2.3).

    Returns one record per stale or unstamped result (empty when all are current); with
    ``allow_stale`` the caller continues and should mark its output as made from old inputs.
    """

    problems: list[dict[str, Any]] = []
    for path in result_files(paths, pattern):
        for label, status, diffs in result_status(path, model_result=True):
            if status != "ok":
                problems.append({"path": str(path), "label": label, "status": status,
                                 "differences": diffs})  # fmt: skip
    if problems and not allow_stale:
        lines = [f"[입력 점검] 멈춤: 최신 입력과 맞지 않는 결과 {len(problems)}개"]
        for p in problems[:20]:
            what = "기록 없음" if p["status"] == "missing" else f"값 {len(p['differences'])}개 다름"
            lines.append(f"  {p['path']} [{p['label']}]: {what}")
            for key, a, b in p["differences"][:5]:
                changed = inputs.changed_in(key)
                lines.append(f"      {key}: 결과 {a} / 최신 {b} (바뀐 버전 {changed})")
        if len(problems) > 20:
            lines.append(f"  … 그 밖에 {len(problems) - 20}개")
        lines.append(
            "  다시 돌리거나, 일부러 옛 결과를 쓰려면 --allow-stale 을 붙이세요 "
            "(그림·표에 '옛 입력' 표시)."
        )
        raise inputs.StaleInputError("\n".join(lines))
    return problems


def guard_results(paths: list[Path], *, label: str, argv: list[str] | None = None) -> bool:
    """For a script that reads model results: stop on stale or unstamped ones (spec 6.1).

    ``--allow-stale`` (taken out of ``argv``, default ``sys.argv``, before the script parses its
    own arguments) or ``MOCHI_ALLOW_STALE=1`` lets it continue; returns True then, and the
    script's figures and tables are made from old inputs.
    """

    args = sys.argv if argv is None else argv
    allow = os.environ.get("MOCHI_ALLOW_STALE") == "1" or "--allow-stale" in args
    while "--allow-stale" in args:
        args.remove("--allow-stale")
    problems = verify_results(paths, allow_stale=allow)
    if problems:
        print(
            f"[입력 점검] {label}: 최신 입력과 맞지 않는 결과 {len(problems)}개를 --allow-stale 로 "
            "읽습니다. 이 실행의 그림·표는 옛 입력 결과입니다."
        )
    return bool(problems)
