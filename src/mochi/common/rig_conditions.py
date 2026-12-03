"""Named R22 rig pressure conditions -- a compatibility view of ``inputs/cases/``.

Since 2026-12-03 the cases live in ``inputs/cases/*.toml`` (``docs/INPUT_REGISTRY_SPEC.md``); the
records that used to be written here are the ``status = "recorded"`` cases there. This module only
re-exposes them under the old names (``CONDITIONS``, ``RigCondition``, ``RECESS_KGF_A``) so older
scripts keep working. To make a case the physics default, change ``default_case`` in
``inputs/registry.toml`` (bump the version, CHANGELOG, ``tools/check_inputs.py --lock``). See
R22_CONDITIONS.md.
"""

from __future__ import annotations

from dataclasses import dataclass

from mochi.common import inputs

KGF_PER_CM2_PA = inputs.KGF_PER_CM2_PA
#: one standard atmosphere in kgf/cm^2 (101 325 Pa), the gauge -> absolute offset
ATM_KGF_PER_CM2 = inputs.ATM_KGF_PER_CM2


@dataclass(frozen=True)
class RigCondition:
    """Absolute port pressures (kgf/cm^2A); ``recess_kgf_a`` None = not given yet."""

    suction_kgf_a: float
    discharge_kgf_a: float
    recess_kgf_a: float | None
    source: str
    note: str = ""

    def pa(self) -> tuple[float, float, float | None]:
        rec = None if self.recess_kgf_a is None else self.recess_kgf_a * KGF_PER_CM2_PA
        return self.suction_kgf_a * KGF_PER_CM2_PA, self.discharge_kgf_a * KGF_PER_CM2_PA, rec


def from_gauge(suction_kgf_g: float, discharge_kgf_g: float) -> tuple[float, float]:
    """Gauge readings (kgf/cm^2G) -> absolute (kgf/cm^2A), + 1 atm each."""

    return suction_kgf_g + ATM_KGF_PER_CM2, discharge_kgf_g + ATM_KGF_PER_CM2


def _from_case(case: inputs.Case) -> RigCondition:
    return RigCondition(
        case.kgf_cm2_a("suction"),
        case.kgf_cm2_a("discharge"),
        case.kgf_cm2_a("recess") if case.has("recess") else None,
        str(case.data.get("source", "")),
        str(case.data.get("note", "")),
    )


_IN = inputs.current()
#: the crank side reading 16 kgf/cm^2 is a GAUGE value (user 2026-10-23; it had been taken as
#: absolute on 2026-10-21): 16 kgf/cm^2G = 17.033 kgf/cm^2A = 1.6704 MPa
RECESS_KGF_A = _IN.case("seer_a_r290_pressures").kgf_cm2_a("recess")

#: The recorded (not applied) cases of inputs/cases/, by name.
CONDITIONS: dict[str, RigCondition] = {
    name: _from_case(case) for name, case in _IN.cases.items() if case.status == "recorded"
}
