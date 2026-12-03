"""Named R22 rig pressure conditions -- a record, not the physics.

The physics reads the port and recess pressures from the constants in ``mochi.common.chamber``. This
module only records the conditions the rig has been run (or is to be run) at, so one can be
switched in later with ``python scripts/apply_rig_condition.py <name>``, which rewrites those
constants. Nothing in the orbit imports this module, so recording a condition does not change
the physics fingerprint (``mochi.film9.io.physics_fingerprint``) and does not invalidate any cache;
applying one does, as it must. See R22_CONDITIONS.md.
"""

from __future__ import annotations

from dataclasses import dataclass

KGF_PER_CM2_PA = 98066.5
#: one standard atmosphere in kgf/cm^2 (101 325 Pa), the gauge -> absolute offset
ATM_KGF_PER_CM2 = 101325.0 / KGF_PER_CM2_PA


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


_SUC_1023, _DIS_1023 = from_gauge(5.73, 16.06)
#: the recess reading 16 kgf/cm^2 is a GAUGE value too (user 2026-10-23; it had been taken as
#: absolute on 2026-10-21): 16 kgf/cm^2G = 17.033 kgf/cm^2A = 1.6704 MPa
RECESS_KGF_A = 16.0 + ATM_KGF_PER_CM2

CONDITIONS: dict[str, RigCondition] = {
    # the ports in mochi.common.chamber now (2026-10-21); chamber.py still has the recess as 16.0
    # kgf/cm^2A -- this record carries the gauge correction, applied when this is applied
    "seer_a_r290_pressures": RigCondition(
        6.3,
        15.2,
        RECESS_KGF_A,
        "user 2026-10-21: SEER A table (R290 saturation pressures at 9.1 / 43.7 degC); "
        "recess 16 kgf/cm^2G (user 2026-10-23) + 1 atm",
        "R22 saturation at these pressures: 6.8 / 38.8 degC; pressure ratio 2.41; "
        "recess 1.83 kgf/cm^2 above discharge",
    ),
    # measured on the first visualisation run (4800 rpm, 2500 frame/s), not yet applied
    "test_2026-10-23": RigCondition(
        _SUC_1023,  # 5.73 kgf/cm^2G + 1 atm = 6.763 kgf/cm^2A = 0.6632 MPa
        _DIS_1023,  # 16.06 kgf/cm^2G + 1 atm = 17.093 kgf/cm^2A = 1.6763 MPa
        RECESS_KGF_A,  # 16 kgf/cm^2G + 1 atm, assumed unchanged on this run
        "user 2026-10-23: gauge 5.73 / 16.06 kgf/cm^2G on the 4800 rpm visualisation test; "
        "recess 16 kgf/cm^2G (user 2026-10-23) + 1 atm",
        "R22 saturation 9.13 / 43.69 degC = the SEER A temperatures with R22 (CoolProp HEOS); "
        "pressure ratio 2.53; isentropic n 1.094 (saturated) - 1.100 (10 K superheat), so "
        "DEFAULT_POLYTROPIC_EXPONENT 1.10 stands. Recess 17.033 kgf/cm^2A is 0.06 kgf/cm^2 "
        "(6 kPa) BELOW the discharge port here.",
    ),
}
