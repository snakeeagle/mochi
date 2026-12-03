"""Input registry loader: every model input comes from the repository's ``inputs/`` folder.

``inputs/`` (repository root, outside ``src``) is the single source of the R22 machine's inputs:
materials, parts, geometry, lubricant, contact, grids and the operating cases
(``docs/INPUT_REGISTRY_SPEC.md``). This module holds **no values**. It finds the folder, reads the
TOML files, checks them (required fields, unit suffixes, signs, cross references, the ``check_*``
values) and computes the few derived values a reader wants to see (per-pair E', masses rescaled by
density, the oil viscosity at the sump temperature).

The other ``mochi.common`` modules keep their constant names and take the values from here, e.g.
``JOURNAL_CLEARANCE_M = inputs.current().geometry.journal.clearance_m``. Their own formulas stay
where they were, evaluated in the same order, so moving a value here does not move a bit.

Folder lookup: ``$MOCHI_INPUTS`` if set, else the first ``inputs/registry.toml`` found walking up
from this file. Not found is an error -- there is no silent default.

Import order: this module imports nothing from ``mochi`` at import time (only :func:`verify_results`
reaches :mod:`mochi.common.preflight`, inside the call); every other module may import it.
"""

from __future__ import annotations

import hashlib
import json
import os
import tomllib
from collections.abc import Iterator, Mapping
from dataclasses import dataclass
from functools import lru_cache
from math import isfinite, log10
from pathlib import Path
from typing import Any

#: 1 kgf/cm^2 in Pa (unit conversion, not an input).
KGF_PER_CM2_PA = 98066.5
#: One standard atmosphere in kgf/cm^2, the gauge -> absolute offset.
ATM_KGF_PER_CM2 = 101325.0 / KGF_PER_CM2_PA
#: Relative tolerance of the ``check_*`` comparisons (catches a mistyped input, not round-off).
CHECK_RTOL = 1.0e-3

ENV_VAR = "MOCHI_INPUTS"
LOCK_NAME = "registry.lock"
PORTS = ("suction", "discharge", "recess")

# Every numeric key carries its unit as a suffix, or is a known dimensionless name.
_UNIT_SUFFIXES = (
    "_pa", "_m", "_mm", "_kg", "_kg_m2", "_kg_m3", "_deg", "_c", "_hz", "_n", "_s_per_m",
    "_per_m2", "_per_pa", "_pa_s", "_cst", "_g_cm3", "_g_cm3_k", "_kgf_cm2_a", "_kgf_cm2_g",
    "_rpm",
)  # fmt: skip
_DIMENSIONLESS = frozenset(
    {
        "poisson", "polytropic_exponent", "bush_boundary", "journal_equivalent", "seal",
        "palmgren_base_coeff", "palmgren_base_poisson", "check_seal_palmgren_coeff",
        "walther_a", "walther_b", "revolutions", "samples", "grid_samples", "n_beta", "n_s",
    }
)  # fmt: skip
_MAY_BE_ZERO = frozenset(
    {"cavitation_pressure_pa", "seal_normal_n", "cm_offset_tau_m", "valid_min_c"}
)
_MAY_BE_NEGATIVE = frozenset({"cm_offset_n_m", "cm_offset_tau_m", "drho_dt_g_cm3_k"})

#: Fields ``src`` reads, so a missing one stops at load time with a clear message.
_REQUIRED: dict[str, tuple[str, ...]] = {
    "geometry": (
        "rotary.cylinder_id_mm", "rotary.rotor_od_mm", "rotary.eccentricity_mm",
        "rotary.cutout_diameter_mm", "rotary.cutout_offset_mm", "rotary.vane_width_mm",
        "rotary.vane_tip_distance_at_top_mm", "rotary.cylinder_height_mm",
        "rotary.vane_cylinder_fillet_mm", "rotary.vane_tip_fillet_mm",
        "ports.suction_seal_angle_deg", "ports.compression_start_angle_deg",
        "ports.discharge_port_span_deg", "ports.recompression_angle_deg",
        "mouth.flat_start_deg", "mouth.flat_end_deg", "mouth.flat_end_radius_mm",
        "mouth.outlet_tangent_deg", "mouth.inlet_sweep_deg", "mouth.outlet_sweep_deg",
        "mouth.lip_radius_mm", "mouth.blend_radius_mm",
        "swing_bush.outer_diameter_mm", "swing_bush.piece_thickness_mm",
        "swing_bush.fillet_radius_mm", "swing_bush.piece_shift_mm",
        "axial_bands.full_vane_depth_mm", "axial_bands.ledge_thickness_mm",
        "groove.mouth_half_angle_deg", "groove.channel_half_angle_deg",
        "journal.diameter_m", "journal.length_m", "journal.clearance_m",
        "axial.clearance_per_side_m",
    ),
    "parts": (
        "roller.material", "roller.cad_density", "roller.cad_mass_kg",
        "roller.cad_polar_inertia_kg_m2", "roller.cm_offset_n_m", "roller.cm_offset_tau_m",
        "bush_piece.material", "bush_piece.cad_density", "bush_piece.cad_mass_kg",
        "crank.cm_radius_m", "cylinder.material", "vane.material",
    ),
    "lubricant": (
        "oil", "temperature_c", "cavitation_pressure_pa", "pressure_viscosity_coeff_per_pa",
        "legacy_poe_vg68_80c_pa_s",
    ),
    "contact": (
        "asperity.roughness_m", "asperity.summit_radius_m", "asperity.summit_density_per_m2",
        "asperity.pressure_cap_pa", "pairs.bush_curved", "pairs.bush_flat", "pairs.seal",
        "friction.bush_boundary", "friction.journal_equivalent", "friction.seal",
        "seal.palmgren_base_coeff", "seal.palmgren_base_youngs_modulus_pa",
        "seal.palmgren_base_poisson", "gt7.hunt_crossley_chi_s_per_m", "gt7.seal_normal_n",
        "gt7.load_threshold_n", "gt7.winkler_length_m", "gt7.winkler_modulus_pa",
    ),
    "numerics": (
        "film9_production.revolutions", "film9_production.samples",
        "film9_production.grid_samples", "film9_production.n_beta", "film9_production.n_s",
        "gt7.n_beta", "gt7.n_s", "gt7.grid_samples",
        "clearance_study.n_beta", "clearance_study.n_s",
    ),
}  # fmt: skip


class InputError(RuntimeError):
    """The input folder is missing, malformed, or fails a check."""


class StaleInputError(RuntimeError):
    """A run or a result does not match the current inputs (``docs/INPUT_REGISTRY_SPEC.md`` 6)."""


class Table(Mapping[str, Any]):
    """Read-only view of one TOML table; keys also read as attributes (``t.clearance_m``)."""

    __slots__ = ("_data", "_where")

    def __init__(self, data: Mapping[str, Any], where: str) -> None:
        object.__setattr__(self, "_data", dict(data))
        object.__setattr__(self, "_where", where)

    def __getitem__(self, key: str) -> Any:
        try:
            value = self._data[key]
        except KeyError:
            raise InputError(f"{self._where} has no {key!r}") from None
        if isinstance(value, Mapping):
            return Table(value, f"{self._where}.{key}")
        return value

    def __getattr__(self, key: str) -> Any:
        if key.startswith("_"):
            raise AttributeError(key)
        return self[key]

    def __setattr__(self, key: str, value: Any) -> None:
        raise AttributeError("input tables are read-only")

    def __contains__(self, key: object) -> bool:
        return key in self._data

    def __iter__(self) -> Iterator[str]:
        return iter(self._data)

    def __len__(self) -> int:
        return len(self._data)

    def get(self, key: str, default: Any = None) -> Any:
        return self[key] if key in self._data else default

    def __repr__(self) -> str:
        return f"Table({self._where})"


@dataclass(frozen=True)
class Case:
    """One operating case from ``inputs/cases/<name>.toml``. Pressures resolve to absolute Pa."""

    name: str
    data: Table

    @property
    def label(self) -> str:
        return str(self.data.get("label", self.name))

    @property
    def status(self) -> str:
        return str(self.data["status"])

    def _port_key(self, port: str) -> str | None:
        spellings = (f"{port}_kgf_cm2_a", f"{port}_kgf_cm2_g", f"{port}_pa")
        keys = [k for k in spellings if k in self.data]
        if len(keys) > 1:
            raise InputError(f"cases/{self.name}.toml gives {port} pressure twice: {keys}")
        return keys[0] if keys else None

    def has(self, port: str) -> bool:
        return self._port_key(port) is not None

    def kgf_cm2_a(self, port: str) -> float:
        """Absolute pressure in kgf/cm^2A (gauge + 1 atm), as the rig records write it."""

        key = self._port_key(port)
        if key is None:
            raise InputError(f"cases/{self.name}.toml has no {port} pressure")
        value = float(self.data[key])
        if key.endswith("_kgf_cm2_a"):
            return value
        if key.endswith("_kgf_cm2_g"):
            return value + ATM_KGF_PER_CM2
        return value / KGF_PER_CM2_PA

    def pressure_pa(self, port: str) -> float:
        """Absolute pressure in Pa: A x 98066.5, (G + 1 atm) x 98066.5, or the Pa value."""

        key = self._port_key(port)
        if key is None:
            raise InputError(f"cases/{self.name}.toml has no {port} pressure")
        value = float(self.data[key])
        if key.endswith("_kgf_cm2_a"):
            return value * KGF_PER_CM2_PA
        if key.endswith("_kgf_cm2_g"):
            return (value + ATM_KGF_PER_CM2) * KGF_PER_CM2_PA
        return value

    @property
    def suction_pa(self) -> float:
        return self.pressure_pa("suction")

    @property
    def discharge_pa(self) -> float:
        return self.pressure_pa("discharge")

    @property
    def recess_pa(self) -> float:
        return self.pressure_pa("recess")

    @property
    def polytropic_exponent(self) -> float:
        return float(self.data["polytropic_exponent"])

    @property
    def speeds_rpm(self) -> tuple[int, ...]:
        return tuple(int(v) for v in self.data.get("speeds_rpm", ()))


@dataclass(frozen=True)
class Inputs:
    """Everything in ``inputs/``, checked, plus the derived values in :attr:`derived`."""

    root: Path
    version: str
    digest: str  # first 12 hex of the normalised-content sha256 (spec 4.2)
    full_digest: str
    #: Digest of what the physics default reads without a case being named: every
    #: case-independent file (materials, parts, geometry, lubricant, contact, numerics) and the
    #: resolved values of the default case. Folded into ``physics_fingerprint`` (spec stage 2);
    #: a run at another case records that case in its stamp instead.
    physics_digest: str
    default_case: str
    materials: Table
    parts: Table
    geometry: Table
    lubricant: Table
    contact: Table
    numerics: Table
    cases: Mapping[str, Case]
    derived: Mapping[str, Any]

    def case(self, name: str | None = None) -> Case:
        key = self.default_case if name is None else name
        try:
            return self.cases[key]
        except KeyError:
            raise InputError(f"no case {key!r} in {self.root / 'cases'}") from None

    def material(self, name: str) -> Table:
        return self.materials[name]

    def part_material(self, part: str) -> Table:
        return self.materials[self.parts[part].material]

    def lock_status(self) -> tuple[bool, str]:
        """(matches, message): does ``registry.lock`` hold this content digest?"""

        lock = self.root / LOCK_NAME
        if not lock.exists():
            return False, f"{lock} does not exist (python tools/check_inputs.py --lock)"
        data = json.loads(lock.read_text(encoding="utf-8"))
        if data.get("digest") != self.full_digest:
            return False, (
                f"inputs changed since the lock (lock {str(data.get('digest'))[:12]}, now "
                f"{self.digest}): bump registry.toml version, add a CHANGELOG.md entry, then "
                "python tools/check_inputs.py --lock"
            )
        if data.get("version") != self.version:
            return False, f"lock is for version {data.get('version')}, registry says {self.version}"
        return True, "ok"


# ------------------------------------------------------------------------------------------------
# folder, parsing, digest
# ------------------------------------------------------------------------------------------------


def find_root(start: Path | None = None) -> Path:
    """The ``inputs/`` folder: ``$MOCHI_INPUTS``, else walk up from this file (or ``start``)."""

    env = os.environ.get(ENV_VAR)
    if env:
        root = Path(env)
        if not (root / "registry.toml").is_file():
            raise InputError(f"${ENV_VAR}={env} has no registry.toml")
        return root.resolve()
    here = (start or Path(__file__)).resolve()
    for folder in (here, *here.parents):
        candidate = folder / "inputs" / "registry.toml"
        if candidate.is_file():
            return candidate.parent
    raise InputError(
        f"no inputs/registry.toml above {here}; set ${ENV_VAR} to the inputs folder"
    )


def _read(path: Path) -> dict[str, Any]:
    try:
        with path.open("rb") as fh:
            return tomllib.load(fh)
    except FileNotFoundError:
        raise InputError(f"missing input file {path}") from None
    except tomllib.TOMLDecodeError as exc:
        raise InputError(f"{path}: {exc}") from None


def _canonical(value: Any) -> Any:
    """Normalise for the digest: key order and int/float spelling do not count; comments are
    already gone (``tomllib`` drops them)."""

    if isinstance(value, Mapping):
        return {str(k): _canonical(v) for k, v in value.items()}
    if isinstance(value, list | tuple):
        return [_canonical(v) for v in value]
    if isinstance(value, bool) or value is None or isinstance(value, str):
        return value
    if isinstance(value, int | float):
        return float(value)
    return str(value)


#: TOML files that hold no model input and stay out of the content digest: the
#: ``--scan-scripts`` allow list is a review record, editing it must not need a version bump.
NOT_INPUTS = frozenset({"scan_allow.toml"})


def toml_files(root: Path) -> list[Path]:
    """Every input TOML file of the folder (``cases/`` included), in a fixed order."""

    found = [p for p in root.rglob("*.toml") if p.relative_to(root).as_posix() not in NOT_INPUTS]
    return sorted(found, key=lambda p: p.relative_to(root).as_posix())


def _digest_of(value: Any) -> str:
    text = json.dumps(_canonical(value), sort_keys=True, ensure_ascii=False, separators=(",", ":"))
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def content_digest(root: Path) -> tuple[str, dict[str, str]]:
    """sha256 of the normalised content of every TOML file, and one per file."""

    per_file: dict[str, str] = {}
    whole: dict[str, Any] = {}
    for path in toml_files(root):
        rel = path.relative_to(root).as_posix()
        canon = _canonical(_read(path))
        text = json.dumps(canon, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
        per_file[rel] = hashlib.sha256(text.encode("utf-8")).hexdigest()
        whole[rel] = canon
    text = json.dumps(whole, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
    return hashlib.sha256(text.encode("utf-8")).hexdigest(), per_file


# ------------------------------------------------------------------------------------------------
# checks
# ------------------------------------------------------------------------------------------------


def _walk_numbers(data: Mapping[str, Any], where: str) -> Iterator[tuple[str, str, float]]:
    for key, value in data.items():
        if isinstance(value, Mapping):
            yield from _walk_numbers(value, f"{where}.{key}")
        elif isinstance(value, list):
            for item in value:
                if isinstance(item, int | float) and not isinstance(item, bool):
                    yield where, key, float(item)
        elif isinstance(value, int | float) and not isinstance(value, bool):
            yield where, key, float(value)


def _check_numbers(data: Mapping[str, Any], where: str) -> None:
    for table, key, value in _walk_numbers(data, where):
        if not isfinite(value):
            raise InputError(f"{table}.{key} = {value} is not finite")
        if not (key.endswith(_UNIT_SUFFIXES) or key in _DIMENSIONLESS):
            raise InputError(
                f"{table}.{key}: a numeric key must end in its unit ({', '.join(_UNIT_SUFFIXES)}) "
                "or be a known dimensionless name"
            )
        if value < 0.0 and key not in _MAY_BE_NEGATIVE:
            raise InputError(f"{table}.{key} = {value} must not be negative")
        if value == 0.0 and key not in _MAY_BE_ZERO | _MAY_BE_NEGATIVE and not key.endswith(
            "_kgf_cm2_g"
        ):
            raise InputError(f"{table}.{key} = 0 must be positive")


def _require(data: Mapping[str, Any], paths: tuple[str, ...], where: str) -> None:
    for path in paths:
        node: Any = data
        for part in path.split("."):
            if not isinstance(node, Mapping) or part not in node:
                raise InputError(f"{where}: required field {path!r} is missing")
            node = node[part]


def _check(name: str, value: float, expected: float) -> None:
    if abs(value - expected) > CHECK_RTOL * abs(expected):
        raise InputError(
            f"check failed: {name} = {value:.6g} from the inputs, but check_* says {expected:.6g} "
            f"(rel. tol. {CHECK_RTOL:g}); an input was probably mistyped"
        )


# Same expressions, in the same order, as mochi.common.contact / journal / rigid_body / oil.
def _gt_e_prime(e1: float, nu1: float, e2: float, nu2: float) -> float:
    return 1.0 / ((1.0 - nu1**2) / e1 + (1.0 - nu2**2) / e2)


def walther_constants(nu40_cst: float, nu100_cst: float) -> tuple[float, float]:
    """A, B of the Walther equation through the 40 and 100 degC viscosities (ASTM D341)."""

    y1 = log10(log10(nu40_cst + 0.7))
    y2 = log10(log10(nu100_cst + 0.7))
    t40, t100 = log10(40.0 + 273.15), log10(100.0 + 273.15)
    b = (y1 - y2) / (t100 - t40)
    return y1 + b * t40, b


def _viscosity(oil: Table, t_c: float) -> tuple[float, float]:
    if "walther_a" in oil:
        a, b = float(oil.walther_a), float(oil.walther_b)
    else:
        a, b = walther_constants(float(oil.nu40_cst), float(oil.nu100_cst))
    t_k = t_c + 273.15
    nu = (10.0 ** (10.0 ** (a - b * log10(t_k))) - 0.7) * 1.0e-6
    rho = (float(oil.rho15_g_cm3) + float(oil.drho_dt_g_cm3_k) * (t_c - 15.0)) * 1000.0
    return nu * rho, rho


def _derive(
    materials: Table, parts: Table, lubricant: Table, contact: Table
) -> dict[str, Any]:
    out: dict[str, Any] = {}
    e_prime: dict[str, float] = {}
    for pair_name in contact.pairs:
        pair = contact.pairs[pair_name]
        for side in ("a", "b"):
            if pair[side] not in materials:
                raise InputError(
                    f"contact.pairs.{pair_name}.{side} = {pair[side]!r} is no material"
                )
        ma, mb = materials[pair.a], materials[pair.b]
        gt = _gt_e_prime(ma.youngs_modulus_pa, ma.poisson, mb.youngs_modulus_pa, mb.poisson)
        if pair.definition == "gt":
            value = gt
        elif pair.definition == "hertz":
            value = 2.0 * gt
        else:
            raise InputError(f"contact.pairs.{pair_name}.definition must be 'gt' or 'hertz'")
        if "check_e_prime_pa" in pair:
            _check(f"E' {pair_name}", value, pair.check_e_prime_pa)
        e_prime[pair_name] = value
    out["e_prime_pa"] = e_prime

    seal = contact.seal
    base_e_prime = seal.palmgren_base_youngs_modulus_pa / (1.0 - seal.palmgren_base_poisson**2)
    coeff = seal.palmgren_base_coeff * base_e_prime / e_prime["seal"]
    if "check_seal_palmgren_coeff" in seal:
        _check("seal Palmgren coefficient", coeff, seal.check_seal_palmgren_coeff)
    out["seal_palmgren_coeff"] = coeff

    masses: dict[str, float] = {}
    for part_name in parts:
        part = parts[part_name]
        material = part.get("material")
        if material is not None and material != "미정" and material not in materials:
            raise InputError(f"parts.{part_name}.material = {material!r} is no material")
        if "cad_mass_kg" not in part:
            continue
        if part.cad_density not in materials:
            raise InputError(f"parts.{part_name}.cad_density = {part.cad_density!r} is no material")
        ratio_num = materials[material].density_kg_m3
        ratio_den = materials[part.cad_density].density_kg_m3
        mass = part.cad_mass_kg * ratio_num / ratio_den
        if "check_mass_kg" in part:
            _check(f"{part_name} mass", mass, part.check_mass_kg)
        masses[f"{part_name}_mass_kg"] = mass
        if "cad_polar_inertia_kg_m2" in part:
            inertia = part.cad_polar_inertia_kg_m2 * ratio_num / ratio_den
            if "check_polar_inertia_kg_m2" in part:
                _check(f"{part_name} polar inertia", inertia, part.check_polar_inertia_kg_m2)
            masses[f"{part_name}_polar_inertia_kg_m2"] = inertia
    out["parts"] = masses

    if lubricant.oil not in lubricant.oils:
        raise InputError(f"lubricant.oil = {lubricant.oil!r} is not in [oils]")
    mu, rho = _viscosity(lubricant.oils[lubricant.oil], float(lubricant.temperature_c))
    if "check_viscosity_pa_s" in lubricant:
        _check("oil viscosity", mu, lubricant.check_viscosity_pa_s)
    if "check_density_kg_m3" in lubricant:
        _check("oil density", rho, lubricant.check_density_kg_m3)
    out["viscosity_pa_s"] = mu
    out["density_kg_m3"] = rho
    return out


# ------------------------------------------------------------------------------------------------
# loading
# ------------------------------------------------------------------------------------------------


def load(root: Path | None = None) -> Inputs:
    """Read and check the input folder (no cache; :func:`current` caches)."""

    root = find_root() if root is None else Path(root).resolve()
    registry = _read(root / "registry.toml")
    for key in ("version", "default_case", "files"):
        if key not in registry:
            raise InputError(f"{root / 'registry.toml'}: required field {key!r} is missing")

    sections: dict[str, Table] = {}
    for file_name in registry["files"]:
        stem = Path(file_name).stem
        data = _read(root / file_name)
        _check_numbers(data, file_name)
        _require(data, _REQUIRED.get(stem, ()), file_name)
        sections[stem] = Table(data, file_name)
    for stem in _REQUIRED:
        if stem not in sections:
            raise InputError(f"registry.toml files has no {stem}.toml")

    cases: dict[str, Case] = {}
    for path in sorted((root / "cases").glob("*.toml")):
        if path.stem.startswith("_"):
            continue  # the template
        data = _read(path)
        rel = f"cases/{path.name}"
        _check_numbers(data, rel)
        if data.get("status") not in ("active", "recorded", "retired"):
            raise InputError(f"{rel}: status must be active, recorded or retired")
        case = Case(path.stem, Table(data, rel))
        for port in ("suction", "discharge"):
            case.pressure_pa(port)  # present, and given once
        if case.has("recess"):
            case.pressure_pa("recess")
        cases[path.stem] = case
    if registry["default_case"] not in cases:
        raise InputError(f"registry.toml default_case {registry['default_case']!r} has no file")
    default = cases[registry["default_case"]]
    for key in ("polytropic_exponent", "frequency_hz"):
        if key not in default.data:
            raise InputError(f"default case cases/{default.name}.toml needs {key!r}")
    if not default.has("recess"):
        raise InputError(f"default case cases/{default.name}.toml needs a crank-side pressure")

    derived = _derive(sections["materials"], sections["parts"], sections["lubricant"],
                      sections["contact"])  # fmt: skip
    full, _ = content_digest(root)
    physics = {
        "files": {name: _read(root / name) for name in registry["files"]},
        "default_case": {
            "suction_pa": default.suction_pa,
            "discharge_pa": default.discharge_pa,
            "recess_pa": default.recess_pa,
            "polytropic_exponent": default.polytropic_exponent,
            "frequency_hz": float(default.data["frequency_hz"]),
        },
    }
    return Inputs(
        root=root,
        version=str(registry["version"]),
        digest=full[:12],
        full_digest=full,
        physics_digest=_digest_of(physics)[:12],
        default_case=str(registry["default_case"]),
        materials=sections["materials"],
        parts=sections["parts"],
        geometry=sections["geometry"],
        lubricant=sections["lubricant"],
        contact=sections["contact"],
        numerics=sections["numerics"],
        cases=cases,
        derived=derived,
    )


@lru_cache(maxsize=1)
def current() -> Inputs:
    """The inputs, read once per process."""

    return load()


# ------------------------------------------------------------------------------------------------
# declared runs, stamps and the preflight (spec 5, 6)
# ------------------------------------------------------------------------------------------------

#: ``enforce`` (default): a run whose inputs differ from the registry + its declared overrides
#: stops. ``record``: it runs and the stamp lists the differences (``tests/conftest.py`` sets
#: this for the tests written before the registry, which build ad-hoc test conditions).
PREFLIGHT_ENV = "MOCHI_PREFLIGHT"
#: Relative tolerance of the run-vs-registry comparison (spec 6.2: 1e-9).
COMPARE_RTOL = 1.0e-9


@dataclass(frozen=True)
class Resolved:
    """What a run declares: the case it runs and the overrides it means, with the reason.

    ``overrides`` keys are the dotted stamp keys (``contact.mu.bush_boundary``,
    ``case.recess_pa``, ``geometry.bush.piece_outer_radius_m`` ...). ``inferred`` marks a case
    the preflight picked because the run's case pressures equal it exactly.
    """

    case: str
    overrides: Mapping[str, float]
    reason: str = ""
    inferred: bool = False


def resolve(
    case: str | None = None, overrides: Mapping[str, float] | None = None, reason: str = ""
) -> Resolved:
    """Declare a run: ``case`` (default: the registry default) plus deliberate overrides."""

    name = current().case(case).name
    values = {str(k): float(v) for k, v in (overrides or {}).items()}
    if values and not reason.strip():
        raise InputError(f"overrides {sorted(values)} need a reason (resolve(..., reason=...))")
    return Resolved(name, values, reason)


def preflight_mode() -> str:
    mode = os.environ.get(PREFLIGHT_ENV, "enforce")
    if mode not in ("enforce", "record"):
        raise InputError(f"${PREFLIGHT_ENV} must be 'enforce' or 'record', not {mode!r}")
    return mode


def _same(a: float, b: float) -> bool:
    if a != a and b != b:  # both NaN ("not used")
        return True
    return abs(a - b) <= COMPARE_RTOL * max(abs(a), abs(b))


def differences(
    used: Mapping[str, float], expected: Mapping[str, float]
) -> list[tuple[str, float | None, float | None]]:
    """``(key, used, expected)`` for every key that differs or is on one side only."""

    out = []
    for key in sorted(set(used) | set(expected)):
        a, b = used.get(key), expected.get(key)
        if a is None or b is None or not _same(float(a), float(b)):
            out.append((key, a, b))
    return out


def _changelog_sections(root: Path) -> list[tuple[str, str]]:
    log = root / "CHANGELOG.md"
    if not log.is_file():
        return []
    sections: list[tuple[str, str]] = []
    for line in log.read_text(encoding="utf-8").splitlines():
        if line.startswith("## ") or line.startswith("### "):
            sections.append((line.lstrip("#").strip(), ""))
        elif sections:
            sections[-1] = (sections[-1][0], sections[-1][1] + line + "\n")
    return sections


def changed_in(key: str, root: Path | None = None) -> str:
    """The newest CHANGELOG entry that names the key's leaf (``viscosity_pa_s`` ...), or ``-``."""

    leaf = key.rsplit(".", 1)[-1]
    for title, body in _changelog_sections(root or current().root):
        if key in body or leaf in body:
            return title.split(" ")[0] if title[:4].isdigit() else title
    return "-"


def _fmt(key: str, value: float | None) -> str:
    if value is None:
        return "(없음)"
    if value != value:
        return "사용 안 함"
    if key.endswith("_pa") and abs(value) >= 1.0e8:
        return f"{value / 1e9:.4g} GPa"
    if key.endswith("_pa") and abs(value) >= 1.0e5:
        return f"{value / 1e6:.6g} MPa"
    return f"{value:.6g}"


def stale_message(
    diffs: list[tuple[str, float | None, float | None]], *, source: str, what: str = "이 실행"
) -> str:
    """The spec 6.4 message (Korean)."""

    cur = current()
    lines = [
        f"[입력 점검] 멈춤: 최신 입력과 다른 값 {len(diffs)}개 (inputs {cur.version})",
        f"  {'항목':<40s} {what + '/결과':<16s} {'최신 입력':<16s} 바뀐 버전",
    ]
    for key, a, b in diffs:
        lines.append(f"  {key:<42s} {_fmt(key, a):<18s} {_fmt(key, b):<18s} {changed_in(key)}")
    lines.append(f"  출처: {source}")
    lines.append(
        "  일부러 옛 값으로 돌리려면 --allow-stale 을 붙이세요. "
        "결과에 stale_allowed = true 로 기록됩니다."
    )
    return "\n".join(lines)


def verify_run(
    used: Mapping[str, float],
    expected: Mapping[str, float],
    *,
    declared: Resolved,
    allow_stale: bool = False,
    label: str = "",
    model: str = "",
    recorded: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Check a run before it starts and return its ``inputs`` stamp (spec 5, 6.2).

    ``used`` is built from the values the run will actually use, ``expected`` from the
    registry for ``declared.case``; ``declared.overrides`` replace expected values (their keys
    must exist). Stops (:class:`StaleInputError`) if the input folder does not match its lock or
    any value differs by more than :data:`COMPARE_RTOL`, unless ``allow_stale`` or the
    preflight mode is ``record`` -- then the stamp carries the differences.
    """

    cur = current()
    unknown = sorted(set(declared.overrides) - set(expected))
    if unknown:
        raise InputError(f"override keys {unknown} are not inputs of {model or label}")
    target = {**expected, **declared.overrides}
    diffs = differences(used, target)
    lock_ok, lock_message = cur.lock_status()
    stamp: dict[str, Any] = {
        "version": cur.version,
        "digest": cur.digest,
        "model": model,
        "case": declared.case,
        "case_inferred": declared.inferred,
        "overrides": dict(declared.overrides),
        "override_reason": declared.reason,
        "stale_allowed": False,
        "resolved": {k: float(v) for k, v in sorted(used.items())},
        "recorded": dict(recorded or {}),
    }
    if not diffs and lock_ok:
        return stamp
    stamp["undeclared"] = {k: [a, b] for k, a, b in diffs}
    if not lock_ok:
        stamp["lock"] = lock_message
    if allow_stale:
        stamp["stale_allowed"] = True
        return stamp
    if preflight_mode() == "record":
        stamp["preflight"] = "record"
        return stamp
    if not lock_ok:
        raise StaleInputError(f"[입력 점검] 멈춤: {lock_message}")
    raise StaleInputError(stale_message(diffs, source=f"{label} (선언되지 않은 덮어쓰기)"))


def verify_results(paths: list[Path], *, allow_stale: bool = False) -> list[dict[str, Any]]:
    """Check results before a script reads them (spec 6.1); see :mod:`mochi.common.preflight`."""

    from mochi.common import preflight  # the model-side expected values live there

    return preflight.verify_results(paths, allow_stale=allow_stale)


def add_cli_args(parser: Any) -> None:
    """The common command-line arguments: ``--case`` and ``--allow-stale``."""

    parser.add_argument("--case", default=None, help="inputs/cases/<name> (default: registry)")
    parser.add_argument(
        "--allow-stale",
        action="store_true",
        help="continue with values that differ from the latest inputs (recorded in the result)",
    )
