"""Scan ``scripts/*.py`` for inputs and kinematics that bypass the registry.

``docs/INPUT_REGISTRY_SPEC.md`` §6.6, conditions (a)–(f):

(a) a numeric literal equal (rel. 1e-6) to a registry value in SI, mm or µm (case pressures also
    in kgf/cm²A and kgf/cm²G); values exactly 0 or ±1 are not matched.
(b) a default constructor whose defaults are not the R22 inputs: ``AsperityParams()``,
    ``RotaryGeometry()`` (not ``.default()``), ``SwingBush()``, ``Bush6Config()`` with no arguments.
(c) a forbidden import: ``mochi_legacy``, ``archive.*``, a module that lives in
    ``archive/scripts/``, or ``sys.path`` code that adds ``field_kit/lib`` or an ``archive`` folder.
(d) a re-derivation of the frame or kinematics (§6.6.1 patterns), matched on the AST structure,
    independent of variable names. Report-only (never a ``--strict`` failure) until
    ``mochi.common.frames`` exists.
(e) a ``scripts/*.py`` that ``scripts/INDEX.md`` does not list.
(f) a ``mochi.<x>`` import whose ``<x>`` is not a package or module under ``src/mochi/`` (the
    paths from before the 2026-11-27 split), or a ``mochi.*`` path that does not exist.

Intentional hits are allowed in ``inputs/scan_allow.toml`` (``[[allow]]``: ``file``,
``condition``, optional ``line_pattern`` / ``pattern`` / ``frame``, required ``reason``).

    PYTHONPATH=src python tools/scan_scripts.py            # report
    PYTHONPATH=src python tools/scan_scripts.py --strict   # exit 1 on a non-allowed (a)(b)(c)(e)(f)
"""

from __future__ import annotations

import argparse
import ast
import bisect
import importlib.util
import math
import re
import sys
import tomllib
from collections import Counter
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

CONDITIONS = ("a", "b", "c", "d", "e", "f")
CONDITION_TITLES = {
    "a": "입력값 숫자",
    "b": "기본값 생성자",
    "c": "금지 import",
    "d": "좌표·기구학 재정의",
    "e": "INDEX.md 에 없는 스크립트",
    "f": "낡은 모듈 경로",
}
D_PATTERNS = (
    "pin", "groove", "n_hat", "arc_center", "approach", "tilt", "curved_gap", "flat_gap",
    "slider_crank", "film_force",
)  # fmt: skip
FRAMES_MODULE = "mochi.common.frames"
REL_TOL = 1.0e-6

#: (b): constructors whose no-argument defaults are not the R22 inputs (or that have a
#: ``.default()`` classmethod that should be used instead).
DEFAULT_CONSTRUCTORS = ("AsperityParams", "RotaryGeometry", "SwingBush", "Bush6Config")

#: (a): literals passed to these keywords are figure cosmetics, not inputs (``figsize=(4.5, 3)``).
COSMETIC_KEYWORDS = frozenset(
    {
        "figsize", "fontsize", "size", "lw", "linewidth", "linewidths", "ms", "markersize", "mew",
        "markeredgewidth", "alpha", "dpi", "pad", "labelpad", "zorder", "s", "fontweight",
        "borderpad", "handlelength", "ncol", "framealpha", "capsize", "elinewidth", "headwidth",
        "headlength", "shrink", "wspace", "hspace", "duration", "fps", "quality", "loop",
    }
)  # fmt: skip

#: (a): literals inside these calls are axis limits, ticks and label positions.
PLOT_CALLS = frozenset(
    {
        "set_xlim", "set_ylim", "set_xticks", "set_yticks", "xlim", "ylim", "xticks", "yticks",
        "text", "annotate", "subplots_adjust", "figure", "subplots", "legend", "colorbar",
        "tight_layout", "savefig", "set_size_inches", "add_axes", "GridSpec", "inset_axes",
        "range", "arange", "linspace", "enumerate",
    }
)  # fmt: skip
#: (a): rcParams-style dict entries ``{"font.size": 13}``.
_COSMETIC_DICT_KEY = re.compile(r"size|width|dpi|pad|alpha|zorder", re.IGNORECASE)

_TRIG = frozenset({"sin", "cos"})
_INTEGRALS = frozenset({"trapezoid", "trapz", "simpson", "simps", "sum", "nansum", "dot"})


@dataclass
class Finding:
    """One hit of condition (a)–(f)."""

    file: str  # path relative to the repository root, posix
    line: int
    condition: str  # "a".."f"
    pattern: str  # (d) pattern name, (a) registry key and unit, ...
    text: str  # the source line, stripped
    allowed: bool = False
    allow_reason: str = ""
    value: float | None = None  # (a): the literal


def is_common_value(value: float) -> bool:
    """One significant digit (0.5, 4.0, 10, 0.01, 300) or 1.5, between 0.01 and 1000: matches a
    registry value by coincidence as often as not. Still a finding; the report only counts them.
    (4.0e6 or 2e-5 are not common: at that size the literal is an SI input.)"""

    x = abs(value)
    if not 0.01 <= x <= 1000.0:
        return False
    exponent = math.floor(math.log10(x))
    mantissa = x / 10.0**exponent
    return abs(mantissa - round(mantissa)) < 1e-9 or abs(mantissa - 1.5) < 1e-9


@dataclass(frozen=True)
class RegValue:
    value: float
    label: str  # "geometry.rotary.eccentricity_mm [mm]"


@dataclass
class AllowRule:
    file: str
    condition: str
    reason: str
    line_pattern: re.Pattern[str] | None = None
    pattern: re.Pattern[str] | None = None
    frame: str | None = None


# ------------------------------------------------------------------------------------------------
# registry values for (a)
# ------------------------------------------------------------------------------------------------


def _leaves(data: Any, where: str) -> Iterator[tuple[str, str, float]]:
    for key in data:
        value = data[key]
        if hasattr(value, "keys"):
            yield from _leaves(value, f"{where}.{key}")
        elif isinstance(value, list):
            for item in value:
                if isinstance(item, int | float) and not isinstance(item, bool):
                    yield where, key, float(item)
        elif isinstance(value, int | float) and not isinstance(value, bool):
            yield where, key, float(value)


def _unit_forms(key: str, value: float) -> list[tuple[float, str]]:
    """The spellings a script may use for one registry value: SI, mm, µm (lengths), g, g/cm³."""

    radius = "diameter" in key or key.endswith(("_id_mm", "_od_mm"))
    if key.endswith("_mm"):
        forms = [(value, "mm"), (value * 1e-3, "m"), (value * 1e3, "µm")]
        if radius:
            half = 0.5 * value
            forms += [(half, "반경 mm"), (half * 1e-3, "반경 m"), (half * 1e3, "반경 µm")]
        return forms
    if key.endswith("_m"):
        forms = [(value, "m"), (value * 1e3, "mm"), (value * 1e6, "µm")]
        if radius:
            half = 0.5 * value
            forms += [(half, "반경 m"), (half * 1e3, "반경 mm"), (half * 1e6, "반경 µm")]
        return forms
    if key.endswith("_kg"):
        return [(value, "kg"), (value * 1e3, "g")]
    if key.endswith("_kg_m3"):
        return [(value, "kg/m³"), (value * 1e-3, "g/cm³")]
    return [(value, "SI")]


def registry_values(reg: Any) -> list[RegValue]:
    """Every registry value (materials, parts, geometry, lubricant, contact, case pressures,
    derived values) in the unit forms of :func:`_unit_forms`, sorted. Values 0 and ±1 are left
    out; numerics (grid sizes, revolutions) and case speeds/frequencies are not inputs a script
    should be caught re-typing, and would match every ``180``/``3600``."""

    from mochi.common import inputs

    out: list[RegValue] = []

    def add(value: float, label: str) -> None:
        if value == 0.0 or abs(value) == 1.0:
            return
        out.append(RegValue(abs(value), label))

    for name in ("materials", "parts", "geometry", "lubricant", "contact"):
        for where, key, value in _leaves(getattr(reg, name), name):
            if value == 0.0 or abs(value) == 1.0:
                continue  # 1.0 mm would come back as 1000 µm and 0.001 m
            for form, unit in _unit_forms(key, value):
                add(form, f"{where}.{key} [{unit}]")

    geometry = reg.geometry
    # curved clearance c_c = groove radius - piece outer radius (28.5 µm)
    c_c_mm = 0.5 * (geometry.rotary.cutout_diameter_mm - geometry.swing_bush.outer_diameter_mm)
    for form, unit in ((c_c_mm, "mm"), (c_c_mm * 1e-3, "m"), (c_c_mm * 1e3, "µm")):
        add(form, f"c_c = (홈 지름 − 부시 지름)/2 [{unit}]")
    # bush height = cylinder height - both axial clearances (20.983 mm)
    h_b_mm = geometry.rotary.cylinder_height_mm - 2e3 * geometry.axial.clearance_per_side_m
    for form, unit in ((h_b_mm, "mm"), (h_b_mm * 1e-3, "m")):
        add(form, f"부시 높이 = 실린더 높이 − 2 × 축 간극 [{unit}]")
    sigma = reg.contact.asperity.roughness_m
    for form, unit in ((4 * sigma, "m"), (4e6 * sigma, "µm")):
        add(form, f"4σ (contact.asperity.roughness_m × 4) [{unit}]")

    derived = reg.derived
    for pair, value in derived["e_prime_pa"].items():
        add(value, f"derived.e_prime_pa.{pair} [Pa]")
    add(derived["seal_palmgren_coeff"], "derived.seal_palmgren_coeff")
    for key, value in derived["parts"].items():
        for form, unit in _unit_forms(key, value):
            add(form, f"derived.parts.{key} [{unit}]")
    add(derived["viscosity_pa_s"], "derived.viscosity_pa_s [Pa s]")
    add(derived["density_kg_m3"], "derived.density_kg_m3 [kg/m³]")

    # the legacy values the spec names (also in the TOML files; listed so they never drop out)
    add(0.010, "legacy 점도 POE VG68 80 °C [Pa s]")
    add(115.0e9, "legacy E′ 강–강 [Pa]")

    for name, case in reg.cases.items():
        for port in inputs.PORTS:
            if not case.has(port):
                continue
            pa = case.pressure_pa(port)
            a = case.kgf_cm2_a(port)
            add(pa, f"cases/{name}.{port} [Pa]")
            add(pa * 1e-6, f"cases/{name}.{port} [MPa]")
            add(a, f"cases/{name}.{port} [kgf/cm²A]")
            add(a - inputs.ATM_KGF_PER_CM2, f"cases/{name}.{port} [kgf/cm²G]")
        if "polytropic_exponent" in case.data:
            add(case.polytropic_exponent, f"cases/{name}.polytropic_exponent")

    out.sort(key=lambda r: r.value)
    return out


class _ValueIndex:
    def __init__(self, values: list[RegValue]) -> None:
        self.values = values
        self.keys = [v.value for v in values]

    def match(self, literal: float) -> list[RegValue]:
        x = abs(literal)
        if x == 0.0 or x == 1.0:
            return []
        lo = bisect.bisect_left(self.keys, x * (1.0 - REL_TOL))
        hi = bisect.bisect_right(self.keys, x * (1.0 + REL_TOL))
        return self.values[lo:hi]


# ------------------------------------------------------------------------------------------------
# AST helpers
# ------------------------------------------------------------------------------------------------


def _link_parents(tree: ast.AST) -> None:
    for node in ast.walk(tree):
        for child in ast.iter_child_nodes(node):
            child._scan_parent = node  # type: ignore[attr-defined]


def _parent(node: ast.AST) -> ast.AST | None:
    return getattr(node, "_scan_parent", None)


def _dump(node: ast.AST) -> str:
    return ast.dump(node, annotate_fields=False, include_attributes=False)


def _call_name(node: ast.AST) -> str | None:
    if not isinstance(node, ast.Call):
        return None
    func = node.func
    if isinstance(func, ast.Name):
        return func.id
    if isinstance(func, ast.Attribute):
        return func.attr
    return None


def _trig(node: ast.AST) -> tuple[str, str] | None:
    """('sin' | 'cos', dump of the argument) for ``sin(x)``, ``np.cos(x)``, ``math.sin(x)``."""

    name = _call_name(node)
    if name in _TRIG and isinstance(node, ast.Call) and len(node.args) == 1:
        return name, _dump(node.args[0])
    return None


def _is_pi(node: ast.AST) -> bool:
    return (isinstance(node, ast.Name) and node.id == "pi") or (
        isinstance(node, ast.Attribute) and node.attr == "pi"
    )


def _is_number(node: ast.AST, value: float | None = None) -> bool:
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub | ast.UAdd):
        inner = node.operand
        if isinstance(inner, ast.Constant) and isinstance(inner.value, int | float):
            sign = -1.0 if isinstance(node.op, ast.USub) else 1.0
            return value is None or sign * float(inner.value) == value
        return False
    if isinstance(node, ast.Constant) and isinstance(node.value, int | float):
        if isinstance(node.value, bool):
            return False
        return value is None or float(node.value) == value
    return False


def _strip_sign(node: ast.AST) -> ast.AST:
    while isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub | ast.UAdd):
        node = node.operand
    return node


def _mult_factors(node: ast.AST) -> list[ast.AST]:
    node = _strip_sign(node)
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mult):
        return _mult_factors(node.left) + _mult_factors(node.right)
    return [node]


def _add_terms(node: ast.AST, sign: int = 1) -> list[tuple[int, ast.AST]]:
    """Flatten an Add/Sub chain into (sign, term)."""

    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add | ast.Sub):
        right_sign = sign if isinstance(node.op, ast.Add) else -sign
        return _add_terms(node.left, sign) + _add_terms(node.right, right_sign)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return _add_terms(node.operand, -sign)
    return [(sign, node)]


TrigTerm = tuple[str, str, str]  # (sin|cos, multiplier key, argument dump)


def _trig_term(term: ast.AST) -> TrigTerm | None:
    """``X * sin(T)`` -> ('sin', key(X), dump(T)); a bare ``sin(T)`` has the key ''."""

    factors = _mult_factors(term)
    trig = [(i, t) for i, f in enumerate(factors) if (t := _trig(f)) is not None]
    if len(trig) != 1:
        return None
    index, (func, arg) = trig[0]
    rest = sorted(_dump(f) for i, f in enumerate(factors) if i != index)
    return func, "*".join(rest), arg


def _trig_terms(expr: ast.AST) -> list[tuple[int, TrigTerm]]:
    out = []
    for sign, term in _add_terms(expr):
        tt = _trig_term(term)
        if tt is not None:
            out.append((sign, tt))
    return out


def _non_constant(node: ast.AST) -> bool:
    return not _is_number(node)


def _unwrap_array(node: ast.AST) -> ast.AST:
    """``np.array([a, b])`` / ``np.asarray((a, b))`` -> the list/tuple inside."""

    if (
        _call_name(node) in ("array", "asarray")
        and isinstance(node, ast.Call)
        and node.args
        and isinstance(node.args[0], ast.List | ast.Tuple)
    ):
        return node.args[0]
    return node


def _bare_trig_pair(seq: ast.AST) -> tuple[str, str] | None:
    """For a 2-element ``[f(T), g(T)]`` of bare trig calls: ('sincos' | 'cossin', dump(T))."""

    if not isinstance(seq, ast.List | ast.Tuple) or len(seq.elts) != 2:
        return None
    a, b = (_trig(e) for e in seq.elts)
    if a is None or b is None or a[1] != b[1]:
        return None
    if (a[0], b[0]) == ("sin", "cos"):
        return "sincos", a[1]
    if (a[0], b[0]) == ("cos", "sin"):
        return "cossin", a[1]
    return None


def _contains_name(node: ast.AST, name: str) -> bool:
    return any(isinstance(n, ast.Name) and n.id == name for n in ast.walk(node))


# ------------------------------------------------------------------------------------------------
# (d) kinematics patterns
# ------------------------------------------------------------------------------------------------


def _side_names(tree: ast.AST) -> set[str]:
    """Names that hold the piece side ±1, found from structure (not from the name):
    loop targets over literal (±1) sequences, ``s = 1.0 if ... else -1.0``, and the compared name
    of a ``(0 if s > 0 else pi)`` arc-centre switch."""

    names: set[str] = set()

    def unit_sign_positions(seq: ast.AST) -> list[int]:
        if not isinstance(seq, ast.Tuple | ast.List) or len(seq.elts) < 2:
            return []
        rows = seq.elts
        if all(_is_number(r) for r in rows):
            vals = {
                float(r.value) if isinstance(r, ast.Constant) else -float(r.operand.value)  # type: ignore[attr-defined]
                for r in rows
            }
            return [-1] if vals <= {1.0, -1.0} and len(vals) == 2 else []
        if not all(isinstance(r, ast.Tuple | ast.List) for r in rows):
            return []
        width = min(len(r.elts) for r in rows)  # type: ignore[attr-defined]
        found = []
        for k in range(width):
            items = [r.elts[k] for r in rows]  # type: ignore[attr-defined]
            if not all(_is_number(i) for i in items):
                continue
            vals = {float(ast.literal_eval(i)) for i in items}
            if vals <= {1.0, -1.0} and len(vals) == 2:
                found.append(k)
        return found

    def bind(target: ast.AST, positions: list[int]) -> None:
        if positions == [-1]:
            if isinstance(target, ast.Name):
                names.add(target.id)
            return
        if isinstance(target, ast.Tuple | ast.List):
            for k in positions:
                if k < len(target.elts) and isinstance(target.elts[k], ast.Name):
                    names.add(target.elts[k].id)  # type: ignore[attr-defined]

    for node in ast.walk(tree):
        if isinstance(node, ast.For | ast.comprehension):
            it, target = node.iter, node.target
            if _call_name(it) == "enumerate" and isinstance(it, ast.Call) and it.args:
                if isinstance(target, ast.Tuple) and len(target.elts) == 2:
                    bind(target.elts[1], unit_sign_positions(it.args[0]))
            elif _call_name(it) == "zip" and isinstance(it, ast.Call):
                if isinstance(target, ast.Tuple) and len(target.elts) == len(it.args):
                    for arg, tgt in zip(it.args, target.elts, strict=True):
                        bind(tgt, unit_sign_positions(arg))
            else:
                bind(target, unit_sign_positions(it))
        elif isinstance(node, ast.Assign) and len(node.targets) == 1:
            value, target = node.value, node.targets[0]
            if isinstance(value, ast.IfExp) and isinstance(target, ast.Name):
                pair = (value.body, value.orelse)
                if (_is_number(pair[0], 1.0) and _is_number(pair[1], -1.0)) or (
                    _is_number(pair[0], -1.0) and _is_number(pair[1], 1.0)
                ):
                    names.add(target.id)
        elif isinstance(node, ast.IfExp) and _is_arc_switch(node):
            test = node.test
            if isinstance(test, ast.Compare) and isinstance(test.left, ast.Name):
                names.add(test.left.id)
    return names


def _is_arc_switch(node: ast.IfExp) -> bool:
    """``(0 if <compare> else pi)`` or ``(pi if <compare> else 0)``."""

    if not isinstance(node.test, ast.Compare):
        return False
    return (_is_number(node.body, 0.0) and _is_pi(node.orelse)) or (
        _is_pi(node.body) and _is_number(node.orelse, 0.0)
    )


def _plain(node: ast.AST) -> bool:
    """A name, attribute or subscript (``e``, ``model.lever``, ``c["throw"]``, ``y[0, j]``)."""

    return isinstance(_strip_sign(node), ast.Name | ast.Attribute | ast.Subscript)


_SWEEP_CALLS = frozenset({"linspace", "arange", "range", "geomspace"})


_SCOPES = (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda, ast.Module)


def _scope(node: ast.AST) -> ast.AST | None:
    here = _parent(node)
    while here is not None and not isinstance(here, _SCOPES):
        here = _parent(here)
    return here


def _sweep_names(tree: ast.AST) -> set[tuple[int, str]]:
    """(scope id, name) of names bound to an angle sweep in that function: loop targets over (or
    names assigned from) an expression that calls ``linspace`` / ``arange`` / ``range``."""

    def sweeps(node: ast.AST) -> bool:
        return any(_call_name(n) in _SWEEP_CALLS for n in ast.walk(node))

    names: set[tuple[int, str]] = set()
    for node in ast.walk(tree):
        targets: list[ast.AST] = []
        if isinstance(node, ast.For | ast.comprehension) and sweeps(node.iter):
            targets = [node.target]
        elif isinstance(node, ast.Assign) and sweeps(node.value):
            targets = list(node.targets)
        for target in targets:
            scope = id(_scope(target))
            names.update((scope, n.id) for n in ast.walk(target) if isinstance(n, ast.Name))
    return names


def _is_side(node: ast.AST, sides: set[str]) -> bool:
    node = _strip_sign(node)
    return isinstance(node, ast.Name) and node.id in sides


class _DScanner:
    def __init__(self, tree: ast.Module) -> None:
        self.tree = tree
        self.sides = _side_names(tree)
        self.sweeps = _sweep_names(tree)
        self.approach_names, self.tilt_names = self._gap_names()
        self.hits: set[tuple[int, str]] = set()

    def hit(self, node: ast.AST, pattern: str) -> None:
        self.hits.add((getattr(node, "lineno", 0), pattern))

    def run(self) -> set[tuple[int, str]]:
        flat_nodes: set[int] = set()
        for node in ast.walk(self.tree):
            if isinstance(node, ast.Tuple | ast.List):
                self._sequence(node, list(node.elts))
                self._vector(node)
            elif isinstance(node, ast.IfExp) and _is_arc_switch(node):
                self.hit(node, "arc_center")
            elif isinstance(node, ast.BinOp):
                if self._flat_gap(node):
                    flat_nodes.update(id(n) for n in ast.walk(node))
                    self.hit(node, "flat_gap")
                self._curved_gap(node)
                self._slider_crank(node)
                self._tilt(node)
        for node in ast.walk(self.tree):
            if isinstance(node, ast.BinOp) and id(node) not in flat_nodes:
                self._approach(node)
        for body in self._bodies():
            self._statement_pairs(body)
        for scope in [self.tree, *self._functions()]:
            self._n_hat(scope)
            self._film_force(scope)
        return self.hits

    # -- containers --------------------------------------------------------------------------
    def _bodies(self) -> Iterator[list[ast.stmt]]:
        for node in ast.walk(self.tree):
            for name in ("body", "orelse", "finalbody"):
                body = getattr(node, name, None)
                if isinstance(body, list) and body and isinstance(body[0], ast.stmt):
                    yield body

    def _functions(self) -> Iterator[ast.AST]:
        for node in ast.walk(self.tree):
            if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef | ast.Lambda):
                yield node

    # -- pin / groove ------------------------------------------------------------------------
    def _kin_terms(self, expr: ast.AST, *, attitude: bool) -> list[TrigTerm] | None:
        """Trig terms ``X sin T`` of an Add chain whose multiplier is plain values (names,
        attributes, subscripts) and whose angle is plain. ``attitude``: the angle must also not be
        a sweep (``for a in np.linspace(...)``), which is a drawn circle, not the rotor attitude.
        None when the element rotates a point (sin and cos of one angle in one element)."""

        out: list[TrigTerm] = []
        seen: dict[str, set[str]] = {}
        for _, term in _add_terms(expr):
            factors = _mult_factors(term)
            trig = [(k, t, f) for k, f in enumerate(factors) if (t := _trig(f)) is not None]
            if len(trig) != 1:
                continue
            k, (func, arg), call = trig[0]
            seen.setdefault(arg, set()).add(func)
            rest = [f for n, f in enumerate(factors) if n != k]
            if not rest or not all(_plain(f) for f in rest):
                continue
            angle = call.args[0]  # type: ignore[attr-defined]
            if not self._angle_ok(angle, attitude=attitude):
                continue
            out.append((func, "*".join(sorted(_dump(f) for f in rest)), arg))
        if any(len(funcs) == 2 for funcs in seen.values()):
            return None
        return out

    def _angle_ok(self, angle: ast.AST, *, attitude: bool) -> bool:
        if _call_name(angle) in ("radians", "deg2rad") and isinstance(angle, ast.Call):
            if attitude or len(angle.args) != 1:
                return False
            angle = angle.args[0]
        if not _plain(angle):
            return False
        return not (
            attitude
            and isinstance(angle, ast.Name)
            and (id(_scope(angle)), angle.id) in self.sweeps
        )

    def _pin_groove(self, elements: list[ast.AST], at: list[ast.AST]) -> None:
        """Element i holds ``X sin T`` and a later element j ``X cos T`` -> pin; element i holds
        ``L cos P`` and j ``L sin P``, each added to a base -> groove."""

        pins = [self._kin_terms(e, attitude=False) for e in elements]
        grooves = [self._kin_terms(e, attitude=True) for e in elements]
        sizes = [len(_add_terms(e)) for e in elements]
        for i in range(len(elements)):
            for j in range(i + 1, len(elements)):
                first, second = pins[i], pins[j]
                if first is not None and second is not None:
                    if any(f == "sin" and ("cos", key, arg) in second for f, key, arg in first):
                        self.hit(at[i], "pin")
                first, second = grooves[i], grooves[j]
                if first is None or second is None or sizes[i] < 2 or sizes[j] < 2:
                    continue
                if any(f == "cos" and ("sin", key, arg) in second for f, key, arg in first):
                    self.hit(at[i], "groove")

    def _sequence(self, node: ast.Tuple | ast.List, elements: list[ast.AST]) -> None:
        if len(elements) >= 2:
            self._pin_groove(elements, elements)

    def _statement_pairs(self, body: list[ast.stmt]) -> None:
        values: list[ast.AST | None] = []
        for stmt in body:
            if isinstance(stmt, ast.Assign | ast.AnnAssign | ast.AugAssign) and stmt.value:
                values.append(stmt.value)
            else:
                values.append(None)
        for k in range(len(body) - 1):
            a, b = values[k], values[k + 1]
            if a is None or b is None:
                continue
            if isinstance(a, ast.Tuple | ast.List) or isinstance(b, ast.Tuple | ast.List):
                continue
            self._pin_groove([a, b], [body[k], body[k + 1]])

    def _unit_pair(self, seq: ast.AST, *, attitude: bool) -> str | None:
        """'sincos' / 'cossin' for a bare ``[sin T, cos T]`` / ``[cos P, sin P]`` with a plain
        angle."""

        pair = _bare_trig_pair(seq)
        if pair is None or not isinstance(seq, ast.List | ast.Tuple):
            return None
        angle = seq.elts[0].args[0]  # type: ignore[attr-defined]
        return pair[0] if self._angle_ok(angle, attitude=attitude) else None

    def _vector(self, seq: ast.Tuple | ast.List) -> None:
        """``e * [sin T, cos T]`` -> pin; ``base + L * [cos P, sin P]`` -> groove (``e``, ``L``
        plain values)."""

        holder: ast.AST = seq
        parent = _parent(seq)
        if isinstance(parent, ast.Call) and _unwrap_array(parent) is seq:
            holder, parent = parent, _parent(parent)
        if not (isinstance(parent, ast.BinOp) and isinstance(parent.op, ast.Mult)):
            return
        top: ast.AST = parent
        while isinstance(up := _parent(top), ast.BinOp) and isinstance(up.op, ast.Mult):
            top = up
        others = [f for f in _mult_factors(top) if f is not holder]
        if not others or not all(_plain(f) for f in others):
            return
        if self._unit_pair(seq, attitude=False) == "sincos":
            self.hit(seq, "pin")
            return
        grand = _parent(top)
        if (
            self._unit_pair(seq, attitude=True) == "cossin"
            and isinstance(grand, ast.BinOp)
            and isinstance(grand.op, ast.Add)
        ):
            self.hit(seq, "groove")

    def _n_hat(self, scope: ast.AST) -> None:
        """``n = [cos P, sin P]`` later used as ``point + L * n`` -> n_hat + groove."""

        units: dict[str, ast.AST] = {}
        for node in ast.walk(scope):
            if (
                isinstance(node, ast.Assign)
                and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name)
                and self._unit_pair(_unwrap_array(node.value), attitude=True) == "cossin"
            ):
                units[node.targets[0].id] = node
        if not units:
            return
        for node in ast.walk(scope):
            if not (isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add)):
                continue
            for operand, base in ((node.left, node.right), (node.right, node.left)):
                if not _plain(base):
                    continue
                factors = _mult_factors(operand)
                if len(factors) != 2 or not all(_plain(f) for f in factors):
                    continue
                for f in factors:
                    if isinstance(f, ast.Name) and f.id in units:
                        self.hit(units[f.id], "n_hat")
                        self.hit(node, "groove")

    # -- gaps --------------------------------------------------------------------------------
    def _curved_gap(self, node: ast.BinOp) -> None:
        """``c - (ex cos B + ey sin B)``: a maximal Add/Sub chain with ``X cos B`` and ``Y sin B``
        of one sign and another term of the other sign."""

        if not isinstance(node.op, ast.Add | ast.Sub):
            return
        parent = _parent(node)
        if isinstance(parent, ast.BinOp) and isinstance(parent.op, ast.Add | ast.Sub):
            return  # only the whole chain
        terms = _add_terms(node)
        trig = [(s, _trig_term(t), t) for s, t in terms]
        for s1, t1, _ in trig:
            if t1 is None or t1[0] != "cos" or not t1[1]:
                continue
            for s2, t2, _ in trig:
                if t2 is None or t2[0] != "sin" or not t2[1] or t2[2] != t1[2] or s2 != s1:
                    continue
                others = [s for s, tt, _ in trig if tt is None]
                if any(s == -s1 for s in others):
                    self.hit(node, "curved_gap")
                    return

    def _gap_names(self) -> tuple[set[str], set[str]]:
        """Names assigned from an approach (``shift - side*x``) and from a tilt (``-side*phi``)."""

        approach: set[str] = set()
        tilt: set[str] = set()
        for node in ast.walk(self.tree):
            if not (
                isinstance(node, ast.Assign)
                and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name)
                and isinstance(node.value, ast.BinOp)
            ):
                continue
            value, name = node.value, node.targets[0].id
            if self._is_approach(value):
                approach.add(name)
            elif self._is_tilt(value):
                tilt.add(name)
        return approach, tilt

    def _flat_gap(self, node: ast.BinOp) -> bool:
        """``c_f - (d - w*g) [+ s*g]``, ``(c_f - d) - side*s*phi``, or a chain ``c_f - d + s*g``
        with ``d`` an approach and ``g`` a tilt assigned just before."""

        if isinstance(node.op, ast.Add | ast.Sub) and not (
            isinstance(_parent(node), ast.BinOp) and isinstance(_parent(node).op, ast.Add | ast.Sub)  # type: ignore[union-attr]
        ):
            terms = [t for _, t in _add_terms(node)]
            has_approach = any(
                isinstance(t, ast.Name) and t.id in self.approach_names for t in terms
            )
            has_tilt = any(
                len(fs := _mult_factors(t)) >= 2
                and all(_non_constant(f) for f in fs)
                and any(isinstance(f, ast.Name) and f.id in self.tilt_names for f in fs)
                for t in terms
            )
            if has_approach and has_tilt and len(terms) >= 3:
                return True
        if not isinstance(node.op, ast.Sub):
            return False
        right = node.right
        if (
            isinstance(right, ast.BinOp)
            and isinstance(right.op, ast.Sub)
            and isinstance(right.right, ast.BinOp)
            and isinstance(right.right.op, ast.Mult)
            and all(_non_constant(f) for f in _mult_factors(right.right))
            and _non_constant(right.left)
            and _non_constant(node.left)
        ):
            return True
        left = node.left
        if isinstance(left, ast.BinOp) and isinstance(left.op, ast.Sub):
            factors = [f for f in _mult_factors(right) if _non_constant(f)]
            if len(factors) >= 3 and any(_is_side(f, self.sides) for f in factors):
                return True
        return False

    def _is_approach(self, node: ast.BinOp) -> bool:
        """``shift - side * x``."""

        if not isinstance(node.op, ast.Sub) or not _non_constant(node.left):
            return False
        factors = _mult_factors(node.right)
        if len(factors) == 2 and any(_is_side(f, self.sides) for f in factors):
            other = [f for f in factors if not _is_side(f, self.sides)]
            return bool(other) and _non_constant(other[0])
        return False

    def _approach(self, node: ast.BinOp) -> None:
        if self._is_approach(node):
            self.hit(node, "approach")

    def _is_tilt(self, node: ast.BinOp) -> bool:
        """``-side * phi`` (``BinOp(Mult, -side, phi)``)."""

        left = node.left
        return (
            isinstance(node.op, ast.Mult)
            and isinstance(left, ast.UnaryOp)
            and isinstance(left.op, ast.USub)
            and isinstance(left.operand, ast.Name)
            and left.operand.id in self.sides
            and _plain(node.right)
        )

    def _tilt(self, node: ast.BinOp) -> None:
        if self._is_tilt(node):
            self.hit(node, "tilt")

    def _slider_crank(self, node: ast.BinOp) -> None:
        """``e cos T + sqrt(l**2 - (e sin T)**2)``."""

        if not isinstance(node.op, ast.Add):
            return
        for a, b in ((node.left, node.right), (node.right, node.left)):
            cos_args = {tt[2] for _, tt in _trig_terms(a) if tt[0] == "cos"}
            if not cos_args or _call_name(b) != "sqrt" or not isinstance(b, ast.Call):
                continue
            arg = b.args[0] if b.args else None
            if not (isinstance(arg, ast.BinOp) and isinstance(arg.op, ast.Sub)):
                continue
            sub = arg.right
            has_sq = any(
                isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow) and _is_number(n.right, 2.0)
                for n in ast.walk(sub)
            )
            sin_args = {t[1] for n in ast.walk(sub) if (t := _trig(n)) and t[0] == "sin"}
            if has_sq and cos_args & sin_args:
                self.hit(node, "slider_crank")
                return

    def _film_force(self, scope: ast.AST) -> None:
        """``∫ p cos B`` and ``∫ p sin B`` (trapezoid / sum / ...) within three lines."""

        found: dict[str, list[tuple[str, ast.AST]]] = {}
        for node in ast.walk(scope):
            if _call_name(node) not in _INTEGRALS or not isinstance(node, ast.Call):
                continue
            if not node.args:
                continue
            for n in ast.walk(node.args[0]):
                if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Mult):
                    tt = _trig_term(n)
                    if tt is None or not tt[1]:
                        continue
                    found.setdefault(tt[2], []).append((tt[0], node))
        for items in found.values():
            coss = [n for f, n in items if f == "cos"]
            sins = [n for f, n in items if f == "sin"]
            for c in coss:
                for s in sins:
                    if abs(c.lineno - s.lineno) <= 3:
                        self.hit(c, "film_force")
                        self.hit(s, "film_force")


def _arg_is_sum(arg_dump: str) -> bool:
    return arg_dump.startswith("BinOp(") and (", Add()," in arg_dump or ", Sub()," in arg_dump)


# ------------------------------------------------------------------------------------------------
# per-file scan
# ------------------------------------------------------------------------------------------------


@dataclass
class _Context:
    index_names: set[str]
    archive_modules: set[str]
    mochi_dir: Path | None
    values: _ValueIndex | None
    repo_root: Path
    a_counter: Counter[str] = field(default_factory=Counter)


def _mochi_path_exists(mochi_dir: Path, dotted: str) -> bool:
    parts = dotted.split(".")[1:]
    here = mochi_dir
    for k, part in enumerate(parts):
        if (here / part / "__init__.py").is_file():
            here = here / part
            continue
        return (here / f"{part}.py").is_file() and k == len(parts) - 1
    return True


def _mochi_top_names(mochi_dir: Path) -> set[str]:
    names = {p.name for p in mochi_dir.iterdir() if (p / "__init__.py").is_file()}
    names |= {p.stem for p in mochi_dir.glob("*.py") if p.stem != "__init__"}
    return names


def _check_mochi_path(dotted: str, ctx: _Context) -> str | None:
    """None if fine, else the (f) pattern text."""

    if ctx.mochi_dir is None or not (dotted == "mochi" or dotted.startswith("mochi.")):
        return None
    if dotted == "mochi":
        return None
    top = dotted.split(".")[1]
    if top not in _mochi_top_names(ctx.mochi_dir):
        return f"mochi.{top} (src/mochi 에 없음)"
    if not _mochi_path_exists(ctx.mochi_dir, dotted):
        return f"{dotted} (없는 모듈)"
    return None


_SYS_PATH_BAD = re.compile(r"field_kit\W*lib|archive", re.IGNORECASE)


def _expand_names(text_node: ast.AST, assigns: dict[str, ast.AST], depth: int = 0) -> str:
    """Source text of ``text_node`` with module-level names replaced by their assigned value."""

    if depth > 4:
        return ast.unparse(text_node)

    class _Sub(ast.NodeTransformer):
        def visit_Name(self, node: ast.Name) -> ast.AST:
            if node.id in assigns:
                return ast.Name(id=f"({_expand_names(assigns[node.id], assigns, depth + 1)})")
            return node

    import copy

    return ast.unparse(_Sub().visit(copy.deepcopy(text_node)))


def _is_sys_path(node: ast.AST) -> bool:
    node = node.value if isinstance(node, ast.Subscript) else node
    return (
        isinstance(node, ast.Attribute)
        and node.attr == "path"
        and isinstance(node.value, ast.Name)
        and node.value.id == "sys"
    )


def _scan_file(path: Path, rel: str, ctx: _Context) -> list[Finding]:
    source = path.read_text(encoding="utf-8-sig")
    lines = source.splitlines()

    def text(line: int) -> str:
        return lines[line - 1].strip() if 0 < line <= len(lines) else ""

    out: list[Finding] = []

    def add(line: int, cond: str, pattern: str) -> None:
        out.append(Finding(rel, line, cond, pattern, text(line)))

    # (e)
    if path.stem not in ctx.index_names:
        add(1, "e", "scripts/INDEX.md 에 없음")

    try:
        tree = ast.parse(source, filename=str(path))
    except SyntaxError as exc:
        add(exc.lineno or 1, "c", f"구문 오류로 훑지 못함: {exc.msg}")
        return out
    _link_parents(tree)

    module_assigns: dict[str, ast.AST] = {}
    for stmt in tree.body:
        if isinstance(stmt, ast.Assign) and len(stmt.targets) == 1:
            if isinstance(stmt.targets[0], ast.Name):
                module_assigns[stmt.targets[0].id] = stmt.value

    cosmetic_ids = _cosmetic_literals(tree)

    for node in ast.walk(tree):
        # (a) numeric literals
        if (
            ctx.values is not None
            and isinstance(node, ast.Constant)
            and isinstance(node.value, int | float)
            and not isinstance(node.value, bool)
            and id(node) not in cosmetic_ids
        ):
            matches = ctx.values.match(float(node.value))
            if matches:
                label = matches[0].label
                if len(matches) > 1:
                    label += f" 외 {len(matches) - 1}"
                add(node.lineno, "a", f"{node.value!r} = {label}")
                out[-1].value = float(node.value)
                ctx.a_counter[repr(node.value)] += 1

        # (b) default constructors
        if isinstance(node, ast.Call) and not node.args and not node.keywords:
            name = _call_name(node)
            if name in DEFAULT_CONSTRUCTORS:
                add(node.lineno, "b", f"{name}()")

        # (c), (f) imports
        if isinstance(node, ast.Import):
            for alias in node.names:
                _check_import(alias.name, node.lineno, ctx, add)
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            _check_import(node.module, node.lineno, ctx, add)
            if node.module == "mochi":
                for alias in node.names:
                    bad = _check_mochi_path(f"mochi.{alias.name}", ctx)
                    if bad:
                        add(node.lineno, "f", bad)
        elif (
            isinstance(node, ast.Call)
            and _call_name(node) in ("import_module", "__import__")
            and node.args
            and isinstance(node.args[0], ast.Constant)
            and isinstance(node.args[0].value, str)
        ):
            _check_import(node.args[0].value, node.lineno, ctx, add)

        # (c) sys.path manipulation
        target_expr: ast.AST | None = None
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            if node.func.attr in ("insert", "append", "extend") and _is_sys_path(node.func.value):
                target_expr = node
        elif isinstance(node, ast.Assign | ast.AugAssign):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            if any(_is_sys_path(t) for t in targets):
                target_expr = node.value
        if target_expr is not None:
            expanded = _expand_names(target_expr, module_assigns)
            norm = re.sub(r"[\s\"']", "", expanded)
            if _SYS_PATH_BAD.search(norm):
                add(node.lineno, "c", "sys.path 에 field_kit/lib 또는 archive 추가")

    # (d)
    for line, pattern in sorted(_DScanner(tree).run()):
        add(line, "d", pattern)

    return out


def _is_power_of_ten(value: float) -> bool:
    if value <= 0.0:
        return False
    exponent = round(math.log10(value))
    return abs(value - 10.0**exponent) <= 1e-12 * value and abs(exponent) in (3, 6, 9)


def _cosmetic_literals(tree: ast.AST) -> set[int]:
    """ids of literals (a) does not match: figure cosmetics (keywords, rcParams entries, axis and
    text calls, ``range``/``arange``/``linspace``), integer subscripts, integers below 10 (counts
    and indices), and 1e±3 / 1e±6 / 1e±9 (unit conversions: 1 mm = 1000 µm = 0.001 m)."""

    skip: set[int] = set()

    def literals(node: ast.AST) -> Iterator[ast.Constant]:
        for n in ast.walk(node):
            if isinstance(n, ast.Constant) and isinstance(n.value, int | float):
                yield n

    for node in ast.walk(tree):
        if isinstance(node, ast.keyword) and node.arg in COSMETIC_KEYWORDS:
            skip.update(id(n) for n in literals(node.value))
        elif isinstance(node, ast.Subscript):
            skip.update(id(n) for n in literals(node.slice) if isinstance(n.value, int))
        elif isinstance(node, ast.Call) and _call_name(node) in PLOT_CALLS:
            for arg in [*node.args, *(k.value for k in node.keywords)]:
                skip.update(id(n) for n in literals(arg))
        elif isinstance(node, ast.Dict):
            for key, value in zip(node.keys, node.values, strict=True):
                if (
                    isinstance(key, ast.Constant)
                    and isinstance(key.value, str)
                    and _COSMETIC_DICT_KEY.search(key.value)
                ):
                    skip.update(id(n) for n in literals(value))
        elif (
            isinstance(node, ast.Constant)
            and isinstance(node.value, int | float)
            and not isinstance(node.value, bool)
            and (
                (isinstance(node.value, int) and abs(node.value) < 10)
                or _is_power_of_ten(abs(float(node.value)))
            )
        ):
            skip.add(id(node))
    return skip


def _check_import(module: str, line: int, ctx: _Context, add: Any) -> None:
    top = module.split(".")[0]
    if top == "mochi_legacy":
        add(line, "c", f"import {module} (mochi_legacy)")
    elif top == "archive":
        add(line, "c", f"import {module} (archive)")
    elif top in ctx.archive_modules:
        add(line, "c", f"import {module} (archive/scripts/ 의 모듈)")
    bad = _check_mochi_path(module, ctx)
    if bad:
        add(line, "f", bad)


# ------------------------------------------------------------------------------------------------
# allow list
# ------------------------------------------------------------------------------------------------


def load_allow(path: Path) -> list[AllowRule]:
    if not path.is_file():
        return []
    with path.open("rb") as fh:
        data = tomllib.load(fh)
    rules: list[AllowRule] = []
    for k, entry in enumerate(data.get("allow", [])):
        where = f"{path.name} [[allow]] {k + 1}번째"
        if not isinstance(entry, dict):
            raise ValueError(f"{where}: 표([[allow]])여야 합니다")
        for key in ("file", "condition", "reason"):
            if not str(entry.get(key, "")).strip():
                raise ValueError(f"{where}: '{key}' 가 필요합니다")
        cond = str(entry["condition"])
        if cond not in CONDITIONS:
            raise ValueError(f"{where}: condition 은 a–f 중 하나 ({cond!r})")
        frame = entry.get("frame")
        if frame is not None and (cond != "d" or frame not in ("reference", "rig")):
            raise ValueError(f"{where}: frame 은 (d) 에만, 'reference' 또는 'rig'")
        unknown = set(entry) - {"file", "condition", "reason", "line_pattern", "pattern", "frame"}
        if unknown:
            raise ValueError(f"{where}: 모르는 키 {sorted(unknown)}")
        rules.append(
            AllowRule(
                file=str(entry["file"]).replace("\\", "/"),
                condition=cond,
                reason=str(entry["reason"]).strip(),
                line_pattern=re.compile(entry["line_pattern"]) if "line_pattern" in entry else None,
                pattern=re.compile(entry["pattern"]) if "pattern" in entry else None,
                frame=frame,
            )
        )
    return rules


def _rule_matches(rule: AllowRule, f: Finding) -> bool:
    if rule.condition != f.condition:
        return False
    if not (
        f.file == rule.file or f.file.endswith("/" + rule.file) or Path(f.file).name == rule.file
    ):
        return False
    if rule.line_pattern is not None and not rule.line_pattern.search(f.text):
        return False
    if rule.pattern is not None and not rule.pattern.search(f.pattern):
        return False
    return True


def apply_allow(findings: Iterable[Finding], rules: list[AllowRule]) -> None:
    for f in findings:
        for rule in rules:
            if _rule_matches(rule, f):
                f.allowed = True
                frame = f" [frame = {rule.frame}]" if rule.frame else ""
                f.allow_reason = rule.reason + frame
                break


# ------------------------------------------------------------------------------------------------
# public API
# ------------------------------------------------------------------------------------------------


def _index_names(index_path: Path) -> set[str]:
    if not index_path.is_file():
        return set()
    text = index_path.read_text(encoding="utf-8")
    return set(re.findall(r"`(?:scripts/)?([A-Za-z0-9_]+)\.py`", text))


def _archive_modules(archive_dir: Path | None, scripts_dir: Path) -> set[str]:
    if archive_dir is None or not archive_dir.is_dir():
        return set()
    here = {p.stem for p in scripts_dir.glob("*.py")}
    return {p.stem for p in archive_dir.rglob("*.py")} - here - {"__init__"}


_LAST_A_COUNTER: Counter[str] = Counter()


def scan(
    scripts_dir: Path,
    *,
    index_path: Path,
    allow_path: Path,
    registry: Any = None,
    archive_dir: Path | None = ROOT / "archive" / "scripts",
    mochi_dir: Path | None = ROOT / "src" / "mochi",
    repo_root: Path | None = None,
) -> list[Finding]:
    """All findings of (a)–(f) for ``scripts_dir/*.py`` (not recursive), allow list applied.

    ``registry`` defaults to ``mochi.common.inputs.current()``. File names in the findings are
    relative to ``repo_root`` (default: the parent of ``scripts_dir``).
    """

    if registry is None:
        from mochi.common import inputs

        registry = inputs.current()
    scripts_dir = Path(scripts_dir)
    root = Path(repo_root) if repo_root is not None else scripts_dir.parent
    ctx = _Context(
        index_names=_index_names(Path(index_path)),
        archive_modules=_archive_modules(archive_dir, scripts_dir),
        mochi_dir=mochi_dir if mochi_dir is not None and Path(mochi_dir).is_dir() else None,
        values=_ValueIndex(registry_values(registry)),
        repo_root=root,
    )
    findings: list[Finding] = []
    for path in sorted(scripts_dir.glob("*.py")):
        try:
            rel = path.resolve().relative_to(root.resolve()).as_posix()
        except ValueError:
            rel = path.name
        findings.extend(_scan_file(path, rel, ctx))
    apply_allow(findings, load_allow(Path(allow_path)))
    _LAST_A_COUNTER.clear()
    _LAST_A_COUNTER.update(ctx.a_counter)
    return findings


def frames_module_exists() -> bool:
    try:
        return importlib.util.find_spec(FRAMES_MODULE) is not None
    except (ImportError, ValueError):
        return False


def failing(findings: Iterable[Finding], *, frames_exist: bool | None = None) -> list[Finding]:
    """Non-allowed findings that count under ``--strict``; (d) only once ``mochi.common.frames``
    exists."""

    if frames_exist is None:
        frames_exist = frames_module_exists()
    gate = set(CONDITIONS) if frames_exist else set(CONDITIONS) - {"d"}
    return [f for f in findings if not f.allowed and f.condition in gate]


def report(
    findings: list[Finding], *, show_allowed: bool = False, list_common: bool = False
) -> str:
    """Korean report: counts per condition, then ``file:line [cond/pattern] text``. (a) hits of
    common values (:func:`is_common_value`) are counted per value and listed only with
    ``list_common``."""

    frames = frames_module_exists()
    files = len({f.file for f in findings})
    open_ = [f for f in findings if not f.allowed]
    out = [
        f"[입력 점검] 스크립트 훑기: 걸린 곳 {len(findings)}건"
        f" (허용 {len(findings) - len(open_)}건, 남은 {len(open_)}건), 파일 {files}개",
        "  조건  내용                         남은  허용",
    ]
    for cond in CONDITIONS:
        n_open = sum(1 for f in open_ if f.condition == cond)
        n_allowed = sum(1 for f in findings if f.allowed and f.condition == cond)
        note = ""
        if cond == "d" and not frames:
            note = "  (보고만: mochi.common.frames 가 생기기 전까지 --strict 에서 세지 않음)"
        out.append(f"  ({cond})  {CONDITION_TITLES[cond]:<26} {n_open:>5} {n_allowed:>5}{note}")
    d_counts = Counter(f.pattern for f in open_ if f.condition == "d")
    if d_counts:
        out.append("  (d) 패턴별: " + ", ".join(f"{p} {n}" for p, n in sorted(d_counts.items())))
    common = [
        f for f in open_ if f.condition == "a" and f.value is not None and is_common_value(f.value)
    ]
    if common:
        counts = Counter(f.pattern.split(" = ")[0] for f in common)
        top = ", ".join(f"{v} × {n}" for v, n in counts.most_common())
        out.append(
            f"  (a) 중 흔한 값(0.01–1000 의 유효숫자 한 자리, 1.5) {len(common)}건 — 값별: {top}"
            + ("" if list_common else "  (줄 목록은 --list-common)")
        )
    hidden = set() if list_common else {id(f) for f in common}
    for cond in CONDITIONS:
        rows = [f for f in open_ if f.condition == cond and id(f) not in hidden]
        if not rows:
            continue
        out.append("")
        out.append(f"## ({cond}) {CONDITION_TITLES[cond]} — {len(rows)}건")
        for f in sorted(rows, key=lambda f: (f.file, f.line, f.pattern)):
            out.append(f"{f.file}:{f.line} [{f.condition}/{f.pattern}] {f.text[:140]}")
    if show_allowed:
        rows = [f for f in findings if f.allowed]
        if rows:
            out.append("")
            out.append(f"## 허용된 항목 — {len(rows)}건 (inputs/scan_allow.toml)")
            for f in sorted(rows, key=lambda f: (f.file, f.line, f.pattern)):
                out.append(f"{f.file}:{f.line} [{f.condition}/{f.pattern}] 허용: {f.allow_reason}")
    return "\n".join(out)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--scan-scripts", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--strict", action="store_true", help="exit 1 on a non-allowed finding")
    parser.add_argument("--show-allowed", action="store_true", help="also list allowed findings")
    parser.add_argument(
        "--list-common", action="store_true", help="also list (a) hits of common values"
    )
    parser.add_argument("--scripts-dir", type=Path, default=ROOT / "scripts")
    parser.add_argument("--allow", type=Path, default=ROOT / "inputs" / "scan_allow.toml")
    args = parser.parse_args(argv)
    try:
        sys.stdout.reconfigure(encoding="utf-8")  # type: ignore[union-attr]
    except (AttributeError, ValueError):
        pass
    try:
        findings = scan(
            args.scripts_dir, index_path=args.scripts_dir / "INDEX.md", allow_path=args.allow
        )
    except ValueError as exc:
        print(f"[입력 점검] 허용 목록 오류: {exc}")
        return 2
    print(report(findings, show_allowed=args.show_allowed, list_common=args.list_common))
    bad = failing(findings)
    if args.strict:
        if bad:
            print(f"\n[입력 점검] --strict: 허용되지 않은 위반 {len(bad)}건 → 실패")
            return 1
        print("\n[입력 점검] --strict: 통과")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
