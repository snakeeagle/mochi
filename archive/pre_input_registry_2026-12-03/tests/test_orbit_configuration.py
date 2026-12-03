"""Every coupled-orbit run must name the shipped configuration, never respell it.

Two failures of that rule have already shipped, and neither was catchable by the test suite
because scripts are not imported by it:

* ``generate_results.py`` left the three model flags at their solver defaults, so everything
  under ``results/`` was the pre-revision pure-hydrodynamic model (fixed in ``a8a4c96``).
* ``make_review_deck.py`` applied a preset to the *solver defaults* rather than to
  ``PRODUCTION``. Once ``FILM_MODELS["mixed"]`` became empty -- correct, since a preset is a
  difference from production -- both panels of the deck became the same hydrodynamic run.

The second is the reason for the first test here: the deck's configuration is resolved
without integrating, so the mistake is visible in milliseconds instead of never. The first is
the reason for the second test: an omitted flag reads exactly like a deliberate one, so the
rule is enforced on the call sites themselves.
"""

from __future__ import annotations

import ast
import importlib.util
import pathlib

import pytest

from mochi.film9.io import PRODUCTION, physics_fingerprint

ROOT = pathlib.Path(__file__).resolve().parents[1]

#: The flags whose default is False and whose omission therefore silently selects the
#: pre-revision model. Spelling any of them at a call site is what this module forbids.
MODEL_FLAGS = ("curved_shear_moment", "flat_mixed_lubrication")


def _load(rel: str):
    """Import a file under scripts/ by path -- they are not a package."""

    path = ROOT / rel
    spec = importlib.util.spec_from_file_location(path.stem, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_review_deck_lays_its_preset_on_production() -> None:
    """'mixed' must be production exactly, and it is now the only deck model.

    The deck's other panel was 'hydro', the pre-revision run. That configuration can no longer
    be integrated, so the deck carries its arrays forward from the frozen cache instead of
    re-measuring them; there is no preset left to compare against here.
    """

    deck = _load("scripts/make_review_deck.py")

    mixed = deck.orbit_options("mixed", samples=180)

    # 'mixed' is production: same flags, same grid, same everything but the two it is handed.
    assert all(mixed[flag] for flag in MODEL_FLAGS)
    assert {k: v for k, v in mixed.items() if k not in ("samples", "trace")} == {
        k: v for k, v in PRODUCTION.items() if k != "samples"
    }
    with pytest.raises(ValueError, match="Unknown film model"):
        deck.orbit_options("hydro", samples=180)


def test_an_unknown_deck_model_is_rejected() -> None:
    deck = _load("scripts/make_review_deck.py")
    with pytest.raises(ValueError, match="Unknown film model"):
        deck.orbit_options("ehl")


def _orbit_calls(path: pathlib.Path) -> list[ast.Call]:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    return [
        node
        for node in ast.walk(tree)
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and node.func.id == "integrate_rotor_bush_orbit"
    ]


@pytest.mark.parametrize(
    "rel",
    sorted(
        str(p.relative_to(ROOT)).replace("\\", "/")
        for p in [*(ROOT / "scripts").glob("*.py"), *(ROOT / "src" / "mochi").rglob("*.py")]
    ),
)
def test_no_production_caller_respells_the_model_flags(rel: str) -> None:
    """A production orbit takes its configuration from one place, by name.

    Tests are exempt -- varying a flag is exactly what they are for -- but nothing that writes
    a figure, a .dat or a cache may spell one out, because then there are two copies of the
    methodology and only one of them gets updated.
    """

    for call in _orbit_calls(ROOT / rel):
        named = [kw.arg for kw in call.keywords if kw.arg in MODEL_FLAGS]
        assert not named, (
            f"{rel}:{call.lineno} spells out {named}. Pass **PRODUCTION "
            "(mochi.film9.io) or a preset laid over it instead."
        )
        assert any(kw.arg is None for kw in call.keywords), (
            f"{rel}:{call.lineno} names no configuration mapping. Without **PRODUCTION the "
            "solver defaults select the pre-revision hydrodynamic model, silently."
        )


def test_the_physics_digest_covers_what_the_orbit_reaches() -> None:
    """The fingerprint's module set is derived, not remembered.

    It was remembered, and it had gone wrong in both directions: it listed `reynolds_1d`,
    which the orbit never touches, and omitted `true_gas_force` (the gas load itself),
    `rotor_dynamics`, `ports` and `rotor_profile`. Editing any of those four changed the
    physics while every cached measurement went on looking current.
    """

    from mochi.film9.io import _physics_modules

    modules = set(_physics_modules())

    # Module names -> the component files that hold them since 2026-10-04.
    for module, name in (
        ("rotor_bush_dynamics", "dynamics.py"),  # the roots
        ("chambers", "chamber.py"),
        ("true_gas_force", "chamber.py"),  # the four that were missing
        ("rotor_dynamics", "journal.py"),
        ("ports", "geometry.py"),
        ("rotor_profile", "geometry.py"),
        ("arc_film", "films.py"),  # and the films the orbit is about
        ("slider_film", "films.py"),
        ("asperity_contact", "contact.py"),
    ):
        assert name in modules, f"{module} ({name}) can move an orbit but is not fingerprinted"

    # Presentation cannot move a number, and including it would throw away good measurements
    # for a relabelled axis.
    for name in ("animation.py", "gui.py", "io.py", "cli.py"):
        assert name not in modules, f"{name} is presentation and must not invalidate caches"


def test_an_unstamped_or_superseded_export_is_reported(tmp_path) -> None:
    """The .dat half of the cache check: an unverifiable file counts as stale, not as fine."""

    import numpy as np

    from mochi.film9.io import point_zone, stale_exports, write_dat

    zone = point_zone("z", [np.zeros(3), np.zeros(3)])
    write_dat(tmp_path / "current.dat", ["a", "b"], [zone])

    superseded = tmp_path / "superseded.dat"
    write_dat(superseded, ["a", "b"], [zone])
    superseded.write_text(
        superseded.read_text(encoding="utf-8").replace(
            physics_fingerprint(), "0123456789ab"
        ),
        encoding="utf-8",
    )
    write_dat(tmp_path / "unstamped.dat", ["a", "b"], [zone], stamp=False)

    reported = {path.name: stamp for path, stamp in stale_exports(tmp_path)}
    assert reported == {"superseded.dat": "0123456789ab", "unstamped.dat": "unstamped"}
