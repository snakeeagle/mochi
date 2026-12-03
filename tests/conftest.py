"""Test-wide settings.

Preflight (docs/INPUT_REGISTRY_SPEC.md §6) runs in ``record`` mode for the tests written before
the input registry: they build ad-hoc test conditions (synthetic pressures, other friction or
asperity values, switched-off couplings) without declaring them, and a stopped run would hide
what they test. The run still stamps its differences. Tests marked ``@pytest.mark.preflight``
(``tests/test_inputs_preflight.py``) run in ``enforce`` mode, as scripts do. New physics tests
should declare their conditions instead (``inputs.resolve(case, overrides, reason)``).
"""

from __future__ import annotations

import os

import pytest

from mochi.common import inputs


def pytest_configure(config: pytest.Config) -> None:
    # process-wide, so module- and session-scoped fixtures that build a model see it too
    os.environ[inputs.PREFLIGHT_ENV] = "record"


@pytest.fixture(autouse=True)
def _preflight_mode(request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch) -> None:
    if request.node.get_closest_marker("preflight"):
        monkeypatch.setenv(inputs.PREFLIGHT_ENV, "enforce")
