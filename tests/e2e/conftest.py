import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parents[2]))  # simulations/ and fuzz/ are not installed.

from simulations.targets import TARGETS


def _targets() -> list[str]:
    """Every target, except single decoders that a rust-vs-reference target already runs."""
    covered = set()
    for name in TARGETS:
        if name.startswith("rust-vs-reference"):
            growth = name.removeprefix("rust-vs-reference")
            covered |= {"rust" + growth, "reference" + growth}
    return sorted(set(TARGETS) - covered)


@pytest.fixture(params=_targets())
def target(request) -> str:
    return request.param
