import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parents[2]))  # simulations/ and fuzz/ are not installed.

from simulations.targets import TARGETS


@pytest.fixture(params=sorted(TARGETS))
def target(request) -> str:
    return request.param
