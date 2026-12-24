import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parents[2]))  # simulations/ and fuzz/ are not installed.


# Each rust-vs-reference target runs both decoders and fails if one bit differs.
@pytest.fixture(params=["pymatching", "rust-vs-reference", "rust-vs-reference-uniform"])
def target(request) -> str:
    return request.param
