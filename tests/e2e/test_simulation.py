"""A short run of the seeded simulator, and every failure it ever saved.

Run `python -m simulations` for a longer search.
"""

import pytest

from simulations.suite import REGRESSIONS, SCENARIOS, check_case, generate_case, load_case
from simulations.targets import TARGETS


@pytest.mark.parametrize("scenario", SCENARIOS)
def test_seeded_scenarios(target, scenario):
    decoder = TARGETS[target]()
    for seed in range(30):
        for distance in (2, 3, 4, 5, 8):
            case = generate_case(scenario, distance, seed)
            assert check_case(case, decoder).violation is None, case.origin


def test_saved_failures(target):
    decoder = TARGETS[target]()
    for path in sorted(REGRESSIONS.glob("*.json")):
        assert check_case(load_case(path), decoder).violation is None, path.name
