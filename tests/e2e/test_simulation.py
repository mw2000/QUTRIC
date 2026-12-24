"""A short run of the seeded simulator, and every failure it ever saved.

Run `python -m simulations` for a longer search.
"""

import pytest

from simulations.simulator import GENERATORS, REGRESSIONS, Case, check, generate
from simulations.targets import TARGETS


@pytest.mark.parametrize("scenario", GENERATORS)
def test_seeded_scenarios(target, scenario):
    decode = TARGETS[target]()
    for seed in range(30):
        for distance in (2, 3, 4, 5, 8, 11):
            case = generate(scenario, distance, seed)
            assert check(case, decode).violation is None, case.origin


def test_saved_failures(target):
    decode = TARGETS[target]()
    for path in sorted(REGRESSIONS.glob("*.json")):
        assert check(Case.from_json(path.read_text()), decode).violation is None, path.name
