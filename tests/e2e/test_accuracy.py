"""Accuracy against matching. This catches growth bugs that still satisfy every invariant."""

import numpy as np

from simulations.simulator import Case, Random, check
from simulations.targets import TARGETS


def test_failures_stay_close_to_matching(target):
    """Same errors for both decoders.

    Growing whole edges instead of half edges, or the largest cluster first, still corrects
    every error the distance guarantees. Both mistakes exceed this limit.
    """
    distance, p, shots = 12, 0.07, 1500
    decoder, matching = TARGETS[target]().toric, TARGETS["pymatching"]().toric
    rng = Random(7, distance)
    failures = {"decoder": 0, "matching": 0}
    for _ in range(shots):
        x, z = (rng.uniform(4 * distance**2) < p).reshape(2, -1)
        case = Case(distance, tuple(np.flatnonzero(x)), tuple(np.flatnonzero(z)))
        for name, decode in (("decoder", decoder), ("matching", matching)):
            failures[name] += sum(check(case, decode).failed.values())
    assert failures["decoder"] < 1.5 * failures["matching"], failures
