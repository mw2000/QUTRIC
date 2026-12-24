"""Every syndrome of the distance 2 and 3 codes, so nothing here is sampled."""

from itertools import combinations

import numpy as np
import pytest

from simulations.oracle import exhaustive, guaranteed, sector, unpack_syndrome
from simulations.simulator import Case, Random, check
from simulations.targets import TARGETS


def chosen_classes(target: str, distance: int) -> dict[str, np.ndarray]:
    """Logical class of the decoder's correction for every syndrome of each sector."""
    decode = TARGETS[target]()
    checks, qubits = distance**2, 2 * distance**2
    chosen = {name: np.zeros(2**checks, dtype=np.int64) for name in "xz"}
    reachable = exhaustive(distance, "x").syndromes()
    # Pair each syndrome with a different one in the other sector to expose mixing.
    for x_value, z_value in zip(reachable, np.roll(reachable, 1), strict=True):
        parts = {"z": unpack_syndrome(z_value, distance), "x": unpack_syndrome(x_value, distance)}
        correction = decode(distance, np.concatenate([parts["z"], parts["x"]]), None)
        halves = {"x": correction[:qubits], "z": correction[qubits:]}
        for name, value in (("x", x_value), ("z", z_value)):
            code = sector(distance, name)
            np.testing.assert_array_equal(code.syndrome(halves[name]), parts[name])
            chosen[name][value] = code.logical_class(halves[name])
    return chosen


@pytest.mark.parametrize("name", ["x", "z"])
@pytest.mark.parametrize("distance", [2, 3])
def test_oracle_agrees_with_known_code_properties(distance, name):
    """The oracle's own proof: 2**(L*L-1) stabilizers, code distance L, two logical qubits."""
    table = exhaustive(distance, name)
    trivial_syndrome = table.counts[0].sum(axis=1)
    assert trivial_syndrome.tolist() == [2 ** (distance**2 - 1)] * 4
    assert table.counts[0, 1:].any(axis=0).argmax() == distance
    assert len(table.syndromes()) == 2 ** (distance**2 - 1)
    assert table.optimal_failure_rate(0.5) == pytest.approx(3 / 4)


@pytest.mark.parametrize("distance", [2, 3])
def test_monte_carlo_matches_exact_failure_rate(target, distance):
    """Sampling, decoding and failure counting together reproduce the exact rate."""
    p, shots = 0.08, 4000
    chosen = chosen_classes(target, distance)
    decode, rng = TARGETS[target](), Random(20261224, distance)
    failures = dict.fromkeys("xz", 0)
    for _ in range(shots):
        x, z = (rng.uniform(4 * distance**2) < p).reshape(2, -1)
        outcome = check(Case(distance, tuple(np.flatnonzero(x)), tuple(np.flatnonzero(z))), decode)
        assert outcome.violation is None
        for name in "xz":
            failures[name] += outcome.failed[name]
    for name in "xz":
        exact = exhaustive(distance, name).failure_rate(chosen[name], p)
        assert exact >= exhaustive(distance, name).optimal_failure_rate(p) - 1e-12
        assert abs(failures[name] / shots - exact) < 5 * (exact * (1 - exact) / shots) ** 0.5


def test_matching_corrections_have_minimum_weight():
    """The baseline finds the lightest correction, so distance loses nothing to rounding."""
    distance, table = 3, exhaustive(3, "z")
    decode = TARGETS["pymatching"]()
    for value in table.syndromes():
        syndrome = np.concatenate([unpack_syndrome(value, 3), np.zeros(9, np.uint8)])
        assert decode(distance, syndrome, None).sum() == table.minimum_weight(value)


@pytest.mark.parametrize("distance", [3, 4, 5])
def test_every_guaranteed_error_is_corrected(target, distance):
    """Every error set with 2s < d, one sector at a time."""
    decode = TARGETS[target]()
    qubits = range(2 * distance**2)
    for size in range(distance):
        if not guaranteed(distance, 0, size):
            break
        for errors in combinations(qubits, size):
            for case in (Case(distance, errors, ()), Case(distance, (), errors)):
                assert check(case, decode).violation is None, case
