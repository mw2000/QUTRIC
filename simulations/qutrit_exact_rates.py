"""Exact logical failure rates of small qutrit codes, with no sampling.

    uv run python -m simulations.qutrit_exact_rates

Counts every error of one sector by syndrome, logical class and weight, then decodes every
syndrome once. The result is the exact failure probability under independent errors, next to the
best rate any decoder can reach. Distance 3 covers 3**18 errors and 3**8 syndromes.
"""

from functools import cache
from itertools import product

import numpy as np

from qutric.qutrit.reference import DirectedGraph, decode_graph
from simulations.qutrit_oracle import Sector, sector

RATES = (0.01, 0.05, 0.10)
VARIANTS = tuple(product(("weighted", "weighted-edges", "uniform"), ("search", "joining")))


def main() -> None:
    print("| L | Errors | Decoder | Lightest failures | p = 1% | p = 5% | p = 10% |")
    print("| --- | --- | --- | --- | --- | --- | --- |")
    for distance in (2, 3):
        for name in "zx":
            report(distance, name)


@cache
def count_errors(distance: int, name: str) -> np.ndarray:
    """Errors by (syndrome, class, weight), adding one qutrit at a time.

    The syndrome index has its first check as the lowest base-3 digit.
    """
    code = sector(distance, name)
    checks, qutrits = distance**2, 2 * distance**2
    place = 3 ** np.arange(checks + 2)
    # State: syndrome digits, then two class digits.
    digits = np.arange(3 ** (checks + 2))[:, None] // place % 3
    counts = np.zeros((len(digits), qutrits + 1), dtype=np.int64)
    counts[0, 0] = 1
    for column in np.vstack([code.checks, code.logicals]).T:
        before = counts.copy()
        for power in (1, 2):
            counts[:, 1:] += before[(digits - power * column) % 3 @ place, :-1]
    assert counts.sum() == 3**qutrits
    return counts.reshape(9, -1, qutrits + 1).transpose(1, 0, 2)


def probabilities(qutrits: int, rate: float) -> np.ndarray:
    """Probability of one given error, by weight. Powers 1 and 2 are equally likely."""
    weights = np.arange(qutrits + 1)
    return (rate / 2) ** weights * (1 - rate) ** (qutrits - weights)


def chosen_classes(code: Sector, growth: str, forest: str) -> dict[int, int]:
    """The logical class of the correction for every syndrome that an error can cause."""
    checks = code.distance**2
    graph = DirectedGraph(checks, code.edges())
    classes = {}
    for index in range(3**checks):
        syndrome = (index // 3 ** np.arange(checks) % 3).astype(np.uint8)
        if syndrome.sum() % 3:
            continue
        correction = decode_graph(graph, syndrome, growth=growth, forest=forest).correction
        assert np.array_equal(code.syndrome(correction), syndrome)
        classes[index] = code.logical_class(correction)
    return classes


def failures(counts: np.ndarray, classes: dict[int, int]) -> np.ndarray:
    """Errors by weight that the chosen classes do not correct."""
    corrected = counts[list(classes), list(classes.values())].sum(axis=0)
    return counts.sum(axis=(0, 1)) - corrected


def report(distance: int, name: str) -> None:
    code, counts = sector(distance, name), count_errors(distance, name)
    by_rate = [probabilities(2 * distance**2, rate) for rate in RATES]
    optimal = [1 - (counts @ p).max(axis=1).sum() for p in by_rate]
    print_row(distance, name, "optimal", "", optimal)
    for growth, forest in VARIANTS:
        classes = chosen_classes(code, growth, forest)
        assert len(classes) == 3 ** (distance**2 - 1), "one check depends on the others"
        failed = failures(counts, classes)
        lightest = int(np.flatnonzero(failed)[0])
        assert 2 * lightest >= distance, f"an error of weight {lightest} fails"
        rates = [float(failed @ p) for p in by_rate]
        assert all(rate >= best - 1e-12 for rate, best in zip(rates, optimal, strict=True))
        lightest_failures = f"{failed[lightest]} of weight {lightest}"
        print_row(distance, name, f"{growth}, {forest}", lightest_failures, rates)


def print_row(distance: int, name: str, decoder: str, lightest: str, rates: list[float]) -> None:
    numbers = " | ".join(f"{rate:.3e}" for rate in rates)
    print(f"| {distance} | {name.upper()} | {decoder} | {lightest} | {numbers} |")


if __name__ == "__main__":
    main()
