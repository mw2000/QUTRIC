"""Compare growth rules, tie-breaks and forests of the qutrit decoder on the same seeded errors.

    uv run python -m simulations.qutrit_rules --dimension 2 --distance 16 --rate 0.12 --shots 4800

Decodes Z errors, with powers 1 and 2 equally likely. In three dimensions there are L noisy
measurement rounds and one perfect round, data errors strike before every round, and data and
measurement errors have the same rate.
"""

import argparse
import math
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import product

import numpy as np

from qutric.qutrit import (
    QutritDataNoise,
    QutritToricCode,
    project_space_time,
    sample_memory,
    space_time_edges,
)
from qutric.qutrit.reference import FULLY_GROWN, DirectedGraph, _ClusterGrowth, _peel

BATCH = 100
Z_95 = 1.96
"""Standard errors on each side of a 95% interval."""


class _LowestNodeFirst(_ClusterGrowth):
    def _priority(self, root: int) -> tuple[int, int, int]:
        size, _, lowest_node = super()._priority(root)
        return size, 0, lowest_node


GROWTHS = {
    "uniform": (_ClusterGrowth, "uniform"),
    "weighted": (_ClusterGrowth, "weighted"),
    "weighted-edges": (_ClusterGrowth, "weighted-edges"),
    "weighted, lowest node first": (_LowestNodeFirst, "weighted"),
}
RULES = tuple(product(GROWTHS, ("search", "joining")))
BASELINE = RULES.index(("weighted", "search"))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--dimension", type=int, choices=(2, 3), required=True)
    parser.add_argument("--distance", type=int, required=True)
    parser.add_argument("--rate", type=float, required=True)
    parser.add_argument("--shots", type=int, default=4800)
    parser.add_argument("--seed", type=int, default=20261225)
    options = parser.parse_args()
    run = partial(failures, options.dimension, options.distance, options.rate, options.seed)
    with ProcessPoolExecutor() as pool:
        failed = np.hstack(list(pool.map(run, range(math.ceil(options.shots / BATCH)))))
    shots = failed.shape[1]
    print(
        f"{options.dimension}D, L = {options.distance}, p = {options.rate}, {shots} shots, "
        f"seed {options.seed}"
    )
    print("| Growth | Forest | Logical error rate | Minus weighted, search |")
    print("| --- | --- | --- | --- |")
    for (growth, forest), row in zip(RULES, failed, strict=True):
        # Every rule decodes the same shots, so the paired difference has the smaller error.
        difference = row.astype(float) - failed[BASELINE]
        print(f"| {growth} | {forest} | {interval(row)} | {interval(difference)} |")


def interval(values: np.ndarray) -> str:
    return f"{values.mean():.2%} ± {Z_95 * values.std() / len(values) ** 0.5:.2%}"


def failures(dimension: int, distance: int, rate: float, seed: int, batch: int) -> np.ndarray:
    """Shape (rules, BATCH): which shots each rule fails."""
    assert dimension in (2, 3)
    code = QutritToricCode(distance)
    nodes = code.num_vertices
    noisy_rounds = distance if dimension == 3 else 0
    samples = sample_memory(
        code,
        QutritDataNoise(z_error=rate),
        measurement=rate if noisy_rounds else 0.0,
        noisy_rounds=noisy_rounds,
        shots=BATCH,
        seed=int(np.random.SeedSequence([seed, batch]).generate_state(1)[0]),
    )
    layers = noisy_rounds + 1
    graph = DirectedGraph(layers * nodes, space_time_edges(code.primal_edges, nodes, layers))
    nothing_erased = np.zeros(graph.edge_count, dtype=np.uint8)
    failed = np.zeros((len(RULES), BATCH), dtype=bool)
    for shot, charges in enumerate(samples.syndromes[:, :, :nodes].reshape(BATCH, -1)):
        row = 0
        for growth_type, growth in GROWTHS.values():
            clusters = growth_type(graph, charges, nothing_erased, growth)
            clusters.run()
            grown = [support == FULLY_GROWN for support in clusters.support]
            for usable in (grown, clusters.joining):
                correction = _peel(graph, usable, charges)
                assert np.array_equal(graph.syndrome_of(correction), charges)
                z_powers = project_space_time(correction, code.num_qutrits, layers)
                shifts = code.logical_shifts(np.concatenate([np.zeros_like(z_powers), z_powers]))
                failed[row, shot] = np.any(shifts != samples.logical_shifts[shot])
                row += 1
    return failed


if __name__ == "__main__":
    main()
