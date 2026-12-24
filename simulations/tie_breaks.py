"""How weighted growth breaks ties decides whether it beats uniform growth.

    uv run python -m simulations.tie_breaks --dimension 2 --distance 24 --rate 0.095 --shots 4800

Every rule decodes the same seeded Z errors. In three dimensions there are L noisy measurement
rounds and one perfect round, with data and measurement errors at the same rate.
"""

import argparse
import math
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import numpy as np

from qutric.lattice import ToricCode, space_time_edges
from qutric.reference import (
    FULLY_GROWN,
    DecodingGraph,
    _peel,
    _SyndromeValidation,
    evaluate_correction,
)

BATCH = 100


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--dimension", type=int, choices=(2, 3), required=True)
    parser.add_argument("--distance", type=int, required=True)
    parser.add_argument("--rate", type=float, required=True)
    parser.add_argument("--shots", type=int, default=4800)
    parser.add_argument("--seed", type=int, default=20261224)
    options = parser.parse_args()
    run = partial(failures, options.dimension, options.distance, options.rate, options.seed)
    with ProcessPoolExecutor() as pool:
        failed = np.hstack(list(pool.map(run, range(math.ceil(options.shots / BATCH)))))
    shots = failed.shape[1]
    print(f"{options.dimension}D, L = {options.distance}, p = {options.rate}, {shots} shots")
    for name, row in zip(RULES, failed, strict=True):
        error = 1.96 * (row.mean() * (1 - row.mean()) / shots) ** 0.5
        print(f"  {name}: {row.mean():.4f} ± {error:.4f}")


class _LowestNodeFirst(_SyndromeValidation):
    def priority(self, root: int) -> tuple[int, int, int]:
        size, _, lowest_node = super().priority(root)
        return size, 0, lowest_node


RULES = {
    "uniform": (_SyndromeValidation, _SyndromeValidation.run_uniform),
    "weighted, lowest node first": (_LowestNodeFirst, _LowestNodeFirst.run_weighted),
    "weighted, least recently grown first": (_SyndromeValidation, _SyndromeValidation.run_weighted),
}


def failures(dimension: int, distance: int, rate: float, seed: int, batch: int) -> np.ndarray:
    """Shape (rules, BATCH): which shots each rule fails."""
    assert dimension in (2, 3)
    assert 0 < rate < 1
    code = ToricCode(distance)
    nodes, edges, logicals = code.num_vertices, code.primal_edges, code.logical_x
    # Edges that can fail. The perfect last round adds no data errors of its own.
    noisy = np.ones(len(edges), dtype=bool)
    if dimension == 3:
        layers = distance + 1
        noisy = np.ones(layers * len(edges) + distance * nodes, dtype=bool)
        noisy[distance * len(edges) : layers * len(edges)] = False
        logicals = np.hstack(
            [np.tile(logicals, layers), np.zeros((2, distance * nodes), dtype=np.uint8)]
        )
        edges, nodes = space_time_edges(edges, nodes, layers), layers * nodes
    graph = DecodingGraph(nodes, edges)
    rng = np.random.default_rng([seed, dimension, distance, round(rate * 1e6), batch])
    failed = np.zeros((len(RULES), BATCH), dtype=bool)
    for shot in range(BATCH):
        error = ((rng.random(len(noisy)) < rate) & noisy).astype(np.uint8)
        defects = graph.syndrome_of(error)
        for row, (validation_type, run) in enumerate(RULES.values()):
            validation = validation_type(graph, defects, np.zeros_like(error))
            run(validation, check=False)
            grown = [support == FULLY_GROWN for support in validation.support]
            correction, _ = _peel(graph, grown, defects)
            outcome = evaluate_correction(graph, logicals, error, correction)
            assert outcome.syndrome_consistent
            failed[row, shot] = outcome.logical_failure
    return failed


if __name__ == "__main__":
    main()
