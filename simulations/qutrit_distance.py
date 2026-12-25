"""Decode every error that the distance guarantees, on one small qutrit code.

    uv run python -m simulations.qutrit_distance --distance 7 --errors 3 --erased 0

Tries s errors with every power on every set of edges, plus t erased edges with every power inside
them, for t + 2s < L. Both sectors must succeed every time.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import cache, partial
from itertools import combinations, product

import numpy as np

from qutric.qutrit.reference import DirectedGraph, decode_graph
from simulations.qutrit_oracle import sector


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--distance", type=int, required=True)
    parser.add_argument("--errors", type=int, required=True)
    parser.add_argument("--erased", type=int, required=True)
    options = parser.parse_args()
    distance, errors, erased = options.distance, options.errors, options.erased
    if errors < 0 or erased < 0 or erased + 2 * errors >= distance:
        parser.error("the distance guarantees nothing unless erased + 2 * errors < distance")
    with ProcessPoolExecutor() as pool:
        for name in "zx":
            check = partial(check_placement, distance, name, errors)
            placements = combinations(range(2 * distance**2), erased + (errors > 0))
            decoded = sum(pool.map(check, placements, chunksize=8))
            print(f"L = {distance}, {name.upper()} errors: {decoded} of {decoded} corrected")


@cache
def _graph(distance: int, name: str) -> DirectedGraph:
    return DirectedGraph(distance**2, sector(distance, name).edges())


def check_placement(distance: int, name: str, errors: int, fixed: tuple[int, ...]) -> int:
    """Decode every error whose lowest wrong edge or erased edges are in `fixed`.

    Returns the number of decodes.
    """
    code, graph = sector(distance, name), _graph(distance, name)
    decoded = 0
    # Any one of the fixed edges can be the lowest wrong edge; the rest are erased.
    for lowest in fixed if errors else (None,):
        erased = [edge for edge in fixed if edge != lowest]
        erasure = np.zeros(graph.edge_count, dtype=np.uint8)
        erasure[erased] = 1
        others = [e for e in range(graph.edge_count) if errors and e > lowest and not erasure[e]]
        for rest in combinations(others, max(errors - 1, 0)):
            wrong = [lowest, *rest] if errors else []
            for powers in product((1, 2), repeat=errors):
                for hidden in product((0, 1, 2), repeat=len(erased)):
                    error = np.zeros(graph.edge_count, dtype=np.uint8)
                    error[wrong] = powers
                    error[erased] = hidden
                    correction = decode_graph(graph, code.syndrome(error), erasure).correction
                    residual = error.astype(np.int64) - correction
                    assert not code.syndrome(residual).any(), (wrong, powers, erased, hidden)
                    assert code.logical_class(residual) == 0, (wrong, powers, erased, hidden)
                    decoded += 1
    return decoded


if __name__ == "__main__":
    main()
