"""Exact logical failure rates of small codes, with no sampling.

    uv run python -m simulations.exact_rates --max-distance 4

Counts every error of one sector by syndrome, logical class and weight, then decodes every
syndrome once. The result is the exact failure probability under independent errors, next to
the best rate any decoder can reach. Distance 4 covers 2**32 errors and 2**15 syndromes.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import numpy as np
import pymatching

from qutric.reference import DecodingGraph, decode_graph
from simulations.oracle import Exhaustive, sector, unpack_syndrome

RATES = (0.01, 0.05, 0.10)


def count_errors(distance: int, name: str) -> Exhaustive:
    """Add one qubit at a time, so the work grows with the syndromes and not the errors."""
    code = sector(distance, name)
    checks, qubits = distance**2, 2 * distance**2
    # State: syndrome bits, then two class bits.
    states = np.arange(2 ** (checks + 2))
    masks = (1 << np.arange(checks + 2)) @ np.vstack([code.checks, code.logicals])
    counts = np.zeros((len(states), qubits + 1), dtype=np.int64)
    counts[0, 0] = 1
    for mask in masks:
        with_error = counts[states ^ mask]
        counts[:, 1:] += with_error[:, :-1]
    assert counts.sum() == 2**qubits
    return Exhaustive(counts.reshape(4, -1, qubits + 1).transpose(1, 0, 2))


def union_find_class(distance: int, name: str, growth: str, value: int) -> int:
    code = sector(distance, name)
    correction = decode_graph(
        _graph(distance, name), unpack_syndrome(value, distance), growth=growth
    )
    return code.logical_class(correction.correction)


_graphs: dict[tuple[int, str], DecodingGraph] = {}


def _graph(distance: int, name: str) -> DecodingGraph:
    """The oracle's checks as a graph, so the numbering here is independent of lattice.py."""
    if (distance, name) not in _graphs:
        edges = [np.flatnonzero(column) for column in sector(distance, name).checks.T]
        _graphs[distance, name] = DecodingGraph(distance**2, np.array(edges))
    return _graphs[distance, name]


def report(distance: int, name: str, pool: ProcessPoolExecutor) -> None:
    code, table = sector(distance, name), count_errors(distance, name)
    syndromes = table.syndromes()
    assert len(syndromes) == 2 ** (distance**2 - 1)

    chosen = {}
    for growth in ("uniform", "weighted"):
        classify = partial(union_find_class, distance, name, growth)
        chosen[f"union-find, {growth}"] = list(pool.map(classify, syndromes, chunksize=64))
    matching = pymatching.Matching(code.checks)
    chosen["matching"] = [
        code.logical_class(matching.decode(unpack_syndrome(value, distance))) for value in syndromes
    ]

    optimal = [table.optimal_failure_rate(p) for p in RATES]
    print(
        f"| {distance} | {name.upper()} | optimal | | "
        + " | ".join(f"{r:.3e}" for r in optimal)
        + " |"
    )
    for decoder, classes in chosen.items():
        by_syndrome = np.zeros(2 ** (distance**2), dtype=np.int64)
        by_syndrome[syndromes] = classes
        corrected = table.counts[syndromes, by_syndrome[syndromes]].sum(axis=0)
        failures = table.counts.sum(axis=(0, 1)) - corrected
        lightest = int(np.flatnonzero(failures)[0])
        assert 2 * lightest >= distance, f"{decoder} fails on an error of weight {lightest}"
        rates = [table.failure_rate(by_syndrome, p) for p in RATES]
        assert all(rate >= best - 1e-12 for rate, best in zip(rates, optimal, strict=True))
        label = f"| {distance} | {name.upper()} | {decoder} | {failures[lightest]} of weight "
        print(f"{label}{lightest} | " + " | ".join(f"{r:.3e}" for r in rates) + " |")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--max-distance", type=int, choices=(2, 3, 4), default=4)
    arguments = parser.parse_args()
    print(
        "| L | Errors | Decoder | Lightest failures | "
        + " | ".join(f"p = {p}" for p in RATES)
        + " |"
    )
    print("| --- | --- | --- | --- | " + " | ".join("---" for _ in RATES) + " |")
    with ProcessPoolExecutor() as pool:
        for distance in range(2, arguments.max_distance + 1):
            for name in "zx":
                report(distance, name, pool)


if __name__ == "__main__":
    main()
