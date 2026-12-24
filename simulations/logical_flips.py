"""Compare the logical-only decoder with full corrections, and with matching, on the same errors.

    uv run python -m simulations.logical_flips     # about 30 seconds

One sector of weighted growth. "Differ" counts shots whose predicted flips are not those of the full
correction, and must be zero. "Peeled" counts shots in which a cluster wrapped around the torus.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from qutric import LogicalUnionFindDecoder
from qutric.experiments import DECODERS, build_problem

BATCH = 500
# Noise model, L, p and shots. The last of each noise model is close to its threshold.
WORKLOADS = [
    ("code_capacity", 17, 0.01, 200_000),
    ("code_capacity", 9, 0.05, 400_000),
    ("code_capacity", 17, 0.05, 400_000),
    ("code_capacity", 17, 0.08, 200_000),
    ("code_capacity", 17, 0.1, 100_000),
    ("phenomenological", 9, 0.01, 100_000),
    ("phenomenological", 9, 0.025, 50_000),
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seed", type=int, default=20261224)
    options = parser.parse_args()
    print("| Noise | L | p | Shots | Full correction | Logical-only | Matching | Differ | Peeled |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    with ProcessPoolExecutor() as pool:
        for noise, distance, rate, shots in WORKLOADS:
            assert shots % BATCH == 0
            jobs = [(noise, distance, rate, options.seed, b) for b in range(shots // BATCH)]
            full, flips, matching, differ, peeled = sum(pool.map(count, jobs, chunksize=4))
            print(
                f"| {noise} | {distance} | {rate:.1%} | {shots:,} | {full / shots:.3%} "
                f"| {flips / shots:.3%} | {matching / shots:.3%} | {differ} "
                f"| {peeled / shots:.2%} |",
                flush=True,
            )


def count(job: tuple) -> np.ndarray:
    """Failures of the full, logical-only and matching decoders, then differing and peeled shots."""
    noise, distance, rate, seed, batch = job
    assert 0 < rate < 1
    problem = build_problem(noise, distance)
    logicals = np.zeros((2, len(problem.edges)), dtype=np.uint8)
    for row, support in zip(logicals, problem.logical_supports, strict=True):
        row[support] = 1
    rng = np.random.default_rng([seed, distance, round(rate * 1e6), batch])
    errors = (rng.random((BATCH, len(problem.edges))) < rate).astype(np.uint8)
    syndromes = problem.syndromes(errors)
    actual = problem.logical_flips(errors)
    full, matching = (
        problem.logical_flips(
            DECODERS[name](problem.node_count, problem.edges).decode_batch(syndromes)
        )
        for name in ("rust_weighted", "pymatching")
    )
    decoder = LogicalUnionFindDecoder(problem.node_count, problem.edges, logicals)
    decoded = [decoder.decode_with_metrics(syndrome) for syndrome in syndromes]
    flips = np.stack([flips for flips, _ in decoded])
    failures = [(p != actual).any(axis=1).sum() for p in (full, flips, matching)]
    peeled = sum(work["peeled_edges"] > 0 for _, work in decoded)
    return np.array([*failures, (flips != full).any(axis=1).sum(), peeled])


if __name__ == "__main__":
    main()
