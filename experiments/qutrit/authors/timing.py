"""Time every decoder on the same syndromes, one at a time on one core.

    uv run --with qldpc==0.5.1 --with cvxpy==1.9.3 experiments/qutrit/authors/timing.py

Writes results/timing.json. The clock covers decoding alone: decoders in other processes time
themselves, without start-up, building the graph, or passing files. Slow decoders decode fewer of
the shots, always the first ones. Run it on an idle machine.
"""

import json
import os
import statistics
import sys
import time
from pathlib import Path

import decoders  # noqa: F401  (Registers the decoders.)
import numpy as np

from qutric.qutrit.experiments import DECODERS, QutritProblem, build_problem, sample_errors

sys.path.append(str(Path(__file__).parents[3] / "benchmarks"))
import machine

SEED = 20_261_225
REPEATS = 5
# The upper limit keeps a repeat of the fastest decoder above 10 ms, so that jitter averages out.
SHOTS_MIN, SHOTS_MAX = 20, 50_000
SECONDS_PER_REPEAT = 1.0
FAST = ["rust_weighted", "reference_weighted", "clustering", "bridgeman_clustering", "bp_osd"]
FLAT = [*FAST, "bp_osd_order_0", "ttc_greedy"]
WORKLOADS = [
    ("code_capacity", 5, [*FLAT, "qldpc_union_find", "qtop_renormalization"]),
    ("code_capacity", 9, [*FLAT, "qldpc_union_find", "qtop_renormalization"]),
    ("code_capacity", 13, [*FLAT, "qldpc_union_find", "qtop_renormalization"]),
    ("code_capacity", 25, FLAT),
    ("phenomenological", 5, [*FAST, "bp_osd_order_0", "qldpc_union_find"]),
    ("phenomenological", 9, [*FAST, "bp_osd_order_0"]),
]
INTEGER_PROGRAMS = ["qldpc_integer_program", "spencer_integer_program"]
PROBABILITIES = {"code_capacity": [0.05, 0.11], "phenomenological": [0.01, 0.03]}


def main() -> None:
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})  # Child processes and BLAS threads inherit it.
    results = []
    for noise, distance, names in WORKLOADS:
        small = noise == "code_capacity" and distance == 5
        for p in PROBABILITIES[noise]:
            problem = build_problem(noise, distance)
            errors = sample_errors(problem, noise, p, seed=SEED, chunk=0, shots=SHOTS_MAX)
            syndromes = problem.syndromes(errors)
            for name in [*names, *(INTEGER_PROGRAMS if small else [])]:
                row = {"noise": noise, "distance": distance, "p": p, "decoder": name}
                row |= measure(name, problem, p, syndromes)
                results.append(row)
                print(row, flush=True)
    report = {"seed": SEED, "machine": machine.describe(), "results": results}
    path = Path(__file__).parent / "results/timing.json"
    path.write_text(json.dumps(report, indent=2) + "\n")


def measure(name: str, problem: QutritProblem, p: float, syndromes: np.ndarray) -> dict:
    decoder = DECODERS[name](problem, p)
    # The first batch also compiles qLDPC's field arithmetic, so its time does not count.
    decode_seconds(decoder, syndromes[:SHOTS_MIN])
    trial = decode_seconds(decoder, syndromes[:SHOTS_MIN]) / SHOTS_MIN
    shots = int(np.clip(SECONDS_PER_REPEAT / trial, SHOTS_MIN, SHOTS_MAX))
    seconds = [decode_seconds(decoder, syndromes[:shots]) for _ in range(REPEATS)]
    microseconds = [1e6 * value / shots for value in seconds]
    return {
        "shots": shots,
        "microseconds": statistics.median(microseconds),
        "microseconds_range": [min(microseconds), max(microseconds)],
    }


def decode_seconds(decoder: object, syndromes: np.ndarray) -> float:
    start = time.perf_counter()
    decoder.decode_batch(syndromes)
    elapsed = time.perf_counter() - start
    return getattr(decoder, "seconds", elapsed)


if __name__ == "__main__":
    main()
