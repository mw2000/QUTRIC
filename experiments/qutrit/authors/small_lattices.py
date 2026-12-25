"""Why does qLDPC's union-find fail less often than ours on the smallest lattices?

    uv run --with qldpc==0.5.1 experiments/qutrit/authors/small_lattices.py

qLDPC solves for corrections inside the grown region and returns the lightest of the solutions it
gets. This runs it again with every solution counted as equally heavy, so that it returns the first
one. At L = 3 the failure rates are exact: each decoder decodes every syndrome, and all 3**18 errors
are counted. Larger lattices are sampled. Writes results/small-lattices.json.
"""

import json
import os
import sys
from pathlib import Path

os.environ["NUMBA_NUM_THREADS"] = "1"  # For the reason in run.py.

import numpy as np

from qutric.qutrit.baselines import QldpcUnionFindDecoder
from qutric.qutrit.experiments import DECODERS, QutritProblem, build_problem, sample_errors

sys.path.append(str(Path(__file__).parents[3]))
from simulations.qutrit_exact_rates import count_errors, failures, probabilities
from simulations.qutrit_oracle import sector

SEED = 20_261_225
CHUNKS = 200
CHUNK_SHOTS = 500
PROBABILITY = 0.05
EXACT_PROBABILITIES = (0.001, 0.01, 0.03, 0.05, 0.07, 0.09, 0.11, 0.13)


def main() -> None:
    exact = exact_rows()
    sampled = [row for distance in (3, 4, 5, 7) for row in sampled_rows(distance)]
    report = {"seed": SEED, "exact": exact, "sampled": sampled}
    path = Path(__file__).parent / "results/small-lattices.json"
    path.write_text(json.dumps(report, indent=2) + "\n")


def build_decoders(problem: QutritProblem) -> dict:
    first_solution = QldpcUnionFindDecoder(problem.incidence)
    first_solution._decoder.get_weight = lambda _: 0
    return {
        "rust_weighted": DECODERS["rust_weighted"](problem, PROBABILITY),
        "clustering": DECODERS["clustering"](problem, PROBABILITY),
        "qldpc_union_find": QldpcUnionFindDecoder(problem.incidence),
        "qldpc_first_solution": first_solution,
    }


def exact_rows() -> list[dict]:
    """The exact failure rate at L = 3 with perfect measurement."""
    distance = 3
    problem = build_problem("code_capacity", distance)
    code, counts = sector(distance, "z"), count_errors(distance, "z")
    assert np.array_equal(code.checks % 3, problem.incidence.toarray() % 3)
    checks, qutrits = code.checks.shape
    place = 3 ** np.arange(checks)
    syndromes = (np.arange(3**checks)[:, None] // place % 3).astype(np.uint8)
    syndromes = syndromes[syndromes.sum(axis=1) % 3 == 0]
    by_rate = [probabilities(qutrits, p) for p in EXACT_PROBABILITIES]
    rates = [1 - float((counts @ p).max(axis=1).sum()) for p in by_rate]
    rows = [{"decoder": "optimal", "rates": dict(zip(EXACT_PROBABILITIES, rates, strict=True))}]
    for name, decoder in build_decoders(problem).items():
        corrections = decoder.decode_batch(syndromes)
        assert np.array_equal(problem.syndromes(corrections), syndromes)
        classes = {
            int(syndrome @ place): code.logical_class(correction)
            for syndrome, correction in zip(syndromes, corrections, strict=True)
        }
        failed = failures(counts, classes)
        rates = [float(failed @ p) for p in by_rate]
        row = {"decoder": name, "rates": dict(zip(EXACT_PROBABILITIES, rates, strict=True))}
        row["failures_by_weight"] = failed[:4].tolist()
        rows.append(row)
        print(row, flush=True)
    return rows


def sampled_rows(distance: int) -> list[dict]:
    problem = build_problem("code_capacity", distance)
    plan = {"seed": SEED, "shots": CHUNK_SHOTS}
    chunks = [
        sample_errors(problem, "code_capacity", PROBABILITY, chunk=chunk, **plan)
        for chunk in range(CHUNKS)
    ]
    errors = np.concatenate(chunks)
    rows = []
    for name, decoder in build_decoders(problem).items():
        corrections = decoder.decode_batch(problem.syndromes(errors))
        residual = (errors.astype(np.int16) - corrections) % 3
        assert not problem.syndromes(residual).any()
        failed = problem.logical_shifts(residual).any(axis=1)
        row = {"distance": distance, "p": PROBABILITY, "decoder": name, "shots": len(errors)}
        row["failures"] = int(failed.sum())
        row["mean_correction_weight"] = round(float((corrections > 0).sum(axis=1).mean()), 4)
        rows.append(row)
        print(row, flush=True)
    return rows


if __name__ == "__main__":
    main()
