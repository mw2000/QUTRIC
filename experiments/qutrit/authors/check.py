"""Check that the adapters hand the decoders what their authors meant.

    uv run --with qldpc==0.5.1 --with cvxpy==1.9.3 experiments/qutrit/authors/check.py

1. Every decoder corrects every single error, for both powers and both noise models.
2. ttc-simulator fails as often on our samples as its authors report for theirs.
3. The integer programs and ours find corrections of the same weight.

A swapped sign, a wrong edge or a wrong unit of p would break one of these. Exits with an error
if any check fails.
"""

import json

import numpy as np
from decoders import FOLDER, OTHER_AUTHORS

from qutric.qutrit.experiments import DECODERS, build_problem, sample_errors

SEED = 1
ONLY_PERFECT = {"qtop_renormalization", "ttc_greedy"}
"""Decoders written for a flat lattice, which cannot take repeated measurement."""


def main() -> None:
    check_single_errors()
    check_ttc_rates()
    check_weights()


def check_single_errors() -> None:
    for name in [*OTHER_AUTHORS, "qldpc_union_find"]:
        for noise in ["code_capacity", "phenomenological"][: 1 if name in ONLY_PERFECT else 2]:
            for distance in (3, 4):
                problem = build_problem(noise, distance)
                identity = np.eye(len(problem.edges), dtype=np.uint8)
                errors = np.concatenate([identity, 2 * identity])
                failures, mismatches = decode(name, noise, distance, 0.05, errors)[:2]
                print(f"{name}, {noise}, L={distance}: {failures} of {len(errors)} failed")
                assert mismatches == 0
                assert failures == 0


def check_ttc_rates() -> None:
    published = json.loads((FOLDER / "ttc-simulator/results/gauntlet-2026-06-09.json").read_text())
    trials = published["qec"]["trialsPerPoint"]
    chi_squared, points = 0.0, 0
    for distance, rates in published["qec"]["rates"]["3"].items():
        for p, theirs in rates.items():
            problem = build_problem("code_capacity", int(distance))
            shots = {"seed": SEED, "chunk": 0, "shots": trials}
            errors = sample_errors(problem, "code_capacity", float(p), **shots)
            failures = decode("ttc_greedy", "code_capacity", int(distance), float(p), errors)[0]
            ours, pooled = failures / trials, (failures / trials + theirs) / 2
            chi_squared += (ours - theirs) ** 2 / (2 * pooled * (1 - pooled) / trials)
            points += 1
    print(f"ttc_greedy against its published rates: chi2 = {chi_squared:.1f} for {points} points")
    # The 99.9% quantile of chi squared, by the Wilson-Hilferty approximation.
    assert chi_squared < points * (1 - 2 / (9 * points) + 3.09 * (2 / (9 * points)) ** 0.5) ** 3


def check_weights() -> None:
    problem = build_problem("code_capacity", 5)
    shots = {"seed": SEED, "chunk": 0, "shots": 200}
    errors = sample_errors(problem, "code_capacity", 0.11, **shots)
    names = ["minimum_weight", "qldpc_integer_program", "spencer_integer_program", "bp_osd"]
    weights = {name: decode(name, "code_capacity", 5, 0.11, errors)[2] for name in names}
    lightest = weights["minimum_weight"]
    for name, found in weights.items():
        heavier = int((found > lightest).sum())
        print(f"{name}: {heavier} of {len(errors)} corrections heavier than the minimum")
        assert np.all(found >= lightest)
        assert name == "bp_osd" or heavier == 0


def decode(
    name: str, noise: str, distance: int, p: float, errors: np.ndarray
) -> tuple[int, int, np.ndarray]:
    """Logical failures, corrections that leave a syndrome, and the weight of each correction."""
    problem = build_problem(noise, distance)
    corrections = DECODERS[name](problem, p).decode_batch(problem.syndromes(errors))
    residual = (errors.astype(np.int16) - corrections) % 3
    mismatched = problem.syndromes(residual).any(axis=1)
    failed = problem.logical_shifts(residual).any(axis=1) | mismatched
    return int(failed.sum()), int(mismatched.sum()), (corrections > 0).sum(axis=1)


if __name__ == "__main__":
    main()
