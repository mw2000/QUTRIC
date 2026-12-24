"""Seeded error samples that every decoder sees unchanged. Layouts: docs/conventions.md."""

import hashlib
import time
from dataclasses import dataclass

import numpy as np

from qutric import ToricCode


@dataclass(frozen=True)
class Samples:
    syndromes: np.ndarray
    logical_flips: np.ndarray
    error_ns: int
    syndrome_ns: int
    sha256: str


def sample(code: ToricCode, probability: float, shots: int, seed: int) -> Samples:
    """Flip X and Z independently on every qubit, each with `probability`."""
    entropy = [seed, code.distance, round(probability * 1e9)]
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(entropy)))
    start = time.perf_counter_ns()
    errors = (rng.random((shots, 2 * code.num_qubits)) < probability).astype(np.uint8)
    sampled = time.perf_counter_ns()
    syndromes = np.ascontiguousarray(code.syndrome(errors))
    extracted = time.perf_counter_ns()
    return Samples(
        syndromes=syndromes,
        logical_flips=code.logical_flips(errors),
        error_ns=sampled - start,
        syndrome_ns=extracted - sampled,
        sha256=hashlib.sha256(syndromes.tobytes()).hexdigest(),
    )
