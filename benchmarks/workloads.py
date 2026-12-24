"""Seeded syndromes that every decoder sees unchanged. Layouts: docs/conventions.md."""

import hashlib
import time
from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_array

from qutric import ToricCode
from qutric.experiments import NOISE_MODELS, build_problem

CHUNK_SHOTS = 500


@dataclass(frozen=True)
class Problem:
    """A decoding graph, with matrices from its edges to its nodes and to the logical flips."""

    noise: str
    distance: int
    node_count: int
    edges: np.ndarray
    incidence: csr_array
    logicals: csr_array

    def syndromes(self, errors: np.ndarray) -> np.ndarray:
        return _parities(self.incidence, errors)

    def logical_flips(self, errors: np.ndarray) -> np.ndarray:
        return _parities(self.logicals, errors)


@dataclass(frozen=True)
class Samples:
    syndromes: np.ndarray
    logical_flips: np.ndarray
    error_ns: int
    syndrome_ns: int
    sha256: str


def problem_for(noise: str, distance: int) -> Problem:
    """Code capacity decodes both sectors as one graph: a toric syndrome and correction.

    The faulty-measurement problem is the Z-error sector over L noisy rounds and a perfect one.
    """
    if noise == "phenomenological":
        problem = build_problem(noise, distance)
        logicals = np.zeros((2, len(problem.edges)), dtype=np.uint8)
        for row, support in zip(logicals, problem.logical_supports, strict=True):
            row[support] = 1
        return Problem(
            noise,
            distance,
            problem.node_count,
            problem.edges,
            problem.incidence,
            csr_array(logicals),
        )
    assert noise == "code_capacity"
    code = ToricCode(distance)
    # X errors come first in a correction, but their plaquettes come last in a syndrome.
    edges = np.concatenate([code.dual_edges + code.num_vertices, code.primal_edges])
    logicals = np.zeros((4, len(edges)), dtype=np.uint8)
    logicals[:2, : code.num_qubits] = code.logical_z
    logicals[2:, code.num_qubits :] = code.logical_x
    node_count = 2 * code.num_vertices
    incidence = np.zeros((node_count, len(edges)), dtype=np.uint8)
    incidence[edges.T, np.arange(len(edges))] = 1
    return Problem(noise, distance, node_count, edges, csr_array(incidence), csr_array(logicals))


def sample(problem: Problem, probability: float, shots: int, seed: int) -> Samples:
    """Flip every edge independently with `probability`."""
    assert 0 < probability < 1
    assert shots > 0
    key = [seed, NOISE_MODELS.index(problem.noise), problem.distance, round(probability * 1e9)]
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(key)))
    error_ns = syndrome_ns = 0
    syndromes, flips = [], []
    for first in range(0, shots, CHUNK_SHOTS):
        size = (min(CHUNK_SHOTS, shots - first), len(problem.edges))
        start = time.perf_counter_ns()
        errors = (rng.random(size) < probability).astype(np.uint8)
        sampled = time.perf_counter_ns()
        syndromes.append(problem.syndromes(errors))
        syndrome_ns += time.perf_counter_ns() - sampled
        error_ns += sampled - start
        flips.append(problem.logical_flips(errors))
    joined = np.concatenate(syndromes)
    assert joined.shape == (shots, problem.node_count)
    return Samples(
        syndromes=joined,
        logical_flips=np.concatenate(flips),
        error_ns=error_ns,
        syndrome_ns=syndrome_ns,
        sha256=hashlib.sha256(joined.tobytes()).hexdigest(),
    )


def _parities(matrix: csr_array, bits: np.ndarray) -> np.ndarray:
    assert bits.shape[1] == matrix.shape[1], "one column per edge"
    # Logical supports can exceed 255 edges, so count in 32 bits.
    counts = matrix.astype(np.int32) @ bits.T.astype(np.int32)
    return np.ascontiguousarray((counts & 1).T.astype(np.uint8))
