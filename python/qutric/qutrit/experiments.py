"""Monte Carlo logical error rates for qutrit decoders on identical error samples.

The sampling plan, result files and threshold fits are those of `qutric.experiments`. One
experiment decodes the Z errors, which the stars detect. An edge of the decoding graph has power 1
with probability p/2 and power 2 with probability p/2. With `noise = "phenomenological"`, L noisy
rounds whose outcomes shift at the same total rate p are followed by one perfect round.

A shot fails when the residual shifts either logical operator. `dimension` is 3 for every result
about qutrits. The baselines also run at other dimensions, to check them against their papers.
"""

import functools
import hashlib
import time
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
import scipy.sparse

from qutric.experiments import CHUNK_SHOTS, BatchDecoder, Counts, Experiment
from qutric.lattice import space_time_edges
from qutric.qutrit.baselines import (
    ClusteringDecoder,
    MatchingClusteringDecoder,
    MinimumWeightDecoder,
    QldpcUnionFindDecoder,
)
from qutric.qutrit.decoders import QutritGraphUnionFindDecoder
from qutric.qutrit.lattice import QutritToricCode
from qutric.qutrit.reference import DirectedGraph, Forest, Growth, decode_graph

NOISE_MODELS = ("code_capacity", "phenomenological")


@dataclass(frozen=True)
class QutritProblem:
    """The directed graph that detects Z errors, one layer of vertices per measurement round."""

    distance: int
    layers: int
    dimension: int
    edges: np.ndarray
    # Rows are nodes and columns are edges: 1 at the tail of an edge and -1 at its head.
    incidence: scipy.sparse.csr_array
    # Rows are X1 and X2, columns are edges.
    logicals: scipy.sparse.csr_array

    def syndromes(self, errors: np.ndarray) -> np.ndarray:
        return self._products(self.incidence, errors)

    def logical_shifts(self, errors: np.ndarray) -> np.ndarray:
        return self._products(self.logicals, errors)

    def _products(self, matrix: scipy.sparse.csr_array, errors: np.ndarray) -> np.ndarray:
        assert errors.ndim == 2
        assert errors.shape[1] == len(self.edges)
        products = (matrix @ errors.T.astype(np.int32)) % self.dimension
        return np.ascontiguousarray(products.T.astype(np.uint8))


class ReferenceUnionFind:
    """The Python union-find decoder of `docs/qutrit-decoder.md`."""

    def __init__(self, problem: QutritProblem, growth: Growth, forest: Forest) -> None:
        node_count = problem.incidence.shape[0]
        self._graph = DirectedGraph(node_count, problem.edges)
        self._growth: Growth = growth
        self._forest: Forest = forest

    def decode_batch(self, syndromes: np.ndarray) -> np.ndarray:
        rules = {"growth": self._growth, "forest": self._forest}
        return np.stack([decode_graph(self._graph, s, **rules).correction for s in syndromes])


# Each factory takes (problem, p) and returns a BatchDecoder.
DECODERS: dict[str, Callable[[QutritProblem, float], BatchDecoder]] = {
    "rust_weighted": lambda problem, p: QutritGraphUnionFindDecoder(
        problem.incidence.shape[0], problem.edges, growth="weighted"
    ),
    "rust_uniform": lambda problem, p: QutritGraphUnionFindDecoder(
        problem.incidence.shape[0], problem.edges, growth="uniform"
    ),
    "reference_weighted": lambda problem, p: ReferenceUnionFind(problem, "weighted", "joining"),
    "reference_uniform": lambda problem, p: ReferenceUnionFind(problem, "uniform", "joining"),
    "clustering": lambda problem, p: ClusteringDecoder(
        problem.distance, problem.layers, dimension=problem.dimension
    ),
    "clustering_neighbors": lambda problem, p: ClusteringDecoder(
        problem.distance, problem.layers, dimension=problem.dimension, neighbors=True
    ),
    "matching_clustering": lambda problem, p: MatchingClusteringDecoder(
        problem.distance, problem.layers, p=p, dimension=problem.dimension
    ),
    "minimum_weight": lambda problem, p: MinimumWeightDecoder(problem.incidence),
    "qldpc_union_find": lambda problem, p: QldpcUnionFindDecoder(problem.incidence),
}
ANY_DIMENSION = {"clustering", "clustering_neighbors", "matching_clustering"}
"""The decoders that accept a dimension other than 3."""


@dataclass(frozen=True)
class QutritExperiment(Experiment):
    """One configuration file. Every decoder sees the same `shots` errors at each (L, p)."""

    dimension: int

    def __post_init__(self) -> None:
        if self.noise not in NOISE_MODELS:
            raise ValueError(f"noise must be one of {NOISE_MODELS}, got {self.noise!r}")
        known = set(DECODERS) if self.dimension == 3 else ANY_DIMENSION
        if not self.decoders or set(self.decoders) - known:
            raise ValueError(f"decoders must be drawn from {sorted(known)}, got {self.decoders}")
        if not self.distances or min(self.distances) < 2:
            raise ValueError("distances must be at least 2")
        if self.dimension < 2:
            raise ValueError(f"dimension must be at least 2, got {self.dimension}")
        # At this rate every power is equally likely and the syndrome says nothing.
        limit = 1 - 1 / self.dimension
        if not self.probabilities or not all(0 < p < limit for p in self.probabilities):
            raise ValueError(f"probabilities must lie strictly between 0 and {limit:.3f}")
        if self.shots < 1:
            raise ValueError(f"shots must be positive, got {self.shots}")
        if self.seed < 0:
            raise ValueError(f"seed must be non-negative, got {self.seed}")


@functools.lru_cache(maxsize=4)
def build_problem(noise: str, distance: int, dimension: int = 3) -> QutritProblem:
    if noise not in NOISE_MODELS:
        raise ValueError(f"noise must be one of {NOISE_MODELS}, got {noise!r}")
    code = QutritToricCode(distance)
    layers = 1 if noise == "code_capacity" else distance + 1
    edges = space_time_edges(code.primal_edges, code.num_vertices, layers)
    columns = np.arange(len(edges))
    signs = np.repeat(np.array([1, -1], dtype=np.int32), len(edges))
    # Summing duplicates never happens: an edge has two different ends even at L = 2.
    incidence = scipy.sparse.csr_array(
        (signs, (edges.T.ravel(), np.tile(columns, 2))),
        shape=(layers * code.num_vertices, len(edges)),
    )
    # The logical operators act on every layer of space edges and on no time edge.
    space = np.tile(code.logical_x.astype(np.int32), layers)
    time_edges = np.zeros((2, len(edges) - space.shape[1]), dtype=np.int32)
    logicals = scipy.sparse.csr_array(np.concatenate([space, time_edges], axis=1))
    return QutritProblem(distance, layers, dimension, edges, incidence, logicals)


@functools.lru_cache(maxsize=16)
def _build_decoder(name: str, noise: str, distance: int, dimension: int, p: float) -> BatchDecoder:
    return DECODERS[name](build_problem(noise, distance, dimension), p)


def sample_errors(
    problem: QutritProblem, noise: str, p: float, *, seed: int, chunk: int, shots: int
) -> np.ndarray:
    """Independent powers on the edges, one uint8 row per shot."""
    assert 0 <= p <= 1
    assert chunk >= 0
    assert shots >= 1
    key = [seed, NOISE_MODELS.index(noise), problem.dimension, problem.distance]
    rng = np.random.default_rng(np.random.SeedSequence([*key, round(p * 10**9), chunk]))
    shape = (shots, len(problem.edges))
    occurs = rng.random(shape) < p
    return occurs * rng.integers(1, problem.dimension, shape, dtype=np.uint8)


def run_chunk(
    experiment: QutritExperiment, distance: int, p: float, chunk: int
) -> tuple[list[Counts], bytes]:
    """Decode one chunk with every decoder. Returns the counts and the digest of the errors."""
    noise, dimension = experiment.noise, experiment.dimension
    problem = build_problem(noise, distance, dimension)
    shots = min(CHUNK_SHOTS, experiment.shots - chunk * CHUNK_SHOTS)
    assert shots >= 1, "the chunk lies past the last shot"
    errors = sample_errors(problem, noise, p, seed=experiment.seed, chunk=chunk, shots=shots)
    syndromes = problem.syndromes(errors)
    counts = []
    first_failed = None
    for name in experiment.decoders:
        decoder = _build_decoder(name, noise, distance, dimension, p)
        start = time.perf_counter()
        corrections = decoder.decode_batch(syndromes)
        seconds = time.perf_counter() - start
        # NumPy would broadcast a wrong shape without an error.
        assert corrections.shape == errors.shape
        assert corrections.max(initial=0) < dimension
        residual = (errors.astype(np.int16) - corrections) % dimension
        shifted = problem.logical_shifts(residual) != 0
        failed = shifted.any(axis=1)
        if first_failed is None:
            first_failed = failed
        counts.append(
            Counts(
                shots=shots,
                failures=int(failed.sum()),
                failures_logical_1=int(shifted[:, 0].sum()),
                failures_logical_2=int(shifted[:, 1].sum()),
                syndrome_mismatches=int(problem.syndromes(residual).any(axis=1).sum()),
                only_this_failed=int((failed & ~first_failed).sum()),
                only_first_failed=int((first_failed & ~failed).sum()),
                decode_seconds=seconds,
            )
        )
    return counts, hashlib.sha256(errors.tobytes()).digest()
