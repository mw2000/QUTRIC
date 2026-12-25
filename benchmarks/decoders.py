"""The decoders under test, behind one call shape.

A class builds from a `Problem` and offers `decode(syndrome)` and `decode_batch(syndromes)`.
`module` names the library it needs. The suite imports it on its own clock, so that time never
counts as initialization. `output` says what a decode returns.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:  # At run time this import would load the libraries that the suite times.
    from workloads import Problem


class Noop:
    """Returns a fresh zero correction. Shows what the harness itself costs."""

    module = "numpy"
    output = "none"

    def __init__(self, problem: Problem) -> None:
        self._edges = len(problem.edges)

    def decode(self, syndrome: np.ndarray) -> np.ndarray:
        return np.zeros(self._edges, dtype=np.uint8)

    def decode_batch(self, syndromes: np.ndarray) -> np.ndarray:
        return np.zeros((len(syndromes), self._edges), dtype=np.uint8)


class PyMatching:
    """The matching baseline of the threshold experiments, returning the full correction."""

    module = "pymatching"
    output = "correction"

    def __init__(self, problem: Problem) -> None:
        from qutric.baselines import PyMatchingDecoder

        # Time PyMatching's own calls, not the input checks of our adapter around them.
        matching = PyMatchingDecoder(problem.node_count, problem.edges)._matching
        self.decode = matching.decode
        self.decode_batch = matching.decode_batch


class PyMatchingLogicals:
    """The same matching, returning only the predicted logical flips."""

    module = "pymatching"
    output = "logicals"

    def __init__(self, problem: Problem) -> None:
        from pymatching import Matching

        matching = Matching()
        flips = problem.logicals.tocsc()
        for edge, (a, b) in enumerate(problem.edges.tolist()):
            faults = set(flips.indices[flips.indptr[edge] : flips.indptr[edge + 1]].tolist())
            matching.add_edge(a, b, fault_ids=faults, weight=1.0)
        self.decode = matching.decode
        self.decode_batch = matching.decode_batch


class FusionBlossom:
    """Fusion Blossom's serial solver. Its Python interface takes one shot at a time."""

    module = "fusion_blossom"
    output = "correction"

    def __init__(self, problem: Problem) -> None:
        from qutric.baselines import FusionBlossomDecoder

        self.decode_batch = FusionBlossomDecoder(problem.node_count, problem.edges).decode_batch

    def decode(self, syndrome: np.ndarray) -> np.ndarray:
        return self.decode_batch(syndrome[None])[0]


class ReferenceWeighted:
    """The readable Python union-find decoder."""

    module = "qutric.reference"
    output = "correction"
    growth = "weighted"

    def __init__(self, problem: Problem) -> None:
        from qutric.reference import DecodingGraph, ReferenceDecoder, decode_graph

        if problem.noise == "code_capacity":
            decoder = ReferenceDecoder(problem.distance, self.growth)
            self.decode, self.decode_batch = decoder.decode, decoder.decode_batch
            return
        graph = DecodingGraph(problem.node_count, problem.edges)
        self.decode = lambda row: decode_graph(graph, row, growth=self.growth).correction
        self.decode_batch = lambda rows: np.stack([self.decode(row) for row in rows])


class ReferenceUniform(ReferenceWeighted):
    growth = "uniform"


class RustWeighted:
    """The Rust union-find decoder. `reference` is the decoder it must equal bit for bit."""

    module = "qutric._native"
    output = "correction"
    growth = "weighted"
    forest = "search"
    reference = ReferenceWeighted

    def __init__(self, problem: Problem) -> None:
        from qutric import GraphUnionFindDecoder, UnionFindDecoder

        rules = {"growth": self.growth, "forest": self.forest}
        if problem.noise == "code_capacity":
            decoder = UnionFindDecoder(problem.distance, **rules)
        else:
            decoder = GraphUnionFindDecoder(problem.node_count, problem.edges, **rules)
        self.decode, self.decode_batch = decoder.decode, decoder.decode_batch
        self.decode_with_metrics = decoder.decode_with_metrics
        self.workspace_bytes = decoder.workspace_bytes


class RustUniform(RustWeighted):
    growth = "uniform"
    reference = ReferenceUniform


class RustJoining(RustWeighted):
    """Checks `RustJoiningLogicals`. Not timed itself, as `native/` only runs the search forest."""

    forest = "joining"


class RustLogicals:
    """The Rust weighted decoder, returning only the logical flips of its correction."""

    module = "qutric._native"
    output = "logicals"
    corrections = RustWeighted

    def __init__(self, problem: Problem) -> None:
        from qutric import LogicalUnionFindDecoder

        logicals = problem.logicals.toarray()
        decoder = LogicalUnionFindDecoder(
            problem.node_count, problem.edges, logicals, forest=self.corrections.forest
        )
        self.decode, self.decode_batch = decoder.decode, decoder.decode_batch


class RustJoiningLogicals(RustLogicals):
    """The same, for the correction built from the edges that joined clusters."""

    corrections = RustJoining


class QutritClustering:
    """The clustering decoders of Anwar et al. and Watson et al., in our own Rust code."""

    module = "qutric.qutrit.baselines"
    output = "correction"
    neighbors = False

    def __init__(self, problem: Problem) -> None:
        from qutric.qutrit.baselines import ClusteringDecoder

        decoder = ClusteringDecoder(problem.distance, _layers(problem), neighbors=self.neighbors)
        self.decode, self.decode_batch = decoder.decode, decoder.decode_batch


class QutritClusteringNeighbors(QutritClustering):
    """The same, with the rule for cancelling charges that reproduces Anwar et al."""

    neighbors = True


class QutritMatchingClustering:
    """The matching-based clustering decoder of Hutter et al., in our own Rust code."""

    module = "qutric.qutrit.baselines"
    output = "correction"

    def __init__(self, problem: Problem) -> None:
        from qutric.qutrit.baselines import MatchingClusteringDecoder

        layers = _layers(problem)
        decoder = MatchingClusteringDecoder(problem.distance, layers, p=problem.probability)
        self.decode, self.decode_batch = decoder.decode, decoder.decode_batch


class QutritMinimumWeight:
    """An exact minimum-weight correction by integer programming, with SciPy's HiGHS."""

    module = "qutric.qutrit.baselines"
    output = "correction"

    def __init__(self, problem: Problem) -> None:
        from qutric.qutrit.baselines import MinimumWeightDecoder

        decoder = MinimumWeightDecoder(problem.incidence)
        self.decode, self.decode_batch = decoder.decode, decoder.decode_batch


class QutritQldpcUnionFind:
    """The generalized union-find decoder of qLDPC, in pure Python."""

    module = "qldpc.decoders"
    output = "correction"

    def __init__(self, problem: Problem) -> None:
        from qutric.qutrit.baselines import QldpcUnionFindDecoder

        decoder = QldpcUnionFindDecoder(problem.incidence)
        self.decode, self.decode_batch = decoder.decode, decoder.decode_batch


class QutritReference:
    """The readable Python union-find decoder for qutrits."""

    module = "qutric.qutrit.reference"
    output = "correction"

    def __init__(self, problem: Problem) -> None:
        from qutric.qutrit.reference import DirectedGraph, decode_graph

        graph = DirectedGraph(problem.node_count, problem.edges)
        self.decode = lambda row: decode_graph(graph, row).correction
        self.decode_batch = lambda rows: np.stack([self.decode(row) for row in rows])


class QutritRust:
    """The Rust union-find decoder for qutrits. `reference` must equal it trit for trit."""

    module = "qutric._native"
    output = "correction"
    reference = QutritReference

    def __init__(self, problem: Problem) -> None:
        from qutric.qutrit.decoders import QutritGraphUnionFindDecoder

        decoder = QutritGraphUnionFindDecoder(problem.node_count, problem.edges)
        self.decode, self.decode_batch = decoder.decode, decoder.decode_batch
        self.workspace_bytes = decoder.workspace_bytes


class QutritRustLogicals:
    """The same decoder, returning only how the correction shifts the logical operators."""

    module = "qutric._native"
    output = "logicals"
    corrections = QutritRust

    def __init__(self, problem: Problem) -> None:
        from qutric.qutrit.decoders import QutritLogicalUnionFindDecoder

        logicals = problem.logicals.toarray().astype(np.uint8)
        decoder = QutritLogicalUnionFindDecoder(problem.node_count, problem.edges, logicals)
        self.decode, self.decode_batch = decoder.decode, decoder.decode_batch


def _layers(problem: Problem) -> int:
    return problem.node_count // problem.distance**2


QUBIT_DECODERS = {
    "noop": Noop,
    "pymatching": PyMatching,
    "pymatching-logicals": PyMatchingLogicals,
    "fusion-blossom": FusionBlossom,
    "reference-weighted": ReferenceWeighted,
    "reference-uniform": ReferenceUniform,
    "rust-weighted": RustWeighted,
    "rust-uniform": RustUniform,
    "rust-logicals": RustLogicals,
    "rust-joining-logicals": RustJoiningLogicals,
}
QUTRIT_DECODERS = {
    "qutrit-noop": Noop,
    "qutrit-rust": QutritRust,
    "qutrit-rust-logicals": QutritRustLogicals,
    "qutrit-clustering": QutritClustering,
    "qutrit-clustering-neighbors": QutritClusteringNeighbors,
    "qutrit-matching-clustering": QutritMatchingClustering,
    "qutrit-minimum-weight": QutritMinimumWeight,
    "qutrit-qldpc-union-find": QutritQldpcUnionFind,
    "qutrit-reference": QutritReference,
}
DECODERS = QUBIT_DECODERS | QUTRIT_DECODERS
assert all(build.output in ("none", "correction", "logicals") for build in DECODERS.values())
