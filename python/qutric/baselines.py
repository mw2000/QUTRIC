"""Minimum-weight perfect matching baselines on the same graphs the union-find decoders use.

Both decoders take a graph as `node_count` and an `(edges, 2)` endpoint array indexed by edge ID,
and turn a batch of syndromes into a batch of corrections. Every edge has equal weight, which is
exact for independent errors of one rate: a minimum-weight correction is then a most likely error.
"""

import numpy as np

# Fusion Blossom requires even integer weights.
_FUSION_WEIGHT = 2


def _check_graph(node_count: int, edges: np.ndarray) -> np.ndarray:
    edges = np.asarray(edges)
    if edges.ndim != 2 or edges.shape[1] != 2:
        raise ValueError(f"edges must be an integer (edges, 2) array, got {edges.shape}")
    if not np.issubdtype(edges.dtype, np.integer):
        raise ValueError(f"edges must hold integers, got dtype {edges.dtype}")
    if edges.size and (edges.min() < 0 or edges.max() >= node_count):
        raise ValueError(f"edge endpoints must lie in [0, {node_count})")
    return edges


def _check_syndromes(node_count: int, syndromes: np.ndarray) -> np.ndarray:
    syndromes = np.asarray(syndromes)
    if syndromes.ndim != 2 or syndromes.shape[1] != node_count:
        raise ValueError(
            f"syndromes must be a uint8 (shots, {node_count}) array, got {syndromes.shape}"
        )
    if syndromes.dtype != np.uint8:
        raise ValueError(f"syndromes must be uint8, got dtype {syndromes.dtype}")
    if syndromes.size and syndromes.max() > 1:
        raise ValueError("syndrome values must be 0 or 1")
    return syndromes


def _unique_edge_ids(edges: np.ndarray) -> np.ndarray:
    """The lowest edge ID between each pair of nodes.

    At L = 2 two edges can join the same nodes. With equal weights either is a minimum-weight
    choice, so matching needs only one of them.
    """
    assert edges.ndim == 2
    assert edges.shape[1] == 2
    _, first = np.unique(np.sort(edges, axis=1), axis=0, return_index=True)
    return np.sort(first)


class PyMatchingDecoder:
    """MWPM with PyMatching 2 (sparse blossom)."""

    def __init__(self, node_count: int, edges: np.ndarray) -> None:
        import pymatching

        edges = _check_graph(node_count, edges)
        self._node_count = node_count
        self._edge_count = len(edges)
        self._matching = pymatching.Matching()
        for edge in _unique_edge_ids(edges).tolist():
            start, end = edges[edge].tolist()
            self._matching.add_edge(start, end, fault_ids=edge, weight=1.0)
        self._matching.ensure_num_fault_ids(self._edge_count)

    def decode_batch(self, syndromes: np.ndarray) -> np.ndarray:
        return self._matching.decode_batch(_check_syndromes(self._node_count, syndromes))


class FusionBlossomDecoder:
    """MWPM with Fusion Blossom's serial solver, one shot at a time."""

    def __init__(self, node_count: int, edges: np.ndarray) -> None:
        import fusion_blossom

        edges = _check_graph(node_count, edges)
        self._node_count = node_count
        self._edge_count = len(edges)
        self._edge_ids = _unique_edge_ids(edges)
        weighted = [(*edges[edge].tolist(), _FUSION_WEIGHT) for edge in self._edge_ids]
        self._pattern = fusion_blossom.SyndromePattern
        self._solver = fusion_blossom.SolverSerial(
            fusion_blossom.SolverInitializer(node_count, weighted, [])
        )

    def decode_batch(self, syndromes: np.ndarray) -> np.ndarray:
        syndromes = _check_syndromes(self._node_count, syndromes)
        corrections = np.zeros((len(syndromes), self._edge_count), dtype=np.uint8)
        for shot, syndrome in enumerate(syndromes):
            self._solver.solve(self._pattern(np.flatnonzero(syndrome).tolist()))
            corrections[shot, self._edge_ids[self._solver.subgraph()]] = 1
            self._solver.clear()
        return corrections
