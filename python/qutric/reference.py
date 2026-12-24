"""Readable reference implementation of the Delfosse-Nickerson union-find decoder.

The decoder works on any graph whose nodes are parity checks and whose edges are independent
error locations, so the 2D toric sectors and the 3D space-time graph use the same code. It has
two stages (arXiv:1709.06218):

1. Syndrome validation grows every odd cluster by half-edges, merging clusters that meet, until
   each cluster holds an even number of defects.
2. Peeling (arXiv:1703.01517) treats the grown edges as an erasure, builds a spanning forest of
   them, and reads the correction off the forest from the leaves inwards.

This module favours clarity over speed. Every choice the paper leaves open is fixed here and
listed in docs/reference-decoder.md, so another implementation can match it bit for bit.
"""

from __future__ import annotations

import heapq
import operator
import sys
import time
from collections.abc import Iterable
from dataclasses import dataclass
from typing import Literal, get_args

import numpy as np
from numpy.typing import ArrayLike

from qutric.lattice import Bits, ToricCode, as_bits

Growth = Literal["weighted", "weighted-edges", "uniform"]
"""Which odd clusters grow: the one with the fewest boundary nodes, the one with the fewest
boundary edges, or all of them. docs/reference-decoder.md defines both counts."""

Forest = Literal["search", "joining"]
"""Which spanning forest of the grown edges is peeled: a breadth-first search through all of them,
or only the edges that joined two clusters while they grew."""

FULLY_GROWN = 2
"""Half-edges in a complete edge."""


class InvariantError(AssertionError):
    """The decoder broke one of its own invariants. This is always a bug."""


class UnsatisfiableSyndromeError(ValueError):
    """No error on the graph produces the syndrome: a connected component has odd parity."""


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise InvariantError(message)


def _vector(name: str, values: Bits, length: int) -> Bits:
    bits = as_bits(values, length)
    if bits.ndim != 1:
        raise ValueError(f"{name} must be one-dimensional, got shape {bits.shape}")
    return bits


class DecodingGraph:
    """An undirected multigraph. Edges are identified by ID, so parallel edges are allowed.

    Sizes are limited to MAX_NODES and MAX_EDGES, the same limits as the Rust decoder.
    """

    MAX_NODES = 2**24
    MAX_EDGES = 2**26

    def __init__(self, node_count: int, edges: ArrayLike) -> None:
        node_count = operator.index(node_count)  # Raises TypeError unless it is an integer.
        if not 1 <= node_count <= self.MAX_NODES:
            raise ValueError(f"node_count must lie in [1, {self.MAX_NODES}], got {node_count}")
        endpoints = np.asarray(edges)
        if endpoints.ndim != 2 or endpoints.shape[1] != 2:
            raise ValueError(f"edges must have shape (edge_count, 2), got {endpoints.shape}")
        if len(endpoints) > self.MAX_EDGES:
            raise ValueError(f"at most {self.MAX_EDGES} edges are allowed, got {len(endpoints)}")
        if not np.issubdtype(endpoints.dtype, np.integer):
            raise ValueError(f"edges must hold integers, got dtype {endpoints.dtype}")
        if endpoints.size and (endpoints.min() < 0 or endpoints.max() >= node_count):
            raise ValueError(f"edge endpoints must lie in [0, {node_count})")
        if np.any(endpoints[:, 0] == endpoints[:, 1]):
            raise ValueError("self-loops are not allowed: they never change a syndrome")

        self.node_count = node_count
        self.edge_count = len(endpoints)
        self.endpoints: list[tuple[int, int]] = [(int(u), int(v)) for u, v in endpoints]
        # Edge IDs around each node, in increasing order.
        self.incident: list[list[int]] = [[] for _ in range(self.node_count)]
        for edge, (u, v) in enumerate(self.endpoints):
            self.incident[u].append(edge)
            self.incident[v].append(edge)

    def other_end(self, edge: int, node: int) -> int:
        u, v = self.endpoints[edge]
        if node == u:
            return v
        if node == v:
            return u
        raise InvariantError(f"edge {edge} does not touch node {node}")

    def syndrome_of(self, error: Bits) -> Bits:
        """Parity of the error edges around each node."""
        bits = _vector("error", error, self.edge_count)
        syndrome = np.zeros(self.node_count, dtype=np.uint8)
        for edge in np.flatnonzero(bits):
            u, v = self.endpoints[edge]
            syndrome[u] ^= 1
            syndrome[v] ^= 1
        return syndrome


@dataclass
class DecodeMetrics:
    """Counters that accumulate over every sector decoded with this object.

    Pass one to a decode call to collect metrics; without one, nothing is timed or counted.
    A cluster here is a connected component holding a defect or an erased edge. Untouched
    single nodes are not counted.
    """

    sectors_decoded: int = 0
    defects: int = 0
    initial_clusters: int = 0
    final_clusters: int = 0
    growth_iterations: int = 0
    """Passes of the growth loop: all odd clusters when uniform, one cluster when weighted."""
    half_edges_grown: int = 0
    merges: int = 0
    """Unions of two distinct components, including absorbed single nodes and erased edges."""
    max_cluster_size: int = 0
    """Largest final cluster, in nodes."""
    peeled_edges: int = 0
    correction_weight: int = 0
    decoding_ns: int = 0
    max_workspace_bytes: int = 0
    """Largest size of the working lists, not counting the Python integers they refer to."""
    logical_successes: int = 0
    logical_failures: int = 0
    inconsistent_corrections: int = 0

    def record_outcome(self, outcome: LogicalOutcome) -> None:
        """Count one shot as exactly one of success, logical failure and decoder bug."""
        self.logical_successes += outcome.success
        self.logical_failures += outcome.logical_failure
        self.inconsistent_corrections += not outcome.syndrome_consistent


@dataclass(frozen=True)
class LogicalOutcome:
    """Whether a correction undid an error, keeping the two ways to go wrong apart."""

    syndrome_consistent: bool
    """False means the residual still violates a check. That is a decoder bug."""
    flips: Bits
    """Overlap parity of the residual with each logical operator. Meaningful if consistent."""

    @property
    def logical_failure(self) -> bool:
        return self.syndrome_consistent and bool(self.flips.any())

    @property
    def success(self) -> bool:
        return self.syndrome_consistent and not self.flips.any()


def evaluate_correction(
    graph: DecodingGraph, logicals: Bits, error: Bits, correction: Bits
) -> LogicalOutcome:
    """Classify the residual ``error XOR correction``.

    ``logicals`` has one 0/1 row per logical operator that anticommutes with this sector's
    errors, with one column per edge. Equal syndromes make the residual a cycle; the overlaps
    decide whether that cycle is a stabilizer or a logical operator.
    """
    residual = _vector("error", error, graph.edge_count) ^ _vector(
        "correction", correction, graph.edge_count
    )
    masks = as_bits(logicals, graph.edge_count)
    if masks.ndim != 2:
        raise ValueError(f"logicals must have shape (count, edges), got {masks.shape}")
    flips = np.bitwise_xor.reduce(masks & residual, axis=1)
    return LogicalOutcome(not graph.syndrome_of(residual).any(), flips)


class _Clusters:
    """Disjoint sets of nodes. Data about a cluster lives at its root and is stale elsewhere."""

    def __init__(self, defects: Bits) -> None:
        node_count = len(defects)
        # Union by size at least doubles a tree when it deepens, so a path from any node to its
        # root visits at most floor(log2(node_count)) + 1 nodes.
        self.path_length_max = node_count.bit_length()
        self.parent = list(range(node_count))
        self.size = [1] * node_count
        self.odd = [bool(bit) for bit in defects]
        self.lowest_node = list(range(node_count))
        self.last_grown = [0] * node_count  # Growth step, or 0 if the cluster never grew.
        # Nodes with at least one incident edge that is not fully grown.
        self.boundary: list[list[int]] = [[] for _ in range(node_count)]

    def find(self, node: int) -> int:
        path: list[int] = []
        for _ in range(self.path_length_max):
            if self.parent[node] == node:
                break
            path.append(node)
            node = self.parent[node]
        else:
            raise InvariantError("a cluster tree is deeper than union by size allows")
        for visited in path:  # Path compression.
            self.parent[visited] = node
        return node

    def union(self, a: int, b: int) -> bool:
        """Merge the clusters of two nodes. Returns False if they were already one cluster."""
        large, small = self.find(a), self.find(b)
        if large == small:
            return False
        if self.size[large] < self.size[small]:  # Union by size.
            large, small = small, large
        _require(self.size[large] >= self.size[small], "union by size picked the smaller root")
        _require(self.lowest_node[large] != self.lowest_node[small], "two clusters share a node")
        self.parent[small] = large
        self.size[large] += self.size[small]
        self.odd[large] ^= self.odd[small]
        self.lowest_node[large] = min(self.lowest_node[large], self.lowest_node[small])
        self.boundary[large].extend(self.boundary[small])
        self.boundary[small] = []
        return True


class _SyndromeValidation:
    """Stage 1: grow and merge clusters until none of them is odd."""

    def __init__(
        self, graph: DecodingGraph, defects: Bits, erasure: Bits, *, count_edges: bool = False
    ) -> None:
        _require(len(defects) == graph.node_count, "one defect bit per node")
        _require(len(erasure) == graph.edge_count, "one erasure bit per edge")
        self.graph = graph
        self.count_edges = count_edges  # Weighted growth compares boundary edges, not nodes.
        self.defects = defects
        self.clusters = _Clusters(defects)
        # Half-edges grown so far on each edge. Erased edges start complete.
        self.support = [FULLY_GROWN if bit else 0 for bit in erasure]
        # Edges that joined two clusters. They form exactly one tree per cluster.
        self.joining = [False] * graph.edge_count
        self.iterations = 0
        self.half_edges_grown = 0
        self.merges = 0
        # Every growth step adds at least one half-edge, and no edge holds more than two.
        self.iterations_max = FULLY_GROWN * graph.edge_count

        self._merge(int(edge) for edge in np.flatnonzero(erasure))
        for node in range(graph.node_count):
            if self._on_boundary(node):
                self.clusters.boundary[self.clusters.find(node)].append(node)

    def _on_boundary(self, node: int) -> bool:
        return any(self.support[edge] < FULLY_GROWN for edge in self.graph.incident[node])

    def _merge(self, completed: Iterable[int]) -> None:
        """Merge the ends of newly completed edges, in increasing ID.

        The order never changes the clusters, but it decides which edges join them.
        """
        for edge in sorted(completed):
            _require(self.support[edge] == FULLY_GROWN, "an incomplete edge cannot merge")
            _require(not self.joining[edge], "an edge joins at most once")
            self.joining[edge] = self.clusters.union(*self.graph.endpoints[edge])
            self.merges += self.joining[edge]

    def odd_roots(self) -> list[int]:
        parent, odd = self.clusters.parent, self.clusters.odd
        return [node for node in range(self.graph.node_count) if parent[node] == node and odd[node]]

    def grow(self, roots: Iterable[int]) -> list[int]:
        """Grow clusters by one half-edge, merge what meets, and return the resulting roots."""
        roots = list(roots)
        _require(len(roots) > 0, "a growth step needs a cluster")
        half_edges_before = self.half_edges_grown
        self.iterations += 1
        completed: list[int] = []
        for root in roots:
            _require(self.clusters.parent[root] == root, "only a root can grow")
            _require(self.clusters.odd[root], "only an odd cluster grows")
            boundary = self.clusters.boundary[root]
            if not boundary:
                raise UnsatisfiableSyndromeError(
                    "a connected component of the graph contains an odd number of defects"
                )
            for node in boundary:
                for edge in self.graph.incident[node]:
                    if self.support[edge] < FULLY_GROWN:
                        self.support[edge] += 1
                        self.half_edges_grown += 1
                        if self.support[edge] == FULLY_GROWN:
                            completed.append(edge)

        _require(self.half_edges_grown > half_edges_before, "a growth step grew nothing")

        # Merging waits until every cluster has grown, so the order of ``roots`` cannot matter.
        self._merge(completed)

        # Every completed edge touches a cluster that grew, so no other boundary can be stale.
        grown = sorted({self.clusters.find(root) for root in roots})
        for root in grown:
            self.clusters.last_grown[root] = self.iterations
            self.clusters.boundary[root] = [
                node for node in self.clusters.boundary[root] if self._on_boundary(node)
            ]
        return grown

    def run_uniform(self, check: bool) -> None:
        """Algorithm 2 of the paper: every odd cluster grows in every round."""
        active = self.odd_roots()
        for _ in range(self.iterations_max + 1):
            if not active:
                return
            active = [root for root in self.grow(active) if self.clusters.odd[root]]
            if check:
                self.check_invariants()
        raise InvariantError("uniform growth did not stop")

    def boundary_size(self, root: int) -> int:
        """Boundary nodes, or the incomplete edges around them.

        An incomplete edge counts once per end in the cluster, however much of it has grown. So
        only growth or a merge changes a cluster's size, and other sizes in the queue stay valid.
        """
        boundary = self.clusters.boundary[root]
        if not self.count_edges:
            return len(boundary)
        return sum(
            self.support[edge] < FULLY_GROWN
            for node in boundary
            for edge in self.graph.incident[node]
        )

    def priority(self, root: int) -> tuple[int, int, int]:
        """Weighted growth picks the smallest: boundary size, last growth step, lowest node."""
        clusters = self.clusters
        return self.boundary_size(root), clusters.last_grown[root], clusters.lowest_node[root]

    def run_weighted(self, check: bool) -> None:
        """Section 5 of the paper: only the odd cluster with the smallest boundary grows.

        The paper leaves ties open, and they decide the accuracy. The least recently grown
        cluster goes first, so equal clusters take turns. Preferring the lowest node instead
        lets one cluster run ahead of its equals and does worse than uniform growth.
        """
        clusters, priority = self.clusters, self.priority
        # Entries are never removed when a cluster changes, so skip the outdated ones.
        queue = [(priority(root), root) for root in self.odd_roots()]
        heapq.heapify(queue)
        # Each growth step queues at most one cluster, the one that grew.
        pops_max = len(queue) + self.iterations_max
        for _ in range(pops_max + 1):
            if not queue:
                return
            key, root = heapq.heappop(queue)
            if clusters.parent[root] != root:
                continue
            if not clusters.odd[root]:
                continue
            if key != priority(root):
                continue
            for grown in self.grow([root]):
                if clusters.odd[grown]:
                    heapq.heappush(queue, (priority(grown), grown))
            if check:
                self.check_invariants()
        raise InvariantError("weighted growth did not stop")

    def check_invariants(self) -> None:
        """Recompute the cluster data from the grown edges alone and compare. O(graph) time."""
        _require(all(0 <= s <= FULLY_GROWN for s in self.support), "edge growth out of range")
        clusters = self.clusters
        seen = [False] * self.graph.node_count
        for start in range(self.graph.node_count):
            if seen[start]:
                continue
            component = self._component(start)
            for node in component:
                _require(not seen[node], "a node belongs to two components")
                seen[node] = True
            root = clusters.find(start)
            _require(
                all(clusters.find(node) == root for node in component),
                "the grown edges join two clusters",
            )
            _require(
                clusters.size[root] == len(component),
                "a cluster is larger than its connected component",
            )
            _require(clusters.lowest_node[root] == start, "wrong lowest node")
            _require(
                clusters.odd[root] == bool(sum(int(self.defects[n]) for n in component) % 2),
                "stored parity differs from the number of defects",
            )
            _require(
                sorted(clusters.boundary[root])
                == sorted(node for node in component if self._on_boundary(node)),
                "stored boundary differs from the recomputed boundary",
            )

    def _component(self, start: int) -> list[int]:
        """The nodes that fully grown edges connect to ``start``, breadth-first."""
        seen = {start}
        component = [start]
        for node in component:  # Grows while iterating, by each node at most once.
            for edge in self.graph.incident[node]:
                neighbour = self.graph.other_end(edge, node)
                if self.support[edge] == FULLY_GROWN and neighbour not in seen:
                    seen.add(neighbour)
                    component.append(neighbour)
        return component


def _peel(graph: DecodingGraph, usable: list[bool], defects: Bits) -> tuple[Bits, int]:
    """Stage 2: find the correction inside the usable edges. Also returns the forest size.

    Every component must hold an even number of defects. The forest is breadth-first from the
    lowest node of each component, taking edges in increasing ID, which fixes the correction.
    """
    _require(len(usable) == graph.edge_count, "one usable flag per edge")
    _require(len(defects) == graph.node_count, "one defect bit per node")
    remaining = [bool(bit) for bit in defects]
    visited = [False] * graph.node_count
    forest: list[tuple[int, int, int]] = []  # (edge, parent, child) in discovery order.
    for start in range(graph.node_count):
        if visited[start]:
            continue
        visited[start] = True
        component = [start]
        for node in component:  # Grows while iterating, by each node at most once.
            for edge in graph.incident[node]:
                child = graph.other_end(edge, node)
                if usable[edge] and not visited[child]:
                    visited[child] = True
                    forest.append((edge, node, child))
                    component.append(child)

    _require(len(forest) < graph.node_count, "a forest has fewer edges than nodes")

    # In reverse discovery order, each child is a leaf of what is left of the forest.
    correction = np.zeros(graph.edge_count, dtype=np.uint8)
    for edge, parent, child in reversed(forest):
        if remaining[child]:
            correction[edge] = 1
            remaining[child] = False
            remaining[parent] = not remaining[parent]
    _require(not any(remaining), "peeling left a defect behind: a cluster was odd")
    return correction, len(forest)


@dataclass(frozen=True)
class SectorDecoding:
    correction: Bits
    """One bit per edge."""
    grown: Bits
    """The fully grown edges, including the erasure. The correction lies inside them."""


def decode_graph(
    graph: DecodingGraph,
    syndrome: Bits,
    erasure: Bits | None = None,
    *,
    growth: Growth = "weighted",
    forest: Forest = "search",
    metrics: DecodeMetrics | None = None,
    check_invariants: bool = False,
) -> SectorDecoding:
    """Decode one syndrome on any graph.

    ``syndrome`` has one bit per node and ``erasure`` one bit per edge. ``check_invariants``
    recomputes all cluster data after every growth step, which is slow. The checks that the
    correction reproduces the syndrome and lies inside the grown edges always run.
    """
    if growth not in get_args(Growth):
        raise ValueError(f"growth must be one of {get_args(Growth)}, got {growth!r}")
    if forest not in get_args(Forest):
        raise ValueError(f"forest must be one of {get_args(Forest)}, got {forest!r}")
    defects = _vector("syndrome", syndrome, graph.node_count)
    erased = (
        np.zeros(graph.edge_count, dtype=np.uint8)
        if erasure is None
        else _vector("erasure", erasure, graph.edge_count)
    )
    started_ns = time.perf_counter_ns() if metrics is not None else 0

    validation = _SyndromeValidation(graph, defects, erased, count_edges=growth == "weighted-edges")
    if check_invariants:
        validation.check_invariants()
    if growth == "uniform":
        validation.run_uniform(check_invariants)
    else:
        validation.run_weighted(check_invariants)
    grown = [support == FULLY_GROWN for support in validation.support]
    usable = validation.joining if forest == "joining" else grown
    correction, peeled_edges = _peel(graph, usable, defects)
    # Each merge removes one component, so both forests span every cluster with this many edges.
    _require(peeled_edges == validation.merges, "the peeled forest does not span the clusters")

    if metrics is not None:
        elapsed_ns = time.perf_counter_ns() - started_ns
        _record(metrics, validation, erased, correction, peeled_edges, elapsed_ns)

    grown_bits = np.array(grown, dtype=np.uint8)
    _require(not np.any(correction & (1 - grown_bits)), "correction leaves the grown edges")
    _require(
        np.array_equal(graph.syndrome_of(correction), defects),
        "correction does not reproduce the syndrome",
    )
    return SectorDecoding(correction, grown_bits)


def _record(
    metrics: DecodeMetrics,
    validation: _SyndromeValidation,
    erased: Bits,
    correction: Bits,
    peeled_edges: int,
    elapsed_ns: int,
) -> None:
    clusters, endpoints = validation.clusters, validation.graph.endpoints
    defects = np.flatnonzero(validation.defects)
    touched = {int(node) for node in defects}
    touched.update(node for edge in np.flatnonzero(erased) for node in endpoints[edge])
    final_roots = {clusters.find(node) for node in touched}
    # Before growth, clusters are the components of the erasure.
    initial = _Clusters(validation.defects)
    for edge in np.flatnonzero(erased):
        initial.union(*endpoints[edge])
    lists = [validation.support, clusters.parent, clusters.size, clusters.odd]
    lists += [clusters.lowest_node, clusters.last_grown, clusters.boundary, *clusters.boundary]

    _require(len(final_roots) <= len(touched), "more clusters than touched nodes")
    _require(elapsed_ns >= 0, "the monotonic clock went backwards")

    metrics.sectors_decoded += 1
    metrics.defects += len(defects)
    metrics.initial_clusters += len({initial.find(node) for node in touched})
    metrics.final_clusters += len(final_roots)
    metrics.growth_iterations += validation.iterations
    metrics.half_edges_grown += validation.half_edges_grown
    metrics.merges += validation.merges
    largest = max((clusters.size[root] for root in final_roots), default=0)
    metrics.max_cluster_size = max(metrics.max_cluster_size, largest)
    metrics.peeled_edges += peeled_edges
    metrics.correction_weight += int(correction.sum())
    metrics.decoding_ns += elapsed_ns
    workspace = sum(sys.getsizeof(working_list) for working_list in lists)
    metrics.max_workspace_bytes = max(metrics.max_workspace_bytes, workspace)


class ReferenceDecoder:
    """Decodes the toric code by running each sector on its own graph.

    Stars and Z errors use the primal graph, plaquettes and X errors the dual graph. Decoding
    them separately ignores that a Y error triggers both, so depolarizing noise is decoded as if
    its X and Z parts were independent. An erased qubit is erased in both sectors.
    """

    def __init__(
        self, distance: int, growth: Growth = "weighted", *, forest: Forest = "search"
    ) -> None:
        if growth not in get_args(Growth):
            raise ValueError(f"growth must be one of {get_args(Growth)}, got {growth!r}")
        if forest not in get_args(Forest):
            raise ValueError(f"forest must be one of {get_args(Forest)}, got {forest!r}")
        self.code = ToricCode(distance)
        self.growth: Growth = growth
        self.forest: Forest = forest
        self.primal = DecodingGraph(self.code.num_vertices, self.code.primal_edges)
        self.dual = DecodingGraph(self.code.num_vertices, self.code.dual_edges)

    def decode(
        self,
        syndrome: Bits,
        erasure: Bits | None = None,
        *,
        metrics: DecodeMetrics | None = None,
        check_invariants: bool = False,
    ) -> Bits:
        """Map a syndrome (2L²) and optional erased qubits (2L²) to a correction (4L²)."""
        checks = _vector("syndrome", syndrome, 2 * self.code.num_vertices)
        stars, plaquettes = np.split(checks, 2)
        x_part, z_part = (
            decode_graph(
                graph,
                defects,
                erasure,
                growth=self.growth,
                forest=self.forest,
                metrics=metrics,
                check_invariants=check_invariants,
            ).correction
            for graph, defects in ((self.dual, plaquettes), (self.primal, stars))
        )
        return np.concatenate([x_part, z_part])

    def decode_batch(
        self,
        syndromes: Bits,
        erasures: Bits | None = None,
        *,
        metrics: DecodeMetrics | None = None,
    ) -> Bits:
        """Decode one shot per row."""
        rows = as_bits(syndromes, 2 * self.code.num_vertices)
        if rows.ndim != 2:
            raise ValueError(f"syndromes must have shape (shots, checks), got {rows.shape}")
        if erasures is not None and np.shape(erasures) != (len(rows), self.code.num_qubits):
            raise ValueError(
                f"erasures must have shape {(len(rows), self.code.num_qubits)}, "
                f"got {np.shape(erasures)}"
            )
        corrections = np.zeros((len(rows), 2 * self.code.num_qubits), dtype=np.uint8)
        for shot, row in enumerate(rows):
            erasure = None if erasures is None else erasures[shot]
            corrections[shot] = self.decode(row, erasure, metrics=metrics)
        return corrections


def evaluate_toric_correction(code: ToricCode, error: Bits, correction: Bits) -> LogicalOutcome:
    """Classify a toric correction. Flips are ordered Z₁, Z₂, X₁, X₂."""
    residual = _vector("error", error, 2 * code.num_qubits) ^ _vector(
        "correction", correction, 2 * code.num_qubits
    )
    return LogicalOutcome(not code.syndrome(residual).any(), code.logical_flips(residual))
