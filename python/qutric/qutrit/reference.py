"""Readable reference implementation of a union-find decoder for qutrits.

It works on any directed graph. A node is a check and holds a charge, its syndrome modulo 3. An
edge is an error location that holds a power, 0, 1 or 2. Power m on the edge (tail, head) adds +m
to the charge of the tail and -m to the charge of the head. The toric sectors and their space-time
graphs all have this form.

1. Growth: every cluster whose charges do not sum to 0 modulo 3 grows by half-edges and merges with
   the clusters it meets, until all clusters are neutral.
2. Peeling: a spanning forest of each cluster carries the charges from its leaves to its root. The
   charge that crosses an edge fixes the power of the correction there.

This module favours clarity over speed. docs/qutrit-decoder.md lists every rule and tie-break, so
another implementation can match it bit for bit.
"""

from __future__ import annotations

import heapq
from collections.abc import Iterable
from dataclasses import dataclass
from typing import get_args

import numpy as np

from qutric.lattice import Bits, as_bits
from qutric.qutrit.lattice import QutritToricCode, Trits, as_trits
from qutric.reference import (
    FULLY_GROWN,
    DecodingGraph,
    Forest,
    Growth,
    InvariantError,
    UnsatisfiableSyndromeError,
    _require,
)


def _vector(name: str, values: Trits, length: int) -> Trits:
    trits = as_trits(values, length)
    if trits.ndim != 1:
        raise ValueError(f"{name} must be one-dimensional, got shape {trits.shape}")
    return trits


class DirectedGraph(DecodingGraph):
    """A multigraph with edges (tail, head). Edges are identified by ID, so any may be parallel."""

    def syndrome_of(self, error: Trits) -> Trits:
        """The charge of each node: powers leaving it minus powers entering it, modulo 3."""
        powers = _vector("error", error, self.edge_count)
        charges = [0] * self.node_count
        for edge in np.flatnonzero(powers):
            tail, head = self.endpoints[edge]
            charges[tail] += int(powers[edge])
            charges[head] -= int(powers[edge])
        return np.array([charge % 3 for charge in charges], dtype=np.uint8)


class _Clusters:
    """Disjoint sets of nodes. Data about a cluster lives at its root and is stale elsewhere."""

    def __init__(self, charges: Trits) -> None:
        node_count = len(charges)
        # Union by size at least doubles a tree when it deepens, so a path from any node to its
        # root visits at most floor(log2(node_count)) + 1 nodes.
        self.path_length_max = node_count.bit_length()
        self.parent = list(range(node_count))
        self.size = [1] * node_count
        self.charge = [int(charge) for charge in charges]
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
        self.parent[small] = large
        self.size[large] += self.size[small]
        self.charge[large] = (self.charge[large] + self.charge[small]) % 3
        self.lowest_node[large] = min(self.lowest_node[large], self.lowest_node[small])
        self.boundary[large].extend(self.boundary[small])
        self.boundary[small] = []
        return True


class _ClusterGrowth:
    """Stage 1: grow and merge clusters until each one is neutral."""

    def __init__(self, graph: DirectedGraph, charges: Trits, erasure: Bits, growth: Growth) -> None:
        self.graph = graph
        self.growth = growth
        self.clusters = _Clusters(charges)
        # Half-edges grown so far on each edge. Erased edges start complete.
        self.support = [FULLY_GROWN if bit else 0 for bit in erasure]
        # Edges that joined two clusters. They form exactly one tree per cluster.
        self.joining = [False] * graph.edge_count
        self.step = 0
        # Every growth step adds at least one half-edge, and no edge holds more than two.
        self.steps_max = FULLY_GROWN * graph.edge_count

        self._merge(int(edge) for edge in np.flatnonzero(erasure))
        for node in range(graph.node_count):
            if self._on_boundary(node):
                self.clusters.boundary[self.clusters.find(node)].append(node)

    def run(self) -> None:
        charge, parent = self.clusters.charge, self.clusters.parent
        charged = [n for n in range(self.graph.node_count) if parent[n] == n and charge[n]]
        if self.growth == "uniform":
            self._run_uniform(charged)
        else:
            self._run_weighted(charged)

    def _run_uniform(self, charged: list[int]) -> None:
        """Every charged cluster grows in every step."""
        for _ in range(self.steps_max + 1):
            if not charged:
                return
            charged = self._grow(charged)
        raise InvariantError("uniform growth did not stop")

    def _run_weighted(self, charged: list[int]) -> None:
        """Only the charged cluster with the smallest boundary grows in each step."""
        # Entries are never removed when a cluster changes, so skip the outdated ones.
        queue = [(self._priority(root), root) for root in charged]
        heapq.heapify(queue)
        # Each growth step queues at most one cluster, the one that grew.
        pops_max = len(queue) + self.steps_max
        for _ in range(pops_max + 1):
            if not queue:
                return
            priority, root = heapq.heappop(queue)
            if self.clusters.parent[root] != root or not self.clusters.charge[root]:
                continue
            if priority != self._priority(root):
                continue
            for grown in self._grow([root]):
                heapq.heappush(queue, (self._priority(grown), grown))
        raise InvariantError("weighted growth did not stop")

    def _priority(self, root: int) -> tuple[int, int, int]:
        """The smallest grows first: boundary size, last growth step, lowest node.

        An incomplete edge counts once per end in the cluster, however much of it has grown. So
        only growth or a merge changes a priority, and the others in the queue stay valid.
        """
        clusters, boundary = self.clusters, self.clusters.boundary[root]
        size = len(boundary)
        if self.growth == "weighted-edges":
            size = sum(
                self.support[edge] < FULLY_GROWN
                for node in boundary
                for edge in self.graph.incident[node]
            )
        return size, clusters.last_grown[root], clusters.lowest_node[root]

    def _grow(self, roots: list[int]) -> list[int]:
        """Grow clusters by one half-edge, merge what meets, and return the ones still charged."""
        clusters = self.clusters
        self.step += 1
        completed: list[int] = []
        for root in roots:
            _require(clusters.parent[root] == root, "only a root can grow")
            _require(clusters.charge[root] != 0, "only a charged cluster grows")
            if not clusters.boundary[root]:
                raise UnsatisfiableSyndromeError(
                    "the charges of a connected component do not sum to 0 modulo 3"
                )
            for node in clusters.boundary[root]:
                for edge in self.graph.incident[node]:
                    if self.support[edge] < FULLY_GROWN:
                        self.support[edge] += 1
                        if self.support[edge] == FULLY_GROWN:
                            completed.append(edge)

        # Merging waits until every cluster has grown, so the order of `roots` cannot matter.
        self._merge(completed)

        # Every completed edge touches a cluster that grew, so no other boundary can be stale.
        grown = sorted({clusters.find(root) for root in roots})
        for root in grown:
            clusters.last_grown[root] = self.step
            clusters.boundary[root] = [n for n in clusters.boundary[root] if self._on_boundary(n)]
        return [root for root in grown if clusters.charge[root]]

    def _merge(self, completed: Iterable[int]) -> None:
        """Merge the ends of newly completed edges, in increasing ID.

        The order never changes the clusters, but it decides which edges join them.
        """
        for edge in sorted(completed):
            _require(self.support[edge] == FULLY_GROWN, "an incomplete edge cannot merge")
            self.joining[edge] = self.clusters.union(*self.graph.endpoints[edge])

    def _on_boundary(self, node: int) -> bool:
        return any(self.support[edge] < FULLY_GROWN for edge in self.graph.incident[node])


def _peel(graph: DirectedGraph, usable: list[bool], charges: Trits) -> Trits:
    """Stage 2: carry every charge to the root of its tree, along usable edges.

    The forest is breadth-first from the lowest node of each component, taking edges in increasing
    ID, which fixes the correction.
    """
    remaining = [int(charge) for charge in charges]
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

    # In reverse discovery order, each child is a leaf of what is left of the forest.
    correction = np.zeros(graph.edge_count, dtype=np.uint8)
    for edge, parent, child in reversed(forest):
        charge = remaining[child]
        tail, _ = graph.endpoints[edge]
        # The edge must explain the whole charge of the leaf. Its other end then takes the
        # opposite charge, so the parent is left to explain the sum.
        correction[edge] = charge if child == tail else -charge % 3
        remaining[child] = 0
        remaining[parent] = (remaining[parent] + charge) % 3
    _require(not any(remaining), "peeling left a charge behind: a cluster was not neutral")
    return correction


@dataclass(frozen=True)
class SectorDecoding:
    correction: Trits
    """One power per edge."""
    grown: Bits
    """The fully grown edges, including the erasure. The correction lies inside them."""


def _check_options(growth: Growth, forest: Forest) -> None:
    if growth not in get_args(Growth):
        raise ValueError(f"growth must be one of {get_args(Growth)}, got {growth!r}")
    if forest not in get_args(Forest):
        raise ValueError(f"forest must be one of {get_args(Forest)}, got {forest!r}")


def decode_graph(
    graph: DirectedGraph,
    syndrome: Trits,
    erasure: Bits | None = None,
    *,
    growth: Growth = "weighted",
    forest: Forest = "joining",
) -> SectorDecoding:
    """Decode one syndrome on any directed graph.

    `syndrome` has one charge per node and `erasure` one bit per edge. The checks that the
    correction reproduces the syndrome and lies inside the grown edges always run.
    """
    _check_options(growth, forest)
    charges = _vector("syndrome", syndrome, graph.node_count)
    erased = np.zeros(graph.edge_count, dtype=np.uint8)
    if erasure is not None:
        erased = as_bits(erasure, graph.edge_count)
        if erased.ndim != 1:
            raise ValueError(f"erasure must be one-dimensional, got shape {erased.shape}")

    clusters = _ClusterGrowth(graph, charges, erased, growth)
    clusters.run()
    grown = [support == FULLY_GROWN for support in clusters.support]
    correction = _peel(graph, clusters.joining if forest == "joining" else grown, charges)

    grown_bits = np.array(grown, dtype=np.uint8)
    _require(not np.any(correction[grown_bits == 0]), "correction leaves the grown edges")
    _require(
        np.array_equal(graph.syndrome_of(correction), charges),
        "correction does not reproduce the syndrome",
    )
    return SectorDecoding(correction, grown_bits)


class ReferenceDecoder:
    """Decodes the qutrit toric code by running each sector on its own graph.

    Star charges and Z powers use the primal graph, plaquette charges and X powers the dual graph.
    Decoding them separately ignores that one depolarizing error can trigger both. An erased qutrit
    is erased in both sectors.
    """

    def __init__(
        self, distance: int, growth: Growth = "weighted", *, forest: Forest = "joining"
    ) -> None:
        _check_options(growth, forest)
        self.code = QutritToricCode(distance)
        self.growth: Growth = growth
        self.forest: Forest = forest
        self.primal = DirectedGraph(self.code.num_vertices, self.code.primal_edges)
        self.dual = DirectedGraph(self.code.num_vertices, self.code.dual_edges)

    def decode(self, syndrome: Trits, erasure: Bits | None = None) -> Trits:
        """Map a syndrome (2L²) and optional erased qutrits (2L²) to a correction (4L²)."""
        charges = _vector("syndrome", syndrome, 2 * self.code.num_vertices)
        stars, plaquettes = np.split(charges, 2)
        x_powers, z_powers = (
            decode_graph(graph, sector, erasure, growth=self.growth, forest=self.forest).correction
            for graph, sector in ((self.dual, plaquettes), (self.primal, stars))
        )
        return np.concatenate([x_powers, z_powers])

    def decode_batch(self, syndromes: Trits, erasures: Bits | None = None) -> Trits:
        """Decode one shot per row."""
        rows = as_trits(syndromes, 2 * self.code.num_vertices)
        if rows.ndim != 2:
            raise ValueError(f"syndromes must have shape (shots, checks), got {rows.shape}")
        expected = (len(rows), self.code.num_qutrits)
        if erasures is not None and np.shape(erasures) != expected:
            raise ValueError(f"erasures must have shape {expected}, got {np.shape(erasures)}")
        corrections = np.zeros((len(rows), 2 * self.code.num_qutrits), dtype=np.uint8)
        for shot, row in enumerate(rows):
            corrections[shot] = self.decode(row, None if erasures is None else erasures[shot])
        return corrections
