"""The Rust union-find decoders.

The qutrit classes, at the end, take the same arguments as the qubit ones and grow clusters in the
same order. Their charges are 0, 1 or 2 and add up modulo 3, and their default forest is "joining".
Import them from `qutric.qutrit.decoders`. What follows describes the qubit classes.

Syndromes, erasures and corrections are uint8 arrays of 0s and 1s, laid out as in
docs/conventions.md. Bool inputs are accepted too. A wrong dtype raises TypeError. A wrong shape, a
value other than 0 and 1, or a syndrome that no error can produce raises ValueError.

`growth` picks which odd cluster grows next:
- "weighted" (default): the one with the fewest boundary nodes.
- "weighted-edges": the one with the fewest boundary edges, summed over its nodes, so an incomplete
  edge with both ends in the cluster counts twice.
- "uniform": all of them, in rounds.

`forest` picks the spanning tree of each cluster that becomes the correction, not how clusters grow:
- "search" (default): breadth-first over all grown edges, from the lowest node.
- "joining": only the edges that joined two clusters as they grew.

Corrections are deterministic and bit-identical to `qutric.reference`, or to
`qutric.qutrit.reference` for qutrits.

A decoder allocates its working memory once. Threads may share a decoder, but its decodes then run
one at a time, so give each thread its own. `decode_batch` releases the GIL: do not write to its
inputs while it runs.
"""

from typing import Literal, TypedDict

import numpy as np
from numpy.typing import NDArray

Bits = NDArray[np.uint8] | NDArray[np.bool_]
Growth = Literal["weighted", "weighted-edges", "uniform"]
Forest = Literal["search", "joining"]

__version__: str

class DecodeMetrics(TypedDict):
    """Work done by one decode. The toric decoder adds its two sectors together."""

    defects: int
    odd_clusters: int
    """Before growth, with erased edges merged."""
    final_clusters: int
    """Clusters that hold a defect when growth ends. 0 if a logical decode did not peel."""
    growth_iterations: int
    """Single-cluster steps when weighted, rounds when uniform."""
    half_edges_grown: int
    merges: int
    max_cluster_size: int
    """Largest cluster in nodes, a maximum over sectors. 0 without defects or erased edges."""
    peeled_edges: int
    """Spanning-forest edges in clusters that hold a defect."""
    decoding_ns: int
    """Excludes input checks and Python overhead."""

class UnionFindDecoder:
    """Toric code with perfect syndrome measurement. Decodes the two sectors separately."""

    def __init__(
        self, distance: int, *, growth: Growth = "weighted", forest: Forest = "search"
    ) -> None:
        """`distance` is from 2 to 1024."""

    @property
    def distance(self) -> int: ...
    @property
    def workspace_bytes(self) -> int:
        """Working memory in bytes, excluding the graphs."""

    def decode(self, syndrome: Bits, erasure: Bits | None = None) -> NDArray[np.uint8]:
        """Map a syndrome (2L²) and optional erased qubits (2L²) to a correction (4L²)."""

    def decode_with_metrics(
        self, syndrome: Bits, erasure: Bits | None = None
    ) -> tuple[NDArray[np.uint8], DecodeMetrics]:
        """Like `decode`, and also count and time the work."""

    def decode_batch(self, syndromes: Bits, erasures: Bits | None = None) -> NDArray[np.uint8]:
        """Decode one shot per row: (shots, 2L²) and optional (shots, 2L²) to (shots, 4L²)."""

class GraphUnionFindDecoder:
    """One sector on any graph, such as `space_time_edges` or a graph from a Stim error model.

    Every edge counts as equally likely: there are no edge weights and no open-boundary nodes.
    """

    def __init__(
        self,
        node_count: int,
        edges: NDArray[np.int64],
        *,
        growth: Growth = "weighted",
        forest: Forest = "search",
    ) -> None:
        """`edges` has shape (edge_count, 2). Parallel edges are allowed and self-loops are not.

        The limits are 2**24 nodes and 2**26 edges.
        """

    @property
    def node_count(self) -> int: ...
    @property
    def edge_count(self) -> int: ...
    @property
    def workspace_bytes(self) -> int:
        """Working memory in bytes, excluding the graph."""

    def decode(self, syndrome: Bits, erasure: Bits | None = None) -> NDArray[np.uint8]:
        """Map a syndrome (nodes) and optional erased edges (edges) to a correction (edges)."""

    def decode_with_metrics(
        self, syndrome: Bits, erasure: Bits | None = None
    ) -> tuple[NDArray[np.uint8], DecodeMetrics]:
        """Like `decode`, and also count and time the work."""

    def decode_batch(self, syndromes: Bits, erasures: Bits | None = None) -> NDArray[np.uint8]:
        """Decode one shot per row: (shots, nodes) and optional (shots, edges) to (shots, edges)."""

class LogicalUnionFindDecoder:
    """Predicts logical flips without a correction, faster than `GraphUnionFindDecoder`.

    The result always equals the logical flips of that decoder's correction. It peels only when a
    cluster wraps around a logical operator, where corrections inside the cluster disagree, and
    never with `forest="joining"`.
    """

    def __init__(
        self,
        node_count: int,
        edges: NDArray[np.int64],
        logicals: Bits,
        *,
        growth: Growth = "weighted",
        forest: Forest = "search",
    ) -> None:
        """`logicals` has shape (count, edge_count): 1 where an edge flips one. At most 8 rows."""

    @property
    def node_count(self) -> int: ...
    @property
    def edge_count(self) -> int: ...
    @property
    def workspace_bytes(self) -> int:
        """Working memory in bytes, excluding the graph."""

    def decode(self, syndrome: Bits, erasure: Bits | None = None) -> NDArray[np.uint8]:
        """Map a syndrome (nodes) and optional erased edges (edges) to flips (count)."""

    def decode_with_metrics(
        self, syndrome: Bits, erasure: Bits | None = None
    ) -> tuple[NDArray[np.uint8], DecodeMetrics]:
        """Like `decode`, and also count and time the work. `peeled_edges` is 0 unless it peeled."""

    def decode_batch(self, syndromes: Bits, erasures: Bits | None = None) -> NDArray[np.uint8]:
        """Decode one shot per row: (shots, nodes) and optional (shots, edges) to (shots, count)."""

Trits = NDArray[np.uint8]

class QutritDecodeMetrics(TypedDict):
    """The counters of `DecodeMetrics`. A qutrit cluster is charged or neutral, not odd or even."""

    defects: int
    """Checks with charge 1 or 2."""
    charged_clusters: int
    """Before growth, with erased edges merged."""
    final_clusters: int
    growth_iterations: int
    half_edges_grown: int
    merges: int
    max_cluster_size: int
    peeled_edges: int
    decoding_ns: int

class QutritUnionFindDecoder:
    """Qutrit toric code with perfect syndrome measurement. Decodes the two sectors separately.

    Array layouts and signs are in docs/qutrit-conventions.md.
    """

    def __init__(
        self, distance: int, *, growth: Growth = "weighted", forest: Forest = "joining"
    ) -> None:
        """`distance` is from 2 to 1024."""

    @property
    def distance(self) -> int: ...
    @property
    def workspace_bytes(self) -> int:
        """Working memory in bytes, excluding the graphs."""

    def decode(self, syndrome: Trits, erasure: Bits | None = None) -> Trits:
        """Map charges (2L²) and optional erased edges (2L², 0 or 1) to a correction (4L²)."""

    def decode_with_metrics(
        self, syndrome: Trits, erasure: Bits | None = None
    ) -> tuple[Trits, QutritDecodeMetrics]:
        """Like `decode`, and also count and time the work."""

    def decode_batch(self, syndromes: Trits, erasures: Bits | None = None) -> Trits:
        """Decode one shot per row: (shots, 2L²) and optional (shots, 2L²) to (shots, 4L²)."""

class QutritGraphUnionFindDecoder:
    """One qutrit sector on any directed graph, such as `space_time_edges`.

    Every edge counts as equally likely: there are no edge weights and no open-boundary nodes.
    """

    def __init__(
        self,
        node_count: int,
        edges: NDArray[np.int64],
        *,
        growth: Growth = "weighted",
        forest: Forest = "joining",
    ) -> None:
        """`edges` has shape (edge_count, 2), with one (tail, head) per row.

        Power k on an edge adds k to the charge of its tail and -k to that of its head. Parallel
        edges are allowed and self-loops are not. The limits are 2**24 nodes and 2**26 edges.
        """

    @property
    def node_count(self) -> int: ...
    @property
    def edge_count(self) -> int: ...
    @property
    def workspace_bytes(self) -> int:
        """Working memory in bytes, excluding the graph."""

    def decode(self, syndrome: Trits, erasure: Bits | None = None) -> Trits:
        """Map charges (nodes) and optional erased edges (edges, 0 or 1) to powers (edges)."""

    def decode_with_metrics(
        self, syndrome: Trits, erasure: Bits | None = None
    ) -> tuple[Trits, QutritDecodeMetrics]:
        """Like `decode`, and also count and time the work."""

    def decode_batch(self, syndromes: Trits, erasures: Bits | None = None) -> Trits:
        """Decode one shot per row: (shots, nodes) and optional (shots, edges) to (shots, edges)."""

class QutritLogicalUnionFindDecoder:
    """Predicts logical shifts without writing a correction.

    The result always equals `logicals @ correction % 3` for the correction of
    `QutritGraphUnionFindDecoder`. It never peels with `forest="joining"`, and with "search" only
    when a cluster wraps around a logical operator.
    """

    def __init__(
        self,
        node_count: int,
        edges: NDArray[np.int64],
        logicals: Trits,
        *,
        growth: Growth = "weighted",
        forest: Forest = "joining",
    ) -> None:
        """`logicals` has shape (count, edge_count): how far power 1 on an edge shifts each one.

        At most 4 rows, with entries 0, 1 or 2.
        """

    @property
    def node_count(self) -> int: ...
    @property
    def edge_count(self) -> int: ...
    @property
    def workspace_bytes(self) -> int:
        """Working memory in bytes, excluding the graph."""

    def decode(self, syndrome: Trits, erasure: Bits | None = None) -> Trits:
        """Map charges (nodes) and optional erased edges (edges, 0 or 1) to shifts (count)."""

    def decode_with_metrics(
        self, syndrome: Trits, erasure: Bits | None = None
    ) -> tuple[Trits, QutritDecodeMetrics]:
        """Like `decode`, and also count and time the work. `peeled_edges` is 0 unless it peeled."""

    def decode_batch(self, syndromes: Trits, erasures: Bits | None = None) -> Trits:
        """Decode one shot per row: (shots, nodes) and optional (shots, edges) to (shots, count)."""
