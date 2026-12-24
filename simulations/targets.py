"""Adapters that give every decoder the signatures the simulator calls.

    toric(distance, syndrome, erasure or None) -> correction
    graph(num_nodes, edges, syndrome, erasure or None) -> one bit per edge

Syndromes and corrections use the layouts in docs/conventions.md. This is the
only file in `simulations/` that may know a decoder's API.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from functools import cache

import numpy as np
import pymatching

from qutric import GraphUnionFindDecoder, UnionFindDecoder
from qutric.reference import DecodingGraph, Growth, ReferenceDecoder, decode_graph
from simulations.oracle import sector
from simulations.simulator import Decode
from simulations.spacetime import DecodeGraph


@dataclass(frozen=True)
class Target:
    toric: Decode
    graph: DecodeGraph


def _pymatching() -> Target:
    """Minimum-weight matching on the oracle's own matrices, so it shares no QUTRIC code."""

    @cache
    def without_erasure(distance: int, name: str) -> pymatching.Matching:
        return pymatching.Matching(sector(distance, name).checks)

    def matching(distance: int, name: str, erasure: np.ndarray | None) -> pymatching.Matching:
        if erasure is None:
            return without_erasure(distance, name)
        return pymatching.Matching(sector(distance, name).checks, weights=1.0 - erasure)

    def toric(distance: int, syndrome: np.ndarray, erasure: np.ndarray | None) -> np.ndarray:
        stars, plaquettes = np.split(syndrome, 2)
        x_part = matching(distance, "x", erasure).decode(plaquettes)
        z_part = matching(distance, "z", erasure).decode(stars)
        return np.concatenate([x_part, z_part]).astype(np.uint8)

    def graph(
        num_nodes: int, edges: np.ndarray, syndrome: np.ndarray, erasure: np.ndarray | None
    ) -> np.ndarray:
        weights = np.ones(len(edges)) if erasure is None else 1.0 - erasure
        matching = pymatching.Matching()
        for edge, (first, second) in enumerate(edges.tolist()):
            matching.add_edge(
                first,
                second,
                fault_ids=edge,
                weight=weights[edge],
                merge_strategy="smallest-weight",
            )
        # Merged parallel edges can hide the highest edge ID.
        matching.ensure_num_fault_ids(len(edges))
        return matching.decode(syndrome).astype(np.uint8)

    return Target(toric, graph)


def _reference(growth: Growth) -> Target:
    decoder = cache(ReferenceDecoder)

    def toric(distance: int, syndrome: np.ndarray, erasure: np.ndarray | None) -> np.ndarray:
        return decoder(distance, growth).decode(syndrome, erasure)

    def graph(
        num_nodes: int, edges: np.ndarray, syndrome: np.ndarray, erasure: np.ndarray | None
    ) -> np.ndarray:
        return decode_graph(
            DecodingGraph(num_nodes, edges), syndrome, erasure, growth=growth
        ).correction

    return Target(toric, graph)


def _rust(growth: Growth) -> Target:
    decoder = cache(UnionFindDecoder)

    def toric(distance: int, syndrome: np.ndarray, erasure: np.ndarray | None) -> np.ndarray:
        return decoder(distance, growth=growth).decode(syndrome, erasure)

    def graph(
        num_nodes: int, edges: np.ndarray, syndrome: np.ndarray, erasure: np.ndarray | None
    ) -> np.ndarray:
        return GraphUnionFindDecoder(num_nodes, edges, growth=growth).decode(syndrome, erasure)

    return Target(toric, graph)


def _identical(growth: Growth) -> Target:
    """Runs both implementations, which promise equal corrections, and raises if one bit differs."""
    rust, reference = _rust(growth), _reference(growth)

    def compared(first: np.ndarray, second: np.ndarray) -> np.ndarray:
        if not np.array_equal(first, second):
            bits = np.flatnonzero(first != second).tolist()
            raise AssertionError(f"Rust and Python corrections differ at bits {bits}")
        return first

    return Target(
        lambda *inputs: compared(rust.toric(*inputs), reference.toric(*inputs)),
        lambda *inputs: compared(rust.graph(*inputs), reference.graph(*inputs)),
    )


TARGETS: dict[str, Callable[[], Target]] = {
    "pymatching": _pymatching,
    "reference": lambda: _reference("weighted"),
    "reference-weighted-edges": lambda: _reference("weighted-edges"),
    "reference-uniform": lambda: _reference("uniform"),
    "rust": lambda: _rust("weighted"),
    "rust-weighted-edges": lambda: _rust("weighted-edges"),
    "rust-uniform": lambda: _rust("uniform"),
    "rust-vs-reference": lambda: _identical("weighted"),
    "rust-vs-reference-weighted-edges": lambda: _identical("weighted-edges"),
    "rust-vs-reference-uniform": lambda: _identical("uniform"),
}

# QUTRIC's public decoder classes, called directly to test how they treat bad input.
DECODERS = {"reference": ReferenceDecoder, "rust": UnionFindDecoder}
