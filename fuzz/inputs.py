"""Decoder inputs that no error model would produce, valid and invalid.

Valid inputs may use any syndrome with an even number of defects per sector and
any erasure pattern, related or not. The only thing to check is that the
correction explains the syndrome, because no true error exists to compare with.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator

import numpy as np

from simulations.simulator import Random


def _uniform(rng: Random, distance: int) -> np.ndarray:
    """Any density from empty to full."""
    return rng.uniform(distance**2) < rng.uniform(1)[0]


def _full(rng: Random, distance: int) -> np.ndarray:
    return np.ones(distance**2, dtype=bool)


def _checkerboard(rng: Random, distance: int) -> np.ndarray:
    """Every cluster collides with four others in the same growth step."""
    return np.add.outer(np.arange(distance), np.arange(distance)).ravel() % 2 == 0


def _far_pair(rng: Random, distance: int) -> np.ndarray:
    """Two defects half a torus apart, so clusters grow as large as they can."""
    row, col = rng.below(distance), rng.below(distance)
    defects = np.zeros((distance, distance), dtype=bool)
    defects[row, col] = True
    defects[(row + distance // 2) % distance, (col + distance // 2) % distance] = True
    return defects.ravel()


def _doubling_gaps(rng: Random, distance: int) -> np.ndarray:
    """Defects on one line with gaps 1, 2, 4, ...: each merge leaves an odd cluster."""
    defects = np.zeros((distance, distance), dtype=bool)
    # The columns are 0, 1, 3, 7, ..., one less than each power of two.
    for exponent in range(distance.bit_length()):
        column = 2**exponent - 1
        assert column < distance
        defects[0, column] = True
    return (defects if rng.below(2) else defects.T).ravel()


def _seam(rng: Random, distance: int) -> np.ndarray:
    """Defects only in the first and last rows and columns, next to the wraparound."""
    defects = (rng.uniform(distance**2) < 0.5).reshape(distance, distance)
    defects[1:-1, 1:-1] = False
    return defects.ravel()


DEFECTS: tuple[Callable[[Random, int], np.ndarray], ...] = (
    _uniform,
    _full,
    _checkerboard,
    _far_pair,
    _doubling_gaps,
    _seam,
)


def _erasure(rng: Random, distance: int) -> np.ndarray | None:
    qubits = 2 * distance**2
    kind = rng.below(5)
    if kind == 0:
        return None
    if kind == 1:
        return np.ones(qubits, dtype=np.uint8)
    if kind == 2:  # One full row of horizontal edges: a noncontractible loop.
        row = rng.below(distance)
        return (np.arange(qubits) // distance == row).astype(np.uint8)
    if kind == 3:  # Every horizontal edge: many loops, no connection between rows.
        return (np.arange(qubits) < distance**2).astype(np.uint8)
    return (rng.uniform(qubits) < rng.uniform(1)[0]).astype(np.uint8)


def valid_input(distance: int, seed: int) -> tuple[np.ndarray, np.ndarray | None]:
    rng = Random(seed, distance)
    sectors = []
    for _ in range(2):
        defects = DEFECTS[rng.below(len(DEFECTS))](rng, distance)
        if defects.sum() % 2:
            defects[rng.below(len(defects))] ^= True
        assert defects.shape == (distance**2,)
        assert defects.sum() % 2 == 0, "an odd sector has no solution"
        sectors.append(defects)
    return np.concatenate(sectors).astype(np.uint8), _erasure(rng, distance)


def invalid_syndromes(distance: int) -> Iterator[tuple[str, object]]:
    """Inputs that must raise. Silently casting any of them corrupts a result."""
    size = 2 * distance**2
    good = np.zeros(size, dtype=np.uint8)

    def pair(first: float, second: float, dtype: type[np.generic]) -> np.ndarray:
        syndrome = np.zeros(size, dtype=dtype)
        syndrome[0], syndrome[1] = first, second
        return syndrome

    yield "one star defect", pair(1, 0, np.uint8)
    yield "one plaquette defect", pair(1, 0, np.uint8)[::-1].copy()
    split = good.copy()
    split[[0, -1]] = 1
    yield "one defect in each sector", split
    yield "value 2", pair(2, 0, np.uint8)
    yield "value 255", pair(255, 1, np.uint8)
    yield "value 256, which wraps to 0", pair(256, 0, np.int64)
    yield "value 257, which wraps to 1", pair(257, 1, np.int64)
    yield "value -1", pair(-1, 1, np.int64)
    yield "value 0.5", pair(0.5, 0.5, np.float64)
    yield "value NaN", pair(np.nan, 0, np.float64)
    yield "one element short", good[:-1]
    yield "one element long", np.zeros(size + 1, dtype=np.uint8)
    yield "empty", good[:0]
    yield "one sector only", good[: distance**2]
    yield "two dimensions", good.reshape(2, -1)
    yield "zero dimensions", np.uint8(0)
    yield "None", None
    yield "text", "0" * size


INVALID_DISTANCES = (-1, 0, 1, 2**31, 2**32 + 3, 2**63, 2.5, "3", None)


def equivalent_layouts(syndrome: np.ndarray) -> Iterator[tuple[str, np.ndarray]]:
    """The same uint8 values in memory layouts that a raw pointer would misread."""
    yield "strided", np.repeat(syndrome, 2)[::2]
    yield "reversed stride", syndrome[::-1].copy()[::-1]
    yield "unaligned offset", np.concatenate([[7], syndrome]).astype(np.uint8)[1:]
    frozen = syndrome.copy()
    frozen.setflags(write=False)
    yield "read-only", frozen


def invalid_graphs() -> Iterator[tuple[str, object, object]]:
    """(label, node count, edges) that every general-graph decoder must refuse."""
    path = np.array([[0, 1], [1, 2]], dtype=np.int64)
    yield "negative node count", -1, path
    yield "node count over 64 bits", 2**64, path
    yield "fractional node count", 2.5, path
    yield "endpoint equal to the node count", 2, path
    yield "negative endpoint", 3, path - 1
    yield "endpoint that wraps to 0 in 32 bits", 3, path + np.array([[0, 0], [0, 2**32 - 2]])
    yield "smallest 64-bit endpoint", 3, np.full((1, 2), [np.iinfo(np.int64).min, 0])
    yield "self-loop", 3, np.array([[0, 1], [2, 2]])
    yield "three endpoints", 3, np.array([[0, 1, 2]])
    yield "flat edge list", 3, path.ravel()
    yield "three dimensions", 3, path[None]
    yield "fractional endpoints", 3, path.astype(np.float64)
    yield "text", 3, "01"
    yield "None", 3, None
