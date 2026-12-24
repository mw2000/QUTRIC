"""The L x L toric code over GF(2). `docs/conventions.md` defines every numbering used here."""

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from numpy.typing import NDArray

Bits = NDArray[np.uint8]
Ids = NDArray[np.int64]

MAX_DISTANCE = 1024
"""Largest accepted distance: about two million data qubits."""


@dataclass(frozen=True)
class ToricCode:
    """Lattice, stabilizers and logical operators of the distance-L toric code.

    Arrays are built on first use, cached, and read-only. `star_matrix` and `plaquette_matrix` are
    dense, 2L⁴ bytes each, and meant for checks on small codes. Everything else grows as L².
    """

    distance: int

    def __post_init__(self) -> None:
        if isinstance(self.distance, bool) or not isinstance(self.distance, int):
            raise TypeError(f"distance must be an int, got {type(self.distance).__name__}")
        if self.distance < 2:
            raise ValueError(f"distance must be at least 2, got {self.distance}")
        if self.distance > MAX_DISTANCE:
            raise ValueError(f"distance must be at most {MAX_DISTANCE}, got {self.distance}")

    @property
    def num_qubits(self) -> int:
        """Data qubits, one per edge: 2L²."""
        return 2 * self.distance**2

    @property
    def num_vertices(self) -> int:
        """Vertices, and equally plaquettes: L²."""
        return self.distance**2

    def node(self, row: int, col: int) -> int:
        """ID of vertex (row, col), and of plaquette (row, col). Coordinates wrap."""
        size = self.distance
        return (row % size) * size + col % size

    def horizontal_edge(self, row: int, col: int) -> int:
        """ID of the edge from vertex (row, col) to vertex (row, col + 1)."""
        return self.node(row, col)

    def vertical_edge(self, row: int, col: int) -> int:
        """ID of the edge from vertex (row, col) to vertex (row + 1, col)."""
        return self.num_vertices + self.node(row, col)

    @cached_property
    def star_qubits(self) -> Ids:
        """Shape (L², 4): qubits of each X-type star, ordered north, west, east, south."""
        h, v = self.horizontal_edge, self.vertical_edge
        return _frozen([(v(r - 1, c), h(r, c - 1), h(r, c), v(r, c)) for r, c in self._cells()])

    @cached_property
    def plaquette_qubits(self) -> Ids:
        """Shape (L², 4): qubits of each Z-type plaquette, ordered north, west, east, south."""
        h, v = self.horizontal_edge, self.vertical_edge
        return _frozen([(h(r, c), v(r, c), v(r, c + 1), h(r + 1, c)) for r, c in self._cells()])

    @cached_property
    def primal_edges(self) -> Ids:
        """Shape (2L², 2): the two vertices joined by each edge. Z errors live on this graph."""
        node = self.node
        horizontal = [(node(r, c), node(r, c + 1)) for r, c in self._cells()]
        vertical = [(node(r, c), node(r + 1, c)) for r, c in self._cells()]
        assert len(horizontal) + len(vertical) == self.num_qubits
        return _frozen(horizontal + vertical)

    @cached_property
    def dual_edges(self) -> Ids:
        """Shape (2L², 2): the two plaquettes separated by each edge. X errors live here."""
        node = self.node
        horizontal = [(node(r, c), node(r - 1, c)) for r, c in self._cells()]
        vertical = [(node(r, c), node(r, c - 1)) for r, c in self._cells()]
        assert len(horizontal) + len(vertical) == self.num_qubits
        return _frozen(horizontal + vertical)

    @cached_property
    def star_matrix(self) -> Bits:
        """H_X, shape (L², 2L²): star supports. Its product with a Z error is the star syndrome."""
        return _incidence(self.star_qubits, self.num_qubits)

    @cached_property
    def plaquette_matrix(self) -> Bits:
        """H_Z, shape (L², 2L²): plaquette supports. Detects X errors."""
        return _incidence(self.plaquette_qubits, self.num_qubits)

    @cached_property
    def logical_z(self) -> Bits:
        """Shape (2, 2L²): supports of Z₁ (horizontal loop) and Z₂ (vertical loop)."""
        return _incidence(self._logical_z_qubits, self.num_qubits)

    @cached_property
    def logical_x(self) -> Bits:
        """Shape (2, 2L²): supports of X₁ and X₂. X_i anticommutes with Z_i only."""
        return _incidence(self._logical_x_qubits, self.num_qubits)

    def syndrome(self, error: Bits) -> Bits:
        """Map errors `(..., 4L²)` (X bits, then Z bits) to syndromes `(..., 2L²)` (stars first)."""
        x_error, z_error = self._split(error)
        return np.concatenate(
            [_parity(z_error, self.star_qubits), _parity(x_error, self.plaquette_qubits)], axis=-1
        )

    def logical_flips(self, error: Bits) -> Bits:
        """Map errors `(..., 4L²)` to the logicals they flip, `(..., 4)`, ordered Z₁, Z₂, X₁, X₂.

        Invariant under multiplying the error by stabilizers. For an error with a nonzero syndrome
        the value depends on the chosen logical representatives, so compare it only between errors
        that share a syndrome.
        """
        x_error, z_error = self._split(error)
        return np.concatenate(
            [_parity(x_error, self._logical_z_qubits), _parity(z_error, self._logical_x_qubits)],
            axis=-1,
        )

    @cached_property
    def _logical_z_qubits(self) -> Ids:
        size = range(self.distance)
        return _frozen(
            [[self.horizontal_edge(0, c) for c in size], [self.vertical_edge(r, 0) for r in size]]
        )

    @cached_property
    def _logical_x_qubits(self) -> Ids:
        size = range(self.distance)
        return _frozen(
            [[self.horizontal_edge(r, 0) for r in size], [self.vertical_edge(0, c) for c in size]]
        )

    def _cells(self) -> list[tuple[int, int]]:
        return [(r, c) for r in range(self.distance) for c in range(self.distance)]

    def _split(self, error: Bits) -> tuple[Bits, Bits]:
        bits = as_bits(error, 2 * self.num_qubits)
        return bits[..., : self.num_qubits], bits[..., self.num_qubits :]


def space_time_edges(edges: Ids, num_nodes: int, layers: int) -> Ids:
    """Stack a sector graph `edges` into `layers` detector layers joined by time edges.

    With M edges and N nodes, node (t, n) is `t*N + n`, space edge (t, e) is `t*M + e`, and time
    edge (t, n), joining (t, n) to (t + 1, n), is `layers*M + t*N + n`. Time is not periodic.
    """
    if layers < 1:
        raise ValueError(f"layers must be at least 1, got {layers}")
    space_offsets = num_nodes * np.arange(layers)[:, None, None]
    space = (edges[None, :, :] + space_offsets).reshape(-1, 2)
    lower = np.arange((layers - 1) * num_nodes)
    return np.concatenate([space, np.stack([lower, lower + num_nodes], axis=1)])


def project_space_time(correction: Bits, num_edges: int, layers: int) -> Bits:
    """Reduce a space-time correction `(..., edges)` to data qubits by XOR over the layers.

    Time edges are measurement errors and act on no data qubit.
    """
    space = correction[..., : layers * num_edges]
    if space.shape[-1] != layers * num_edges:
        raise ValueError(f"expected at least {layers * num_edges} edges, got {space.shape[-1]}")
    stacked = space.reshape(*space.shape[:-1], layers, num_edges)
    return np.bitwise_xor.reduce(stacked, axis=-2)


def as_bits(values: Bits, length: int) -> Bits:
    """Check that `values` is a uint8 or bool array of 0s and 1s whose last axis is `length`."""
    array = np.asarray(values)
    if array.dtype not in (np.uint8, np.bool_):
        raise TypeError(f"expected a uint8 or bool array, got {array.dtype}")
    if array.ndim == 0 or array.shape[-1] != length:
        raise ValueError(f"expected last axis of length {length}, got shape {array.shape}")
    bits = array.astype(np.uint8, copy=False)
    if bits.size and bits.max() > 1:
        raise ValueError("expected only 0 and 1")
    return bits


def _parity(bits: Bits, supports: Ids) -> Bits:
    """XOR of the bits in each row of `supports`."""
    assert supports.ndim == 2, "one row of IDs per operator"
    assert supports.max() < bits.shape[-1], "an operator acts outside the lattice"
    return np.bitwise_xor.reduce(bits[..., supports], axis=-1)


def _incidence(supports: Ids, length: int) -> Bits:
    """The 0/1 matrix with one row per operator and one column per qubit."""
    assert supports.ndim == 2, "one row of IDs per operator"
    assert supports.min() >= 0, "a negative ID would silently wrap to the last qubits"
    matrix = np.zeros((len(supports), length), dtype=np.uint8)
    np.add.at(matrix, (np.arange(len(supports))[:, None], supports), 1)
    assert matrix.max() == 1, "a stabilizer or logical operator repeats a qubit"
    matrix.setflags(write=False)
    return matrix


def _frozen(rows: list) -> Ids:
    assert len(rows) > 0
    array = np.array(rows, dtype=np.int64)
    array.setflags(write=False)
    return array
