"""The L x L qutrit toric code over GF(3). `docs/qutrit-conventions.md` defines every numbering and
sign used here. A coefficient of -1 is stored as 2."""

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from numpy.typing import NDArray

from qutric.lattice import Ids, ToricCode

Trits = NDArray[np.uint8]
"""Integers modulo 3, stored as 0, 1 and 2."""

STAR_COEFFICIENTS = np.array([2, 2, 1, 1], dtype=np.uint8)
"""Powers of X in a star, ordered north, west, east, south."""

PLAQUETTE_COEFFICIENTS = np.array([1, 2, 1, 2], dtype=np.uint8)
"""Powers of Z in a plaquette, ordered north, west, east, south."""

LOGICAL_COEFFICIENT = np.uint8(1)
"""Every logical operator has power 1 on each of its edges."""

STAR_COEFFICIENTS.setflags(write=False)
PLAQUETTE_COEFFICIENTS.setflags(write=False)


@dataclass(frozen=True)
class QutritToricCode:
    """Lattice, stabilizers and logical operators of the distance-L qutrit toric code.

    Arrays are built on first use, cached, and read-only. `star_matrix` and `plaquette_matrix` are
    dense, 2L⁴ bytes each, and meant for checks on small codes. Everything else grows as L².
    """

    distance: int

    def __post_init__(self) -> None:
        ToricCode(self.distance)  # Raises unless the distance is an int in the supported range.

    @property
    def num_qutrits(self) -> int:
        """Data qutrits, one per edge: 2L²."""
        return 2 * self.distance**2

    @property
    def num_vertices(self) -> int:
        """Vertices, and equally plaquettes: L²."""
        return self.distance**2

    @cached_property
    def star_qutrits(self) -> Ids:
        """Shape (L², 4): qutrits of each X-type star, ordered north, west, east, south."""
        horizontal, vertical = self._horizontal, self._vertical
        north, west = np.roll(vertical, 1, axis=0), np.roll(horizontal, 1, axis=1)
        return _columns(north, west, horizontal, vertical)

    @cached_property
    def plaquette_qutrits(self) -> Ids:
        """Shape (L², 4): qutrits of each Z-type plaquette, ordered north, west, east, south."""
        horizontal, vertical = self._horizontal, self._vertical
        east, south = np.roll(vertical, -1, axis=1), np.roll(horizontal, -1, axis=0)
        return _columns(horizontal, vertical, east, south)

    @cached_property
    def primal_edges(self) -> Ids:
        """Shape (2L², 2): the vertices (tail, head) of each edge. Z errors live on this graph.

        Power k on an edge adds k to the charge of its tail and -k to the charge of its head.
        """
        nodes = self._horizontal
        horizontal = _columns(nodes, np.roll(nodes, -1, axis=1))
        vertical = _columns(nodes, np.roll(nodes, -1, axis=0))
        return _frozen(np.concatenate([horizontal, vertical]))

    @cached_property
    def dual_edges(self) -> Ids:
        """Shape (2L², 2): the plaquettes (tail, head) of each edge. X errors live on this graph.

        The signs work as in `primal_edges`. Vertical edges list their ends in the opposite order
        to the qubit code, whose order carries no meaning.
        """
        nodes = self._horizontal
        horizontal = _columns(nodes, np.roll(nodes, 1, axis=0))
        vertical = _columns(np.roll(nodes, 1, axis=1), nodes)
        return _frozen(np.concatenate([horizontal, vertical]))

    @cached_property
    def star_matrix(self) -> Trits:
        """Shape (L², 2L²): powers of X. Its product with the Z powers is the star syndrome."""
        return _matrix(self.star_qutrits, STAR_COEFFICIENTS, self.num_qutrits)

    @cached_property
    def plaquette_matrix(self) -> Trits:
        """Shape (L², 2L²): powers of Z. Its product with the X powers is the plaquette syndrome."""
        return _matrix(self.plaquette_qutrits, PLAQUETTE_COEFFICIENTS, self.num_qutrits)

    @cached_property
    def logical_z(self) -> Trits:
        """Shape (2, 2L²): powers of Z in Z₁ (horizontal loop) and Z₂ (vertical loop)."""
        return _matrix(self._logical_z_qutrits, LOGICAL_COEFFICIENT, self.num_qutrits)

    @cached_property
    def logical_x(self) -> Trits:
        """Shape (2, 2L²): powers of X in X₁ and X₂. X_i fails to commute with Z_i only."""
        return _matrix(self._logical_x_qutrits, LOGICAL_COEFFICIENT, self.num_qutrits)

    def syndrome(self, error: Trits) -> Trits:
        """Map errors `(..., 4L²)` (X, then Z powers) to charges `(..., 2L²)` (stars first)."""
        x_powers, z_powers = self._split(error)
        stars = _dot(z_powers, self.star_qutrits, STAR_COEFFICIENTS)
        plaquettes = _dot(x_powers, self.plaquette_qutrits, PLAQUETTE_COEFFICIENTS)
        return np.concatenate([stars, plaquettes], axis=-1)

    def logical_shifts(self, error: Trits) -> Trits:
        """Map errors `(..., 4L²)` to the shifts of Z₁, Z₂, X₁ and X₂, `(..., 4)`, modulo 3.

        Multiplying the error by stabilizers changes nothing. For an error with a nonzero syndrome
        the value depends on the chosen logical representatives, so compare it only between errors
        that share a syndrome.
        """
        x_powers, z_powers = self._split(error)
        z_shifts = _dot(x_powers, self._logical_z_qutrits, LOGICAL_COEFFICIENT)
        x_shifts = _dot(z_powers, self._logical_x_qutrits, LOGICAL_COEFFICIENT)
        return np.concatenate([z_shifts, x_shifts], axis=-1)

    @cached_property
    def _horizontal(self) -> Ids:
        """Shape (L, L): IDs of the horizontal edges, which equal the vertex and plaquette IDs."""
        return _frozen(np.arange(self.num_vertices).reshape(self.distance, self.distance))

    @cached_property
    def _vertical(self) -> Ids:
        """Shape (L, L): IDs of the vertical edges."""
        return _frozen(self.num_vertices + self._horizontal)

    @cached_property
    def _logical_z_qutrits(self) -> Ids:
        return _frozen(np.stack([self._horizontal[0, :], self._vertical[:, 0]]))

    @cached_property
    def _logical_x_qutrits(self) -> Ids:
        return _frozen(np.stack([self._horizontal[:, 0], self._vertical[0, :]]))

    def _split(self, error: Trits) -> tuple[Trits, Trits]:
        powers = as_trits(error, 2 * self.num_qutrits)
        return powers[..., : self.num_qutrits], powers[..., self.num_qutrits :]


def project_space_time(correction: Trits, num_edges: int, layers: int) -> Trits:
    """Reduce a space-time correction `(..., edges)` to data qutrits by adding up the layers.

    Time edges are measurement errors and act on no data qutrit.
    """
    if layers < 1:
        raise ValueError(f"layers must be at least 1, got {layers}")
    if num_edges < 1 or num_edges % 2:
        raise ValueError(f"num_edges must be 2L² for a distance L, got {num_edges}")
    # One time edge per node, and a sector has half as many nodes as edges.
    space_time_edge_count = layers * num_edges + (layers - 1) * (num_edges // 2)
    powers = as_trits(correction, space_time_edge_count)
    stacked = powers[..., : layers * num_edges].reshape(*powers.shape[:-1], layers, num_edges)
    return (stacked.sum(axis=-2) % 3).astype(np.uint8)


def as_trits(values: Trits, length: int) -> Trits:
    """Check that `values` is a uint8 array of 0s, 1s and 2s whose last axis is `length`."""
    array = np.asarray(values)
    if array.dtype != np.uint8:
        raise TypeError(f"expected a uint8 array, got {array.dtype}")
    if array.ndim == 0 or array.shape[-1] != length:
        raise ValueError(f"expected last axis of length {length}, got shape {array.shape}")
    if array.size and array.max() > 2:
        raise ValueError("expected only 0, 1 and 2")
    return array


def _dot(powers: Trits, supports: Ids, coefficients: np.ndarray | np.uint8) -> Trits:
    """Dot product modulo 3 of the powers with each operator in `supports`."""
    assert supports.ndim == 2, "one row of IDs per operator"
    assert supports.max() < powers.shape[-1], "an operator acts outside the lattice"
    # NumPy adds uint8 values as 64-bit integers, so long logical operators cannot overflow.
    return ((powers[..., supports] * coefficients).sum(axis=-1) % 3).astype(np.uint8)


def _matrix(supports: Ids, coefficients: np.ndarray | np.uint8, length: int) -> Trits:
    """The matrix over GF(3) with one row per operator and one column per qutrit."""
    assert supports.ndim == 2, "one row of IDs per operator"
    assert supports.min() >= 0, "a negative ID would silently wrap to the last qutrits"
    ordered = np.sort(supports, axis=1)
    assert (ordered[:, 1:] != ordered[:, :-1]).all(), "an operator repeats a qutrit"
    matrix = np.zeros((len(supports), length), dtype=np.uint8)
    matrix[np.arange(len(supports))[:, None], supports] = coefficients
    return _frozen(matrix)


def _columns(*grids: Ids) -> Ids:
    """One column per L x L grid of IDs, and one row per cell."""
    return _frozen(np.stack([grid.ravel() for grid in grids], axis=1))


def _frozen(array: np.ndarray) -> np.ndarray:
    assert array.size > 0
    array.setflags(write=False)
    return array
