"""Expected results for the qutrit toric code, derived without any QUTRIC code.

Nothing here may import `qutric`. As in `simulations.oracle`, the checks come from geometry: every
object sits on a doubled 2L x 2L torus, and a check acts on the four qutrits next to it. The signs
come from the direction of the step from the check to the qutrit.

A `Sector` is one of the two independent decoding problems. The "z" sector holds powers of Z, which
stars detect. The "x" sector holds powers of X, which plaquettes detect.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cache

import numpy as np

EAST, WEST, SOUTH, NORTH = (0, 1), (0, -1), (1, 0), (-1, 0)
STAR = {EAST: 1, SOUTH: 1, WEST: -1, NORTH: -1}
"""Edges point east and south. A star counts edges that leave it as +1."""
PLAQUETTE = {NORTH: 1, EAST: 1, SOUTH: -1, WEST: -1}
"""Clockwise around the plaquette, north and east edges run forwards."""


@dataclass(frozen=True)
class Sector:
    distance: int
    checks: np.ndarray  # (L*L, 2*L*L), entries -1, 0 and 1.
    logicals: np.ndarray  # (2, 2*L*L): operators that detect a logical failure.
    stabilizers: np.ndarray  # (L*L, 2*L*L): errors that act trivially.

    def syndrome(self, error: np.ndarray) -> np.ndarray:
        return (self.checks @ error.astype(np.int64) % 3).astype(np.uint8)

    def logical_class(self, error: np.ndarray) -> int:
        """Homology class 0..8. Compare it only between errors that share a syndrome."""
        shifts = self.logicals @ error.astype(np.int64) % 3
        return int(shifts[0] + 3 * shifts[1])

    def edges(self) -> np.ndarray:
        """(tail, head) of each edge: the checks with coefficients +1 and -1."""
        return np.stack([self.checks.argmax(axis=0), self.checks.argmin(axis=0)], axis=1)


def _qutrit_at(row: int, col: int, distance: int) -> int:
    row %= 2 * distance
    col %= 2 * distance
    assert (row + col) % 2 == 1, "qutrits sit between two checks"
    offset = distance * distance if row % 2 else 0
    return offset + (row // 2) * distance + col // 2


def _checks(distance: int, corner: int, signs: dict[tuple[int, int], int]) -> np.ndarray:
    matrix = np.zeros((distance**2, 2 * distance**2), dtype=np.int64)
    for r in range(distance):
        for c in range(distance):
            for (step_row, step_col), sign in signs.items():
                qutrit = _qutrit_at(2 * r + corner + step_row, 2 * c + corner + step_col, distance)
                assert matrix[r * distance + c, qutrit] == 0, "a check never repeats a qutrit"
                matrix[r * distance + c, qutrit] = sign
    assert np.all(np.sort(matrix, axis=0)[[0, -1]] == [[-1], [1]]), "an edge has a tail and a head"
    return matrix


def _operator(distance: int, cells: list[tuple[int, int]]) -> np.ndarray:
    row = np.zeros(2 * distance**2, dtype=np.int64)
    for cell in cells:
        row[_qutrit_at(*cell, distance)] = 1
    return row


@cache
def sector(distance: int, name: str) -> Sector:
    assert distance >= 2
    assert name in ("x", "z")
    stars, plaquettes = _checks(distance, 0, STAR), _checks(distance, 1, PLAQUETTE)
    assert not np.any(stars @ plaquettes.T % 3), "every star commutes with every plaquette"
    steps = range(distance)
    if name == "z":
        # X1 crosses every h(r, 0); X2 crosses every v(0, c).
        x1 = _operator(distance, [(2 * r, 1) for r in steps])
        x2 = _operator(distance, [(1, 2 * c) for c in steps])
        result = Sector(distance, stars, np.stack([x1, x2]), plaquettes)
    else:
        # Z1 runs along h(0, c); Z2 runs along v(r, 0).
        z1 = _operator(distance, [(0, 2 * c + 1) for c in steps])
        z2 = _operator(distance, [(2 * r + 1, 0) for r in steps])
        result = Sector(distance, plaquettes, np.stack([z1, z2]), stars)
    assert not np.any(result.logicals @ result.stabilizers.T % 3), "logicals commute with checks"
    return result
