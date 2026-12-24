"""Expected results for the toric code, derived without any QUTRIC code.

Nothing here may import `qutric`. The checks come from geometry instead of the
formula table in docs/conventions.md: every object sits on a doubled 2L x 2L
torus, and a check acts on the four qubits next to it.

    vertex (r, c)            at (2r,     2c)
    horizontal edge h(r, c)  at (2r,     2c + 1)
    vertical edge v(r, c)    at (2r + 1, 2c)
    plaquette (r, c)         at (2r + 1, 2c + 1)

A `Sector` is one of the two independent decoding problems. The "z" sector holds
Z errors, which stars detect. The "x" sector holds X errors, which plaquettes
detect.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cache

import numpy as np

EXHAUSTIVE_MAX_DISTANCE = 3  # 2 ** 18 errors per sector; distance 4 needs 2 ** 32.


@dataclass(frozen=True)
class Sector:
    distance: int
    checks: np.ndarray  # (L*L, 2*L*L): which errors flip which check.
    logicals: np.ndarray  # (2, 2*L*L): operators that detect a logical failure.
    stabilizers: np.ndarray  # (L*L, 2*L*L): errors that act trivially.

    def syndrome(self, error: np.ndarray) -> np.ndarray:
        return (self.checks @ error.astype(np.int64) % 2).astype(np.uint8)

    def logical_class(self, error: np.ndarray) -> int:
        """Homology class 0..3; 0 means that a cycle is a stabilizer.

        The class of an error with a syndrome depends on the choice of `logicals`. Compare it only
        between errors that share the syndrome.
        """
        assert error.shape == (self.checks.shape[1],)
        flips = self.logicals @ error.astype(np.int64) % 2
        return int(flips[0] + 2 * flips[1])


def _qubit_at(row: int, col: int, distance: int) -> int:
    row %= 2 * distance
    col %= 2 * distance
    assert (row + col) % 2 == 1, "qubits sit between two checks"
    offset = distance * distance if row % 2 else 0
    return offset + (row // 2) * distance + col // 2


def _checks(distance: int, corner: int) -> np.ndarray:
    matrix = np.zeros((distance**2, 2 * distance**2), dtype=np.int64)
    for r in range(distance):
        for c in range(distance):
            row, col = 2 * r + corner, 2 * c + corner
            for step_row, step_col in ((0, 1), (0, -1), (1, 0), (-1, 0)):
                qubit = _qubit_at(row + step_row, col + step_col, distance)
                matrix[r * distance + c, qubit] += 1
    assert matrix.max() == 1, "a check never touches a qubit twice"
    return matrix


def _operator(distance: int, cells: list[tuple[int, int]]) -> np.ndarray:
    row = np.zeros(2 * distance**2, dtype=np.int64)
    for cell in cells:
        row[_qubit_at(*cell, distance)] = 1
    return row


@cache
def sector(distance: int, name: str) -> Sector:
    assert distance >= 2
    stars, plaquettes = _checks(distance, 0), _checks(distance, 1)
    steps = range(distance)
    if name == "z":
        # X1 crosses every h(r, 0); X2 crosses every v(0, c).
        x1 = _operator(distance, [(2 * r, 1) for r in steps])
        x2 = _operator(distance, [(1, 2 * c) for c in steps])
        return Sector(distance, stars, np.stack([x1, x2]), plaquettes)
    assert name == "x"
    # Z1 runs along h(0, c); Z2 runs along v(r, 0).
    z1 = _operator(distance, [(0, 2 * c + 1) for c in steps])
    z2 = _operator(distance, [(2 * r + 1, 0) for r in steps])
    return Sector(distance, plaquettes, np.stack([z1, z2]), stars)


def rank(matrix: np.ndarray) -> int:
    """Rank over GF(2)."""
    rows = [int("".join(map(str, row)), 2) for row in matrix.astype(int) if row.any()]
    found = 0
    for _ in range(len(rows)):  # Each pass removes at least the pivot.
        if not rows:
            break
        pivot = rows.pop()
        found += 1
        low_bit = pivot & -pivot
        rows = [reduced for row in rows if (reduced := row ^ pivot if row & low_bit else row)]
    assert not rows
    assert found <= min(matrix.shape)
    return found


def guaranteed(distance: int, *, erased: int, errors: int) -> bool:
    """Theorem 1 of arXiv:1709.06218: t erasures and s errors with t + 2s < d.

    `errors` counts errors outside the erasure. Minimum-weight matching with
    zero-weight erased edges satisfies the same bound.
    """
    assert erased >= 0
    assert errors >= 0
    return erased + 2 * errors < distance


def erasure_is_ambiguous(code: Sector, erased: np.ndarray) -> bool:
    """Whether the erased qubits support a nontrivial logical operator.

    When they do not, every correction inside the erasure is equivalent, so any
    decoder that stays inside it must succeed.
    """
    assert erased.shape == (code.checks.shape[1],)
    columns = np.flatnonzero(erased)
    checks = code.checks[:, columns]
    return rank(np.vstack([checks, code.logicals[:, columns]])) > rank(checks)


@dataclass(frozen=True)
class Exhaustive:
    """Every error of one small sector, grouped by syndrome and logical class."""

    # (2**(L*L), 4, 2*L*L + 1): errors with this syndrome, class, and weight. The
    # class of an error is the parity of its overlap with the two logicals.
    counts: np.ndarray

    def syndromes(self) -> np.ndarray:
        """Integer form of every reachable syndrome; bit i is check i."""
        return np.flatnonzero(self.counts.any(axis=(1, 2)))

    def class_probabilities(self, p: float) -> np.ndarray:
        weights = np.arange(self.counts.shape[2])
        qubits = self.counts.shape[2] - 1
        return self.counts @ (p**weights * (1 - p) ** (qubits - weights))

    def failure_rate(self, chosen_class: np.ndarray, p: float) -> float:
        """Exact logical error rate of a decoder.

        `chosen_class[s]` is the class of the correction it returns for syndrome s.
        """
        probabilities = self.class_probabilities(p)
        syndromes = self.syndromes()
        return 1.0 - float(probabilities[syndromes, chosen_class[syndromes]].sum())

    def optimal_failure_rate(self, p: float) -> float:
        return 1.0 - float(self.class_probabilities(p).max(axis=1).sum())

    def minimum_weight(self, syndrome: int) -> int:
        return int(np.flatnonzero(self.counts[syndrome].any(axis=0))[0])


@cache
def exhaustive(distance: int, name: str) -> Exhaustive:
    assert distance >= 2
    assert distance <= EXHAUSTIVE_MAX_DISTANCE
    code = sector(distance, name)
    bits = 1 << np.arange(distance**2)
    syndromes = np.zeros(1, dtype=np.int64)
    classes = np.zeros(1, dtype=np.int64)
    weights = np.zeros(1, dtype=np.int64)
    for qubit in range(2 * distance**2):
        flips = int(bits @ code.checks[:, qubit])
        kind = int(code.logicals[0, qubit] + 2 * code.logicals[1, qubit])
        syndromes = np.concatenate([syndromes, syndromes ^ flips])
        classes = np.concatenate([classes, classes ^ kind])
        weights = np.concatenate([weights, weights + 1])
    counts = np.zeros((2**distance**2, 4, 2 * distance**2 + 1), dtype=np.int64)
    np.add.at(counts, (syndromes, classes, weights), 1)
    assert counts.sum() == 2 ** (2 * distance**2), "every error is counted once"
    return Exhaustive(counts)


def unpack_syndrome(value: int, distance: int) -> np.ndarray:
    """Bit i of `value` is check i."""
    assert 0 <= value < 2 ** (distance**2)
    return ((value >> np.arange(distance**2)) & 1).astype(np.uint8)
