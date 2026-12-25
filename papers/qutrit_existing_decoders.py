# /// script
# requires-python = ">=3.12"
# dependencies = ["cvxpy==1.9.3", "galois==0.5.1", "numpy", "pymatching==2.4.0", "qldpc==0.5.1"]
# ///
"""How do decoders that already exist behave on the qutrit toric code?

    uv run --script papers/qutrit_existing_decoders.py

Runs qLDPC's generalized union-find and integer-program decoders, and PyMatching on the positions
of the nonzero charges. Rewrites papers/qutrit_existing_decoders.csv, which
docs/qutrit-research.md quotes. The lattice is built here, not imported, so that the script also
checks docs/qutrit-conventions.md. One sector, X errors, independent noise, perfect measurement.
"""

import csv
import time
from collections.abc import Callable
from pathlib import Path

import galois
import numpy as np
import pymatching
from qldpc.decoders.custom import GUFDecoder, ILPDecoder

SEED = 20_261_225
OUTPUT = Path(__file__).with_suffix(".csv")
FIELDS = ["decoder", "L", "p", "shots", "wrong_syndrome", "failures", "ms_per_shot", "seed"]
# decoder, L, p, shots. The integer program is slow, so it gets fewer shots.
DECODER_RUNS = [
    ("guf", 5, 0.05, 20_000),
    ("guf", 7, 0.05, 20_000),
    ("guf", 9, 0.05, 20_000),
    ("ilp", 5, 0.05, 1000),
    ("ilp", 7, 0.05, 1000),
    ("ilp", 9, 0.05, 1000),
]
PAIRING_RUNS = [(9, p, 20_000) for p in (0.001, 0.01, 0.05, 0.10)]


def main() -> None:
    rows = [run_decoder(*run) for run in DECODER_RUNS]
    with OUTPUT.open("w", newline="") as file:
        writer = csv.DictWriter(file, FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print("| Decoder | L | p | Shots | Wrong syndrome | Logical failures | ms per shot |")
    print("| --- | --- | --- | --- | --- | --- | --- |")
    for row in rows:
        print("| " + " | ".join(str(row[name]) for name in FIELDS[:-1]) + " |")
    print()
    print("| L | p | Shots | Odd number of charges | Even, but a pair is not neutral | Decoded |")
    print("| --- | --- | --- | --- | --- | --- |")
    for size, p, shots in PAIRING_RUNS:
        odd, charged, decoded = count_pairings(size=size, p=p, shots=shots)
        shares = " | ".join(f"{count / shots:.1%}" for count in (odd, charged, decoded))
        print(f"| {size} | {p} | {shots} | {shares} |")


def plaquette_matrix(size: int) -> np.ndarray:
    """Rows are plaquettes, columns are edges, entries are powers of Z modulo 3."""
    matrix = np.zeros((size * size, 2 * size * size), dtype=np.uint8)
    for r in range(size):
        for c in range(size):
            plaquette = r * size + c
            matrix[plaquette, r * size + c] = 1
            matrix[plaquette, size * size + r * size + (c + 1) % size] = 1
            matrix[plaquette, ((r + 1) % size) * size + c] = 2
            matrix[plaquette, size * size + r * size + c] = 2
    return matrix


def logical_matrix(size: int) -> np.ndarray:
    """Z1 is row 0 of horizontal edges, and Z2 is column 0 of vertical edges."""
    logicals = np.zeros((2, 2 * size * size), dtype=np.int64)
    logicals[0, :size] = 1
    logicals[1, size * size :: size] = 1
    return logicals


def sample(generator: np.random.Generator, *, size: int, p: float) -> np.ndarray:
    """Power 1 with probability p/2 and power 2 with probability p/2, on each edge."""
    powers = generator.integers(1, 3, size=2 * size * size)
    return np.where(generator.random(2 * size * size) < p, powers, 0)


def build(name: str, matrix: np.ndarray) -> Callable[[np.ndarray], np.ndarray]:
    field_matrix = galois.GF(3)(matrix)
    if name == "guf":
        return GUFDecoder(field_matrix).decode
    assert name == "ilp"
    return ILPDecoder(field_matrix, solver="HIGHS").decode


def run_decoder(name: str, size: int, p: float, shots: int) -> dict:
    # The seed depends on the size only, so both decoders see the same errors in the same order.
    generator = np.random.default_rng([SEED, size])
    matrix = plaquette_matrix(size)
    logicals = logical_matrix(size)
    decode = build(name, matrix)
    # The first call compiles the finite-field arithmetic, so keep it out of the timing.
    decode((matrix[:, 0] + matrix[:, 1]) % 3)
    wrong_syndrome = failures = 0
    seconds = 0.0
    for _ in range(shots):
        error = sample(generator, size=size, p=p)
        syndrome = (matrix @ error % 3).astype(np.uint8)
        start = time.perf_counter()
        correction = np.asarray(decode(syndrome)).astype(np.int64)
        seconds += time.perf_counter() - start
        residual = (error - correction) % 3
        if np.any(matrix @ residual % 3):
            wrong_syndrome += 1
        elif np.any(logicals @ residual % 3):
            failures += 1
    milliseconds = round(1000 * seconds / shots, 2)
    values = [name, size, p, shots, wrong_syndrome, failures, milliseconds, SEED]
    return dict(zip(FIELDS, values, strict=True))


def count_pairings(*, size: int, p: float, shots: int) -> tuple[int, int, int]:
    """Match the nonzero charges with PyMatching, which cannot see their values."""
    generator = np.random.default_rng([SEED, size, round(p * 1_000_000)])
    matrix = plaquette_matrix(size)
    logicals = logical_matrix(size)
    matching = pymatching.Matching((matrix != 0).astype(np.uint8))
    odd = charged = decoded = 0
    for _ in range(shots):
        error = sample(generator, size=size, p=p)
        syndrome = matrix @ error % 3
        defects = (syndrome != 0).astype(np.uint8)
        if defects.sum() % 2:
            odd += 1
            continue
        pairs = matching.decode_to_matched_dets_array(defects)
        if np.any(syndrome[pairs].sum(axis=1) % 3):
            charged += 1
            continue
        correction = signed_correction(matching.decode_to_edges_array(defects), syndrome, matrix)
        residual = (error - correction) % 3
        assert not np.any(matrix @ residual % 3)
        decoded += not np.any(logicals @ residual % 3)
    return odd, charged, decoded


def signed_correction(ends: np.ndarray, syndrome: np.ndarray, matrix: np.ndarray) -> np.ndarray:
    """Push charge along the matched edges, from the leaves inwards."""
    charges = syndrome.copy()
    correction = np.zeros(matrix.shape[1], dtype=np.int64)
    remaining = [tuple(pair) for pair in ends]
    for _ in range(len(ends)):
        degree = np.bincount(np.array(remaining).ravel(), minlength=len(charges))
        index = next(i for i, (a, b) in enumerate(remaining) if 1 in (degree[a], degree[b]))
        a, b = remaining.pop(index)
        leaf, parent = (a, b) if degree[a] == 1 else (b, a)
        edge = np.flatnonzero((matrix[leaf] != 0) & (matrix[parent] != 0))[0]
        power = charges[leaf] * int(matrix[leaf, edge]) % 3
        correction[edge] = (correction[edge] + power) % 3
        charges[parent] = (charges[parent] + charges[leaf]) % 3
        charges[leaf] = 0
    return correction


if __name__ == "__main__":
    main()
