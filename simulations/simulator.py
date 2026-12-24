"""Seeded decoding scenarios, the invariants they must satisfy, and replay.

A `Case` stores the error itself, not the seed that produced it, so a saved
failure replays even after a generator changes.
"""

from __future__ import annotations

import json
from collections.abc import Callable
from dataclasses import asdict, dataclass, fields, replace

import numpy as np

from simulations.oracle import (
    erasure_is_ambiguous,
    exhaustive,
    guaranteed,
    sector,
    unpack_syndrome,
)


@dataclass(frozen=True)
class Case:
    """Qubit IDs carrying each error. `erased` is None when no erasure is given."""

    distance: int
    x_errors: tuple[int, ...]
    z_errors: tuple[int, ...]
    erased: tuple[int, ...] | None = None
    origin: str = ""

    def error(self, name: str) -> np.ndarray:
        return _mask(self.distance, self.x_errors if name == "x" else self.z_errors)

    def erasure(self) -> np.ndarray | None:
        return None if self.erased is None else _mask(self.distance, self.erased)

    def syndrome(self) -> np.ndarray:
        """Star outcomes, then plaquette outcomes."""
        stars = sector(self.distance, "z").syndrome(self.error("z"))
        plaquettes = sector(self.distance, "x").syndrome(self.error("x"))
        return np.concatenate([stars, plaquettes])

    def to_json(self) -> str:
        return json.dumps(asdict(self), indent=2) + "\n"


def _mask(distance: int, qubits: tuple[int, ...]) -> np.ndarray:
    mask = np.zeros(2 * distance**2, dtype=np.uint8)
    assert all(0 <= qubit < len(mask) for qubit in qubits)
    mask[list(qubits)] = 1
    return mask


class Random:
    """Draws from raw PCG64 words, which NumPy keeps stable across releases."""

    def __init__(self, *seed: int) -> None:
        self._bits = np.random.PCG64(np.random.SeedSequence(seed))

    def uniform(self, count: int) -> np.ndarray:
        return (self._bits.random_raw(count) >> np.uint64(11)) * 2.0**-53

    def below(self, limit: int) -> int:
        """An integer in [0, limit)."""
        assert limit > 0
        return int(self.uniform(1)[0] * limit)

    def subset(self, items: np.ndarray, size: int) -> np.ndarray:
        """`size` distinct items in random order."""
        assert size <= len(items)
        return items[np.argsort(self.uniform(len(items)), kind="stable")[:size]]


# Scenario generators. Each returns (x_errors, z_errors, erased).
Masks = tuple[np.ndarray, np.ndarray, np.ndarray | None]


def bit_flip(rng: Random, distance: int) -> Masks:
    """Independent X and Z errors from far below threshold to maximum disorder."""
    p = (0.01, 0.05, 0.10, 0.20, 0.50)[rng.below(5)]
    qubits = 2 * distance**2
    return rng.uniform(qubits) < p, rng.uniform(qubits) < p, None


def depolarizing(rng: Random, distance: int) -> Masks:
    p = (0.01, 0.05, 0.15, 0.75)[rng.below(4)]
    draw = rng.uniform(2 * distance**2)
    return draw < 2 * p / 3, (draw >= p / 3) & (draw < p), None


def erasure(rng: Random, distance: int) -> Masks:
    """Erased qubits hold a random Pauli; the others are clean."""
    rate = (0.05, 0.25, 0.50, 0.75, 1.0)[rng.below(5)]
    qubits = 2 * distance**2
    erased = rng.uniform(qubits) < rate
    return erased & (rng.uniform(qubits) < 0.5), erased & (rng.uniform(qubits) < 0.5), erased


def mixed(rng: Random, distance: int) -> Masks:
    x, z, erased = erasure(rng, distance)
    extra_x, extra_z, _ = bit_flip(rng, distance)
    return x ^ (extra_x & ~erased), z ^ (extra_z & ~erased), erased


def guaranteed_line(rng: Random, distance: int) -> Masks:
    """As many errors as the theorem allows, all on one shortest logical loop.

    This is the hardest arrangement for the t + 2s < d guarantee. A decoder that
    grows clusters unevenly or skips partial growth closes the loop and fails.
    """
    erased_count = rng.below(distance)
    error_count = (distance - 1 - erased_count) // 2
    lanes = np.arange(distance)
    lane = rng.below(distance)
    masks = [np.zeros(2 * distance**2, dtype=bool) for _ in range(3)]
    # Rows of horizontal edges are Z loops; columns of horizontal edges are X loops.
    loops = {"z": lane * distance + lanes, "x": lanes * distance + lane}
    if rng.below(2):
        # The other pair of loops: columns, then rows, of vertical edges.
        loops = {"z": loops["x"] + distance**2, "x": loops["z"] + distance**2}
    kind = ("x", "z")[rng.below(2)]
    assert guaranteed(distance, erased=erased_count, errors=error_count)
    chosen = rng.subset(loops[kind], erased_count + error_count)
    erased, wrong = chosen[:erased_count], chosen[erased_count:]
    target = masks[0] if kind == "x" else masks[1]
    target[wrong] = True
    target[erased] = rng.uniform(erased_count) < 0.5
    masks[2][erased] = True
    return masks[0], masks[1], masks[2] if erased_count else None


def guaranteed_scatter(rng: Random, distance: int) -> Masks:
    """Errors of both types anywhere, up to the guaranteed weight."""
    qubits = np.arange(2 * distance**2)
    masks = [np.zeros(len(qubits), dtype=bool) for _ in range(2)]
    for mask in masks:
        mask[rng.subset(qubits, rng.below((distance - 1) // 2 + 1))] = True
    return masks[0], masks[1], None


GENERATORS: dict[str, Callable[[Random, int], Masks]] = {
    function.__name__: function
    for function in (
        bit_flip,
        depolarizing,
        erasure,
        mixed,
        guaranteed_line,
        guaranteed_scatter,
    )
}


def generate(name: str, distance: int, seed: int) -> Case:
    index = list(GENERATORS).index(name)
    x, z, erased = GENERATORS[name](Random(seed, distance, index), distance)
    ids = [None if m is None else tuple(np.flatnonzero(m).tolist()) for m in (x, z, erased)]
    return Case(distance, *ids, origin=f"{name} distance={distance} seed={seed}")


Decode = Callable[[int, np.ndarray, np.ndarray | None], np.ndarray]


@dataclass(frozen=True)
class Outcome:
    """`violation` is a decoder bug. `failed` is an ordinary logical failure."""

    violation: str | None
    failed: dict[str, bool]


def check(case: Case, decode: Decode) -> Outcome:
    """Decode a case and compare the correction with the independent oracle."""
    syndrome, erasure_mask = case.syndrome(), case.erasure()
    sent = syndrome.copy()
    try:
        correction = decode(case.distance, sent, erasure_mask)
    except Exception as error:
        return Outcome(f"raised {type(error).__name__}: {error}", {})
    if violation := check_correction(case.distance, syndrome, correction):
        return Outcome(violation, {})
    if not np.array_equal(sent, syndrome):
        return Outcome("decoder modified its input syndrome", {})

    failed = {}
    qubits = 2 * case.distance**2
    for name, part in (("x", correction[:qubits]), ("z", correction[qubits:])):
        code = sector(case.distance, name)
        error = case.error(name)
        failed[name] = code.logical_class(error ^ part) != 0
        erased = np.zeros(qubits, np.uint8) if erasure_mask is None else erasure_mask
        outside = int((error & ~erased.astype(bool)).sum())
        if failed[name] and guaranteed(case.distance, erased=int(erased.sum()), errors=outside):
            return Outcome(
                f"{name} sector failed on {outside} errors and {erased.sum()} erasures, "
                f"which distance {case.distance} must correct",
                failed,
            )
        if erasure_mask is not None and outside == 0:
            if (part & ~erased.astype(bool)).any():
                return Outcome(f"{name} correction leaves a solvable erasure", failed)
            if failed[name] and not erasure_is_ambiguous(code, erased):
                return Outcome(f"{name} sector failed on an unambiguous erasure", failed)
    return Outcome(None, failed)


def check_correction(distance: int, syndrome: np.ndarray, correction: object) -> str | None:
    """Format and syndrome consistency; needs no knowledge of the error."""
    qubits = 2 * distance**2
    if not isinstance(correction, np.ndarray):
        return f"returned {type(correction).__name__}, not an array"
    if correction.dtype != np.uint8 or correction.shape != (2 * qubits,):
        return f"returned dtype {correction.dtype} with shape {correction.shape}"
    if correction.max() > 1:
        return "correction holds values other than 0 and 1"
    explained = np.concatenate(
        [
            sector(distance, "z").syndrome(correction[qubits:]),
            sector(distance, "x").syndrome(correction[:qubits]),
        ]
    )
    if not np.array_equal(explained, syndrome):
        return f"correction leaves {int((explained ^ syndrome).sum())} checks unsatisfied"
    return None


def chosen_classes(decode: Decode, distance: int) -> dict[str, np.ndarray]:
    """Logical class of the decoder's correction for every syndrome of each sector."""
    checks, qubits = distance**2, 2 * distance**2
    chosen = {name: np.zeros(2**checks, dtype=np.int64) for name in "xz"}
    reachable = exhaustive(distance, "x").syndromes()
    # Pair each syndrome with a different one in the other sector to expose mixing.
    for x_value, z_value in zip(reachable, np.roll(reachable, 1), strict=True):
        parts = {"z": unpack_syndrome(z_value, distance), "x": unpack_syndrome(x_value, distance)}
        correction = decode(distance, np.concatenate([parts["z"], parts["x"]]), None)
        halves = {"x": correction[:qubits], "z": correction[qubits:]}
        for name, value in (("x", x_value), ("z", z_value)):
            code = sector(distance, name)
            np.testing.assert_array_equal(code.syndrome(halves[name]), parts[name])
            chosen[name][value] = code.logical_class(halves[name])
    return chosen


def shrink[AnyCase](case: AnyCase, still_fails: Callable[[AnyCase], bool]) -> AnyCase:
    """Drop errors and erasures one at a time while the case keeps failing."""
    lists = [field.name for field in fields(case) if isinstance(getattr(case, field.name), tuple)]
    passes_max = 1 + sum(len(getattr(case, name)) for name in lists)
    for _ in range(passes_max):
        changed = False
        for name in lists:
            for item in getattr(case, name):
                kept = tuple(other for other in getattr(case, name) if other != item)
                smaller = replace(case, **{name: kept})
                if still_fails(smaller):
                    case, changed = smaller, True
        if not changed:
            return case
    raise AssertionError("every pass but the last drops an item, so this is unreachable")
