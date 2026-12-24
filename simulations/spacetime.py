"""Scenarios with repeated, noisy syndrome measurement in one sector.

Detectors come from simulating every round. The graph below is only what the
decoder is given, numbered as docs/conventions.md defines.
"""

from __future__ import annotations

import json
from collections.abc import Callable
from dataclasses import asdict, dataclass
from itertools import pairwise

import numpy as np

from simulations.oracle import guaranteed, sector
from simulations.simulator import Outcome, Random

# decode_graph(num_nodes, edges, syndrome, erasure or None) -> one bit per edge
DecodeGraph = Callable[[int, np.ndarray, np.ndarray, np.ndarray | None], np.ndarray]


@dataclass(frozen=True)
class SpaceTimeCase:
    """`faults` and `erased` are space-time edge IDs."""

    distance: int
    layers: int
    sector: str
    faults: tuple[int, ...]
    erased: tuple[int, ...] | None = None
    origin: str = ""

    def to_json(self) -> str:
        return json.dumps(asdict(self), indent=2) + "\n"


def edges(distance: int, layers: int, name: str) -> np.ndarray:
    assert layers >= 1
    checks = sector(distance, name).checks
    ends = np.array([np.flatnonzero(column) for column in checks.T])
    nodes = distance**2
    space = [ends + layer * nodes for layer in range(layers)]
    time = [[node, node + nodes] for node in range((layers - 1) * nodes)]
    return np.concatenate([*space, np.array(time, dtype=np.int64).reshape(-1, 2)])


def split(distance: int, layers: int, bits: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Data errors per layer, and wrong outcomes per layer (none in the last)."""
    data, checks = 2 * distance**2, distance**2
    assert bits.shape == (layers * data + (layers - 1) * checks,)
    wrong = np.zeros((layers, checks), dtype=np.uint8)
    wrong[:-1] = bits[layers * data :].reshape(layers - 1, checks)
    return bits[: layers * data].reshape(layers, data), wrong


def measure(distance: int, layers: int, name: str, faults: np.ndarray) -> np.ndarray:
    """Run every round and report the changes between consecutive outcomes."""
    code = sector(distance, name)
    new_errors, wrong = split(distance, layers, faults)
    outcomes = [
        code.syndrome(np.bitwise_xor.reduce(new_errors[: layer + 1])) ^ wrong[layer]
        for layer in range(layers)
    ]
    return np.concatenate([outcomes[0], *(a ^ b for a, b in pairwise(outcomes))])


def phenomenological(rng: Random, distance: int, layers: int, name: str) -> tuple[np.ndarray, None]:
    """Data and measurement errors at unrelated rates, up to maximum disorder."""
    rates = (0.0, 0.01, 0.03, 0.10, 0.50)
    data = rng.uniform(layers * 2 * distance**2) < rates[rng.below(5)]
    wrong = rng.uniform((layers - 1) * distance**2) < rates[rng.below(5)]
    return np.concatenate([data, wrong]), None


def guaranteed_line(
    rng: Random, distance: int, layers: int, name: str
) -> tuple[np.ndarray, np.ndarray]:
    """The most faults t + 2s < d allows, along one logical loop that drifts through time."""
    data = 2 * distance**2
    lanes = np.arange(distance)
    lane = rng.below(distance)
    # Z loops follow a row of horizontal or a column of vertical edges; X loops the reverse.
    vertical = rng.below(2)
    along_row = vertical == (name == "x")
    loop = lane * distance + lanes if along_row else lanes * distance + lane
    loop = loop + vertical * distance**2 + data * (rng.uniform(distance) * layers).astype(int)
    erased_count = rng.below(distance)
    fault_count = (distance - 1 - erased_count) // 2
    assert guaranteed(distance, erased=erased_count, errors=fault_count)
    chosen = rng.subset(loop, erased_count + fault_count)
    erased = np.zeros(layers * data + (layers - 1) * distance**2, dtype=bool)
    faults = erased.copy()
    erased[chosen[:erased_count]] = True
    faults[chosen[erased_count:]] = True
    return faults | (erased & (rng.uniform(len(erased)) < 0.5)), erased


def guaranteed_scatter(
    rng: Random, distance: int, layers: int, name: str
) -> tuple[np.ndarray, None]:
    count = layers * 2 * distance**2 + (layers - 1) * distance**2
    faults = np.zeros(count, dtype=bool)
    faults[rng.subset(np.arange(count), (distance - 1) // 2)] = True
    return faults, None


SPACE_TIME_GENERATORS = {
    f"space_time_{function.__name__}": function
    for function in (phenomenological, guaranteed_line, guaranteed_scatter)
}


def generate_space_time(name: str, distance: int, seed: int) -> SpaceTimeCase:
    index = list(SPACE_TIME_GENERATORS).index(name)
    rng = Random(seed, distance, index, 3)
    layers = 1 + rng.below(distance + 1)
    kind = ("x", "z")[rng.below(2)]
    faults, erased = SPACE_TIME_GENERATORS[name](rng, distance, layers, kind)
    ids = [None if m is None else tuple(np.flatnonzero(m).tolist()) for m in (faults, erased)]
    origin = f"{name} distance={distance} seed={seed}"
    return SpaceTimeCase(distance, layers, kind, *ids, origin=origin)


def check_space_time(case: SpaceTimeCase, decode: DecodeGraph) -> Outcome:
    distance, layers, name = case.distance, case.layers, case.sector
    graph = edges(distance, layers, name)
    faults = np.zeros(len(graph), dtype=np.uint8)
    faults[list(case.faults)] = 1
    erased = np.zeros(len(graph), dtype=np.uint8)
    erased[list(case.erased or ())] = 1
    detectors = measure(distance, layers, name, faults)
    try:
        correction = decode(
            layers * distance**2,
            graph,
            detectors.copy(),
            None if case.erased is None else erased.copy(),
        )
    except Exception as error:
        return Outcome(f"raised {type(error).__name__}: {error}", {})
    if correction.dtype != np.uint8 or correction.shape != (len(graph),) or correction.max() > 1:
        return Outcome(f"returned dtype {correction.dtype} with shape {correction.shape}", {})
    left = int((measure(distance, layers, name, correction) ^ detectors).sum())
    if left:
        return Outcome(f"correction leaves {left} detectors unsatisfied", {})

    residual_layers, _ = split(distance, layers, faults ^ correction)
    residual = np.bitwise_xor.reduce(residual_layers)
    failed = sector(distance, name).logical_class(residual) != 0
    outside = int((faults & (1 - erased)).sum())
    if failed and guaranteed(distance, erased=int(erased.sum()), errors=outside):
        return Outcome(
            f"failed on {outside} faults and {erased.sum()} erasures, "
            f"which distance {distance} must correct",
            {name: failed},
        )
    if case.erased is not None and outside == 0 and (correction & (1 - erased)).any():
        return Outcome("correction leaves a solvable erasure", {name: failed})
    return Outcome(None, {name: failed})
