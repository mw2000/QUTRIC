"""Stim memory experiments that track both logical qubits in both bases at once.

Every experiment prepares a code state perfectly, runs noisy rounds, and ends with one perfect
round. Two noiseless reference qubits make this possible: Z_i and X_i anticommute, but Z_i Z_ref,i
and X_i X_ref,i commute, so one shot reveals flips of all four logical operators.
"""

from collections.abc import Iterable
from dataclasses import dataclass

import numpy as np
import stim

from qutric.lattice import Bits, ToricCode
from qutric.noise import CircuitNoise, DataNoise

REFERENCE_QUBITS = 2
"""Noiseless qubits entangled with the two logical qubits. They sit after the data qubits."""

LOGICAL_OPERATORS = 4
"""Z₁, Z₂, X₁ and X₂."""


@dataclass(frozen=True, eq=False)
class Samples:
    """Detector data for a batch of shots, all uint8."""

    syndromes: Bits
    """Shape (shots, layers, 2L²): star detectors, then plaquette detectors, in each layer."""
    logical_flips: Bits
    """Shape (shots, 4): the true flips of Z₁, Z₂, X₁, X₂."""
    erasures: Bits | None
    """Shape (shots, layers, 2L²): qubits erased just before each layer. None without erasure."""


@dataclass(frozen=True, eq=False)
class MemoryExperiment:
    """A Stim circuit with `noisy_rounds + 1` detector layers.

    Detector `t*2L² + s` is stabilizer s in layer t, with stars first. With erasure noise, detector
    `layers*2L² + t*2L² + q` reports that qubit q was erased just before layer t.
    """

    code: ToricCode
    noisy_rounds: int
    circuit: stim.Circuit
    has_erasure: bool = False

    @property
    def layers(self) -> int:
        return self.noisy_rounds + 1

    def sample(self, shots: int, seed: int) -> Samples:
        """Draw `shots` samples. The seed replays them for the same Stim version, CPU SIMD width
        and shot count only, so store the samples themselves when a replay must be portable."""
        if shots < 1:
            raise ValueError(f"shots must be at least 1, got {shots}")
        sampler = self.circuit.compile_detector_sampler(seed=seed)
        detectors, flips = sampler.sample(shots, separate_observables=True)
        blocks = detectors.astype(np.uint8).reshape(shots, -1, self.layers, self.code.num_qubits)
        return Samples(
            syndromes=blocks[:, 0],
            logical_flips=flips.astype(np.uint8),
            erasures=blocks[:, 1] if self.has_erasure else None,
        )


def code_capacity(code: ToricCode, noise: DataNoise) -> MemoryExperiment:
    """Data errors once, then one perfect round."""
    return phenomenological(code, noise, measurement=0.0, noisy_rounds=0)


def phenomenological(
    code: ToricCode, noise: DataNoise, *, measurement: float, noisy_rounds: int
) -> MemoryExperiment:
    """Data errors before every round, including the last. Each stabilizer outcome is wrong with
    probability `measurement`, except in the last round, which is perfect."""
    _check_rounds(noisy_rounds, minimum=0)
    if not 0 <= measurement <= 1:
        raise ValueError(f"measurement must be a probability, got {measurement}")
    builder = _Builder(code)
    data = range(code.num_qubits)
    heralds = []
    for layer in range(noisy_rounds + 1):
        for name, probability in (
            ("X_ERROR", noise.bit_flip),
            ("Z_ERROR", noise.phase_flip),
            ("DEPOLARIZE1", noise.depolarizing),
        ):
            if probability:
                builder.circuit.append(name, data, probability)
        if noise.erasure:
            heralds.append(builder.record("HERALDED_ERASE", data, noise.erasure, len(data)))
        builder.measure_stabilizers(measurement if layer < noisy_rounds else 0.0)
    builder.finish()
    assert len(heralds) in (0, noisy_rounds + 1), "erasure is heralded in every layer or in none"
    for layer, first in enumerate(heralds):
        for qubit, (x, y) in enumerate(builder.data_coords):
            builder.detector([first + qubit], (x, y, layer, 2))
    return MemoryExperiment(code, noisy_rounds, builder.circuit, has_erasure=noise.erasure > 0)


def circuit_level(code: ToricCode, noise: CircuitNoise, *, noisy_rounds: int) -> MemoryExperiment:
    """Extract every stabilizer with one ancilla and four CNOTs per noisy round, then finish with
    a perfect round.

    Stars and plaquettes both interact in the order north, west, east, south. Each qubit then
    takes part in at most one CNOT per step, and each overlapping star and plaquette meet their
    two shared qubits in the same relative order, so all stabilizers are measured together.
    """
    _check_rounds(noisy_rounds, minimum=1)
    builder = _Builder(code)
    circuit = builder.circuit
    data = range(code.num_qubits)
    ancilla_first = code.num_qubits + REFERENCE_QUBITS
    stars = np.arange(ancilla_first, ancilla_first + code.num_vertices)
    plaquettes = stars + code.num_vertices
    ancillas = np.concatenate([stars, plaquettes])
    for _ in range(noisy_rounds):
        circuit.append("R", ancillas)
        circuit.append("X_ERROR", ancillas, noise.reset)
        circuit.append("DEPOLARIZE1", data, noise.idle)
        circuit.append("TICK")
        circuit.append("H", stars)
        circuit.append("DEPOLARIZE1", stars, noise.single_qubit_gate)
        circuit.append("TICK")
        for step in range(4):
            from_stars = np.stack([stars, code.star_qubits[:, step]], axis=1)
            to_plaquettes = np.stack([code.plaquette_qubits[:, step], plaquettes], axis=1)
            pairs = np.concatenate([from_stars, to_plaquettes]).ravel()
            assert len(np.unique(pairs)) == len(pairs), "a qubit is used twice in one step"
            circuit.append("CX", pairs)
            circuit.append("DEPOLARIZE2", pairs, noise.two_qubit_gate)
            circuit.append("TICK")
        circuit.append("H", stars)
        circuit.append("DEPOLARIZE1", stars, noise.single_qubit_gate)
        circuit.append("TICK")
        builder.compare(builder.record("M", ancillas, noise.measurement, len(ancillas)))
        circuit.append("DEPOLARIZE1", data, noise.idle)
        circuit.append("TICK")
    builder.measure_stabilizers(0.0)
    builder.finish()
    return MemoryExperiment(code, noisy_rounds, circuit)


class _Builder:
    """Appends to a circuit while tracking where each measurement lands in the record.

    Qubits are numbered: data 0..2L²-1, two reference qubits, then any ancillas.
    """

    def __init__(self, code: ToricCode) -> None:
        self.circuit = stim.Circuit()
        self._measured = 0
        self._layer = 0
        cells = [divmod(node, code.distance) for node in range(code.num_vertices)]
        self.data_coords = [(c + 0.5, r) for r, c in cells] + [(c, r + 0.5) for r, c in cells]
        self._check_coords = [(c, r, 0) for r, c in cells] + [
            (c + 0.5, r + 0.5, 1) for r, c in cells
        ]
        for qubit, coords in enumerate(self.data_coords):
            self.circuit.append("QUBIT_COORDS", [qubit], coords)

        x, z = stim.target_x, stim.target_z
        self._stabilizers = _products(
            [[x(q) for q in row] for row in code.star_qubits]
            + [[z(q) for q in row] for row in code.plaquette_qubits]
        )
        assert len(self._check_coords) == 2 * code.num_vertices
        assert len(self.data_coords) == code.num_qubits
        reference = code.num_qubits
        self._logicals = _products(
            [
                [z(q) for q in np.flatnonzero(row)] + [z(reference + i)]
                for i, row in enumerate(code.logical_z)
            ]
            + [
                [x(q) for q in np.flatnonzero(row)] + [x(reference + i)]
                for i, row in enumerate(code.logical_x)
            ]
        )
        self._num_stabilizers = 2 * code.num_vertices
        self._previous = self.record("MPP", self._stabilizers, 0.0, self._num_stabilizers)
        self._first_logical = self.record("MPP", self._logicals, 0.0, LOGICAL_OPERATORS)
        self.circuit.append("TICK")

    def record(self, name: str, targets: Iterable, probability: float, count: int) -> int:
        """Append an instruction that records `count` bits, and return the index of the first."""
        assert count > 0
        assert 0 <= probability <= 1
        self.circuit.append(name, targets, probability)
        first = self._measured
        self._measured += count
        return first

    def detector(self, records: list[int], coords: tuple) -> None:
        assert min(records) >= 0
        assert max(records) < self._measured, "a detector cannot read a future measurement"
        targets = [stim.target_rec(index - self._measured) for index in records]
        self.circuit.append("DETECTOR", targets, coords)

    def measure_stabilizers(self, flip: float) -> None:
        self.compare(self.record("MPP", self._stabilizers, flip, self._num_stabilizers))
        self.circuit.append("TICK")

    def compare(self, current: int) -> None:
        """Add one layer of detectors: these outcomes against the previous round's."""
        assert current > self._previous, "rounds are compared in the order they are measured"
        for check, (x, y, sector) in enumerate(self._check_coords):
            self.detector([current + check, self._previous + check], (x, y, self._layer, sector))
        self._previous = current
        self._layer += 1

    def finish(self) -> None:
        """Measure the logical operators again. An observable is a change since the start."""
        assert self._layer > 0, "an experiment needs at least one layer of detectors"
        last = self.record("MPP", self._logicals, 0.0, LOGICAL_OPERATORS)
        for index in range(LOGICAL_OPERATORS):
            records = [self._first_logical + index, last + index]
            targets = [stim.target_rec(record - self._measured) for record in records]
            self.circuit.append("OBSERVABLE_INCLUDE", targets, index)


def _products(factors: list[list]) -> list:
    """Stim targets for a list of Pauli products, with combiners between the factors of each."""
    targets = []
    for product in factors:
        assert len(product) > 0, "an empty product measures nothing"
        for position, factor in enumerate(product):
            if position:
                targets.append(stim.target_combiner())
            targets.append(factor)
    return targets


def _check_rounds(noisy_rounds: int, minimum: int) -> None:
    if noisy_rounds < minimum:
        raise ValueError(f"noisy_rounds must be at least {minimum}, got {noisy_rounds}")
