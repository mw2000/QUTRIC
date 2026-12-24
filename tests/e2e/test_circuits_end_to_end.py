"""Stim circuit -> samples -> decoder -> logical failure, against exact and geometric answers."""

import numpy as np
import pytest
import stim

from qutric.circuits import circuit_level, code_capacity, phenomenological
from qutric.lattice import ToricCode
from qutric.noise import CircuitNoise, DataNoise
from simulations.oracle import exhaustive, sector
from simulations.simulator import chosen_classes
from simulations.spacetime import edges, measure, split
from simulations.targets import TARGETS


@pytest.mark.parametrize(
    ("noise", "x_rate", "z_rate"),
    [
        (DataNoise(bit_flip=0.06, phase_flip=0.12), 0.06, 0.12),
        (DataNoise(depolarizing=0.12), 0.08, 0.08),
    ],
)
def test_stim_pipeline_reproduces_exact_failure_rate(target, noise, x_rate, z_rate):
    distance, shots = 3, 4000
    decode = TARGETS[target]().toric
    chosen = chosen_classes(decode, distance)
    samples = code_capacity(ToricCode(distance), noise).sample(shots, seed=20261224)
    qubits = 2 * distance**2
    failures = {"x": 0, "z": 0}
    for syndrome, flips in zip(samples.syndromes[:, 0], samples.logical_flips, strict=True):
        correction = decode(distance, syndrome, None)
        for name, part, truth in (
            ("x", correction[:qubits], flips[:2]),
            ("z", correction[qubits:], flips[2:]),
        ):
            failures[name] += bool((sector(distance, name).logicals @ part % 2 != truth).any())
    for name, rate in (("x", x_rate), ("z", z_rate)):
        exact = exhaustive(distance, name).failure_rate(chosen[name], rate)
        assert abs(failures[name] / shots - exact) < 5 * (exact * (1 - exact) / shots) ** 0.5


def _phenomenological(erasure: float):
    noise = DataNoise(bit_flip=0.02, phase_flip=0.02, erasure=erasure)
    return phenomenological(ToricCode(5), noise, measurement=0.02, noisy_rounds=4)


def _circuit_level():
    noise = CircuitNoise(
        single_qubit_gate=3e-3, two_qubit_gate=3e-3, measurement=3e-3, reset=3e-3, idle=3e-3
    )
    return circuit_level(ToricCode(5), noise, noisy_rounds=4)


@pytest.mark.parametrize(
    "experiment",
    [_phenomenological(0.0), _phenomenological(0.1), _circuit_level()],
    ids=["phenomenological", "phenomenological-erasure", "circuit-level"],
)
def test_layered_samples_decode_consistently(target, experiment):
    """Each sector's correction explains all detectors, and noise this low rarely wins."""
    decode, distance, layers = TARGETS[target]().graph, 5, experiment.layers
    checks, shots = distance**2, 300
    samples = experiment.sample(shots, seed=20261224)
    failures = 0
    for shot in range(shots):
        for name, columns, truth in (
            ("z", slice(0, checks), samples.logical_flips[shot, 2:]),
            ("x", slice(checks, None), samples.logical_flips[shot, :2]),
        ):
            detectors = samples.syndromes[shot][:, columns].ravel()
            erased = None
            if samples.erasures is not None:
                time_edges = np.zeros((layers - 1) * checks, dtype=np.uint8)
                erased = np.concatenate([samples.erasures[shot].ravel(), time_edges])
            graph = edges(distance, layers, name)
            correction = decode(layers * checks, graph, detectors, erased)
            explained = measure(distance, layers, name, correction)
            np.testing.assert_array_equal(
                explained, detectors, f"{name} defects {np.flatnonzero(detectors).tolist()}"
            )
            data = np.bitwise_xor.reduce(split(distance, layers, correction)[0])
            failures += bool((sector(distance, name).logicals @ data % 2 != truth).any())
    # A decoder that ignores the syndrome's meaning fails 3 times in 4.
    assert failures / (2 * shots) < 0.2


@pytest.mark.parametrize("distance", [2, 3, 4])
def test_extraction_circuit_reports_injected_errors(distance):
    """Hit the ancilla circuit with one Pauli before a chosen round."""
    rounds = 3
    experiment = circuit_level(ToricCode(distance), CircuitNoise(), noisy_rounds=rounds)
    noiseless = experiment.circuit
    starts = [index for index, item in enumerate(noiseless) if item.name == "R"]
    assert len(starts) == rounds
    for layer, start in enumerate(starts):
        for qubit in range(2 * distance**2):
            for pauli in "XZ":
                injected = stim.Circuit(f"{pauli}_ERROR(1) {qubit}")
                circuit = noiseless[:start] + injected + noiseless[start:]
                detectors, flips = circuit.compile_detector_sampler(seed=1).sample(
                    1, separate_observables=True
                )
                name = pauli.lower()
                code, error = sector(distance, name), np.zeros(2 * distance**2, dtype=np.uint8)
                error[qubit] = 1
                expected = np.zeros((rounds + 1, 2, distance**2), dtype=np.uint8)
                expected[layer, 0 if name == "z" else 1] = code.syndrome(error)
                np.testing.assert_array_equal(detectors[0], expected.ravel().astype(bool))
                logical = code.logicals @ error % 2
                both = [logical, [0, 0]] if name == "x" else [[0, 0], logical]
                np.testing.assert_array_equal(flips[0], np.concatenate(both).astype(bool))
