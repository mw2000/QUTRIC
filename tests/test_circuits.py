"""Check the Stim circuits against the lattice, which they do not consult for syndromes."""

import numpy as np
import pytest

from qutric.circuits import circuit_level, code_capacity, phenomenological
from qutric.lattice import ToricCode, space_time_edges
from qutric.noise import CircuitNoise, DataNoise


def mechanisms(experiment):
    """The set of (detectors, observables) that single faults trigger."""
    found = set()
    for item in experiment.circuit.detector_error_model().flattened():
        if item.type == "error":
            targets = item.targets_copy()
            detectors = frozenset(t.val for t in targets if t.is_relative_detector_id())
            found.add(
                (detectors, frozenset(t.val for t in targets if t.is_logical_observable_id()))
            )
    return found


def lattice_mechanisms(code, paulis):
    n = code.num_qubits
    error = {
        "X": np.eye(2 * n, dtype=np.uint8)[:n],
        "Z": np.eye(2 * n, dtype=np.uint8)[n:],
    }
    error["Y"] = error["X"] ^ error["Z"]
    errors = np.concatenate([error[pauli] for pauli in paulis])
    return {
        (frozenset(np.flatnonzero(s)), frozenset(np.flatnonzero(f)))
        for s, f in zip(code.syndrome(errors), code.logical_flips(errors), strict=True)
    }


@pytest.mark.parametrize("distance", [2, 3, 5])
@pytest.mark.parametrize(
    ("noise", "paulis"),
    [
        (DataNoise(bit_flip=0.1), "X"),
        (DataNoise(phase_flip=0.1), "Z"),
        (DataNoise(depolarizing=0.1), "XYZ"),
    ],
)
def test_data_errors_trigger_what_the_lattice_predicts(distance, noise, paulis):
    code = ToricCode(distance)
    assert mechanisms(code_capacity(code, noise)) == lattice_mechanisms(code, paulis)


@pytest.mark.parametrize("distance", [2, 3])
def test_phenomenological_faults_are_the_space_time_edges(distance):
    code, rounds = ToricCode(distance), 3
    noise = DataNoise(bit_flip=0.01, phase_flip=0.02)
    experiment = phenomenological(code, noise, measurement=0.03, noisy_rounds=rounds)
    nodes = code.num_vertices
    layers = experiment.layers

    expected = []
    for offset, sector, flips in (
        (0, code.primal_edges, code.logical_x),
        (nodes, code.dual_edges, code.logical_z),
    ):
        for edge, ends in enumerate(space_time_edges(sector, nodes, layers)):
            detectors = {int(end // nodes * 2 * nodes + end % nodes + offset) for end in ends}
            observables = set()
            if edge < layers * code.num_qubits:
                shift = 2 if offset == 0 else 0
                observables = {
                    shift + int(i) for i in np.flatnonzero(flips[:, edge % code.num_qubits])
                }
            expected.append((frozenset(detectors), frozenset(observables)))
    assert mechanisms(experiment) == set(expected)


def test_erased_qubits_explain_every_syndrome():
    code = ToricCode(4)
    experiment = phenomenological(code, DataNoise(erasure=0.2), measurement=0.0, noisy_rounds=2)
    samples = experiment.sample(4000, seed=7)
    assert samples.syndromes.shape == samples.erasures.shape == (4000, 3, 32)
    assert abs(samples.erasures.mean() - 0.2) < 0.005
    # A stabilizer with no erased qubit stays silent. One with any erased qubit is a fair coin.
    star_touched = samples.erasures[..., code.star_qubits].any(axis=-1)
    plaquette_touched = samples.erasures[..., code.plaquette_qubits].any(axis=-1)
    touched = np.concatenate([star_touched, plaquette_touched], axis=-1)
    assert not samples.syndromes[~touched].any()
    assert abs(samples.syndromes[touched].mean() - 0.5) < 0.01


@pytest.mark.parametrize("distance", [2, 3, 4])
def test_circuit_level_extraction_is_fault_tolerant(distance):
    code = ToricCode(distance)
    noise = CircuitNoise(
        single_qubit_gate=1e-3, two_qubit_gate=1e-3, measurement=1e-3, reset=1e-3, idle=1e-3
    )
    experiment = circuit_level(code, noise, noisy_rounds=distance)
    silent = circuit_level(code, CircuitNoise(), noisy_rounds=distance).sample(200, seed=3)
    assert not silent.syndromes.any()
    assert not silent.logical_flips.any()
    # Each fault makes at most two defects per sector, so each sector is a matching graph.
    for detectors, _ in mechanisms(experiment):
        stars = sum(d % code.num_qubits < code.num_vertices for d in detectors)
        assert stars in (0, 2)
        assert len(detectors) - stars in (0, 2)
    assert len(experiment.circuit.shortest_graphlike_error()) == distance


def test_sampling_replays_from_its_seed():
    experiment = code_capacity(ToricCode(3), DataNoise(depolarizing=0.2))
    first, again, other = (experiment.sample(64, seed=s) for s in (5, 5, 6))
    assert (first.syndromes == again.syndromes).all()
    assert (first.logical_flips == again.logical_flips).all()
    assert (first.syndromes != other.syndromes).any()
    assert first.erasures is None


def test_rejects_invalid_parameters():
    with pytest.raises(ValueError):
        DataNoise(bit_flip=1.1)
    with pytest.raises(ValueError):
        CircuitNoise(reset=float("nan"))
    with pytest.raises(ValueError):
        circuit_level(ToricCode(3), CircuitNoise(), noisy_rounds=0)
