"""Check the qutrit sampler against exact error distributions and the space-time graph."""

import numpy as np
import pytest

from qutric.qutrit import QutritDataNoise, QutritToricCode, sample_memory, space_time_edges

SIGMAS = 5


def combine(first, second):
    """Distribution over (x, z) after two independent errors."""
    result = np.zeros((3, 3))
    for (x1, z1), p1 in np.ndenumerate(first):
        for (x2, z2), p2 in np.ndenumerate(second):
            result[(x1 + x2) % 3, (z1 + z2) % 3] += p1 * p2
    return result


def assert_frequencies(values, expected):
    """Every value occurs at its expected rate, within SIGMAS standard deviations."""
    count = values.size
    observed = np.bincount(values.ravel(), minlength=len(expected)) / count
    assert len(observed) == len(expected)
    assert (np.abs(observed - expected) <= SIGMAS * np.sqrt(expected / count)).all()


X_ONLY = np.array([[0.7, 0, 0], [0.15, 0, 0], [0.15, 0, 0]])
Z_ONLY = np.array([[0.8, 0.1, 0.1], [0, 0, 0], [0, 0, 0]])
DEPOLARIZED = np.array([[0.6, 0.05, 0.05], [0.05, 0.05, 0.05], [0.05, 0.05, 0.05]])
MIXED = np.full((3, 3), 1 / 9)


@pytest.mark.parametrize(
    ("noise", "expected"),
    [
        ({"x_error": 0.3}, X_ONLY),
        ({"z_error": 0.2}, Z_ONLY),
        ({"x_error": 0.3, "z_error": 0.2}, combine(X_ONLY, Z_ONLY)),
        ({"depolarizing": 0.4}, DEPOLARIZED),
        ({"x_error": 0.3, "depolarizing": 0.4}, combine(X_ONLY, DEPOLARIZED)),
        ({"x_error": 1.0}, np.array([[0, 0, 0], [0.5, 0, 0], [0.5, 0, 0]])),
    ],
)
def test_each_pair_of_powers_has_its_exact_rate(noise, expected):
    code = QutritToricCode(5)
    samples = sample_memory(code, QutritDataNoise(**noise), shots=8000, seed=3)
    assert samples.erasures is None
    x_powers, z_powers = np.split(samples.data_errors, 2, axis=-1)
    assert_frequencies(3 * x_powers + z_powers, expected.ravel())


def test_erased_qutrits_are_maximally_mixed_and_the_rest_are_not():
    code = QutritToricCode(5)
    noise = QutritDataNoise(x_error=0.3, erasure=0.25)
    samples = sample_memory(code, noise, shots=8000, seed=4)
    x_powers, z_powers = np.split(samples.data_errors, 2, axis=-1)
    pairs = 3 * x_powers + z_powers
    erased = samples.erasures == 1
    assert_frequencies(samples.erasures, np.array([0.75, 0.25]))
    assert_frequencies(pairs[erased], MIXED.ravel())
    assert_frequencies(pairs[~erased], X_ONLY.ravel())


def test_measurement_errors_split_evenly_between_the_two_shifts():
    samples = sample_memory(
        QutritToricCode(4),
        QutritDataNoise(),
        measurement=0.2,
        noisy_rounds=4,
        shots=4000,
        seed=5,
    )
    assert samples.measurement_errors.shape == (4000, 4, 32)
    assert_frequencies(samples.measurement_errors, np.array([0.8, 0.1, 0.1]))
    assert not samples.logical_shifts.any()


@pytest.mark.parametrize("distance", [2, 3])
@pytest.mark.parametrize("noisy_rounds", [0, 1, 4])
def test_errors_on_the_space_time_graph_explain_the_detectors(distance, noisy_rounds):
    code, layers = QutritToricCode(distance), noisy_rounds + 1
    nodes, qutrits = code.num_vertices, code.num_qutrits
    noise = QutritDataNoise(x_error=0.2, z_error=0.1, depolarizing=0.1, erasure=0.1)
    samples = sample_memory(
        code, noise, measurement=0.2, noisy_rounds=noisy_rounds, shots=200, seed=6
    )
    sectors = [
        (code.primal_edges, slice(0, nodes), slice(qutrits, None)),  # Stars detect Z powers.
        (code.dual_edges, slice(nodes, None), slice(0, qutrits)),
    ]
    for sector_edges, checks, powers in sectors:
        edges = space_time_edges(sector_edges, nodes, layers)
        errors = np.concatenate(
            [
                samples.data_errors[:, :, powers].reshape(200, -1),
                samples.measurement_errors[:, :, checks].reshape(200, -1),
            ],
            axis=1,
        ).astype(int)
        charges = np.zeros((200, layers * nodes), dtype=int)
        for edge, (tail, head) in enumerate(edges):
            charges[:, tail] += errors[:, edge]
            charges[:, head] -= errors[:, edge]
        assert (charges % 3 == samples.syndromes[:, :, checks].reshape(200, -1)).all()

    total = (samples.data_errors.sum(axis=1) % 3).astype(np.uint8)
    assert (samples.logical_shifts == code.logical_shifts(total)).all()


def test_the_seed_replays_the_samples():
    code, noise = QutritToricCode(3), QutritDataNoise(depolarizing=0.3, erasure=0.1)
    first, same, other = (
        sample_memory(code, noise, measurement=0.1, noisy_rounds=2, shots=20, seed=seed)
        for seed in (1, 1, 2)
    )
    for name in ("syndromes", "logical_shifts", "erasures", "data_errors", "measurement_errors"):
        assert (getattr(first, name) == getattr(same, name)).all()
        assert getattr(first, name).dtype == np.uint8
    assert (first.data_errors != other.data_errors).any()


def test_rejects_bad_arguments():
    code, noise = QutritToricCode(2), QutritDataNoise()
    for value in (-0.1, 1.1, float("nan")):
        with pytest.raises(ValueError, match="depolarizing"):
            QutritDataNoise(depolarizing=value)
        with pytest.raises(ValueError, match="measurement"):
            sample_memory(code, noise, measurement=value, shots=1, seed=1)
    with pytest.raises(ValueError, match="shots"):
        sample_memory(code, noise, shots=0, seed=1)
    with pytest.raises(ValueError, match="noisy_rounds"):
        sample_memory(code, noise, shots=1, seed=1, noisy_rounds=-1)
    with pytest.raises(TypeError, match="seed"):
        sample_memory(code, noise, shots=1, seed=None)
