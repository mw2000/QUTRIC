"""Checks on the qutrit experiments: their noise model and the baselines they compare with."""

import itertools

import numpy as np
import pytest

from qutric.qutrit import QutritDataNoise, QutritToricCode, sample_memory
from qutric.qutrit.experiments import (
    ANY_DIMENSION,
    DECODERS,
    NOISE_MODELS,
    QutritExperiment,
    build_problem,
    run_chunk,
    sample_errors,
)


@pytest.mark.parametrize("distance", [2, 3, 4])
@pytest.mark.parametrize("noise", NOISE_MODELS)
def test_edges_act_like_the_errors_of_the_memory_experiment(noise: str, distance: int) -> None:
    code, problem = QutritToricCode(distance), build_problem(noise, distance)
    samples = sample_memory(
        code,
        QutritDataNoise(z_error=0.2),
        measurement=0.2,
        noisy_rounds=problem.layers - 1,
        shots=200,
        seed=1,
    )
    data = samples.data_errors[:, :, code.num_qutrits :].reshape(200, -1)
    measurement = samples.measurement_errors[:, :, : code.num_vertices].reshape(200, -1)
    edges = np.concatenate([data, measurement], axis=1)
    stars = samples.syndromes[:, :, : code.num_vertices].reshape(200, -1)
    np.testing.assert_array_equal(problem.syndromes(edges), stars)
    np.testing.assert_array_equal(problem.logical_shifts(edges), samples.logical_shifts[:, 2:])


def test_integer_program_finds_a_minimum_weight_correction() -> None:
    problem = build_problem("code_capacity", 2)
    errors = np.array(list(itertools.product(range(3), repeat=8)), dtype=np.uint8)
    syndromes = problem.syndromes(errors)
    lightest: dict[bytes, int] = {}
    for syndrome, weight in zip(syndromes, (errors > 0).sum(axis=1).tolist(), strict=True):
        key = syndrome.tobytes()
        lightest[key] = min(weight, lightest.get(key, 8))
    batch = np.array([np.frombuffer(key, dtype=np.uint8) for key in lightest])
    corrections = DECODERS["minimum_weight"](problem, 0.1).decode_batch(batch)
    np.testing.assert_array_equal(problem.syndromes(corrections), batch)
    assert (corrections > 0).sum(axis=1).tolist() == list(lightest.values())


@pytest.mark.parametrize("name", sorted(DECODERS))
@pytest.mark.parametrize("noise", NOISE_MODELS)
def test_every_single_error_is_corrected(name: str, noise: str) -> None:
    if name == "qldpc_union_find":
        pytest.importorskip("qldpc")
    problem = build_problem(noise, 3)
    count = len(problem.edges)
    errors = np.concatenate([power * np.eye(count, dtype=np.uint8) for power in (1, 2)])
    corrections = DECODERS[name](problem, 0.05).decode_batch(problem.syndromes(errors))
    residual = (errors.astype(int) - corrections) % 3
    assert not problem.syndromes(residual).any()
    assert not problem.logical_shifts(residual).any()


@pytest.mark.parametrize("dimension", [2, 3, 5])
@pytest.mark.parametrize("noise", NOISE_MODELS)
def test_baselines_leave_no_syndrome_at_any_error_rate(noise: str, dimension: int) -> None:
    for distance, p in itertools.product((2, 3, 7), (0.02, 0.12, 0.4)):
        experiment = QutritExperiment(
            name="demo",
            noise=noise,
            decoders=tuple(sorted(ANY_DIMENSION)),
            distances=(distance,),
            probabilities=(p,),
            shots=30,
            seed=4,
            dimension=dimension,
        )
        counts, _ = run_chunk(experiment, distance, p, chunk=0)
        assert [count.syndrome_mismatches for count in counts] == [0] * len(ANY_DIMENSION)


@pytest.mark.parametrize(
    ("dimension", "distance", "p", "seed", "expected"),
    [
        (3, 24, 0.115, 5, {41: [2, 2], 222: [2, 0], 297: [0, 0]}),
        (2, 32, 0.08, 6, {8: [1, 1]}),
    ],
)
def test_clustering_partitions_the_charges_afresh_at_each_level(
    dimension: int, distance: int, p: float, seed: int, expected: dict[int, list[int]]
) -> None:
    # On these shots, keeping the clusters of a level that reaches further along the diagonals, or
    # forgetting those displacements later, gives another outcome. The expected shifts come from a
    # separate model that applies the definitions of arXiv:1311.4895 literally.
    problem = build_problem("code_capacity", distance, dimension)
    errors = sample_errors(problem, "code_capacity", p, seed=seed, chunk=0, shots=300)
    syndromes = problem.syndromes(errors[list(expected)])
    corrections = DECODERS["clustering"](problem, p).decode_batch(syndromes)
    assert problem.logical_shifts(corrections).tolist() == list(expected.values())


@pytest.mark.parametrize("name", sorted(ANY_DIMENSION))
def test_baselines_reject_impossible_syndromes(name: str) -> None:
    decoder = DECODERS[name](build_problem("code_capacity", 3), 0.1)
    for bad in ([1] + [0] * 8, [3] + [0] * 8, [0] * 8):
        with pytest.raises(ValueError, match="charge"):
            decoder.decode(np.array(bad, dtype=np.uint8))
