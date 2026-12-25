"""Checks on the experiment pipeline: its noise model, its baselines and its interval estimates."""

import json

import numpy as np
import pytest

from qutric.circuits import code_capacity, phenomenological
from qutric.experiments import DECODERS, Experiment, build_problem, load_results, run
from qutric.lattice import ToricCode
from qutric.noise import DataNoise
from qutric.thresholds import OMEGA, Fit, Points, estimate_threshold


@pytest.mark.parametrize("noise", ["code_capacity", "phenomenological"])
@pytest.mark.parametrize("distance", [2, 3, 6])
def test_sampled_edges_are_exactly_the_stim_error_mechanisms(noise: str, distance: int) -> None:
    code, p = ToricCode(distance), 0.03
    if noise == "code_capacity":
        experiment = code_capacity(code, DataNoise(phase_flip=p))
    else:
        experiment = phenomenological(
            code, DataNoise(phase_flip=p), measurement=p, noisy_rounds=distance
        )
    # Plaquette detectors fire for the measurement errors of the other sector, which is not run.
    stim_mechanisms = []
    model = experiment.circuit.detector_error_model(allow_gauge_detectors=False).flattened()
    for instruction in model:
        if instruction.type != "error":
            continue
        targets = instruction.targets_copy()
        detectors = [t.val for t in targets if t.is_relative_detector_id()]
        if all(d % (2 * code.num_vertices) < code.num_vertices for d in detectors):
            nodes = sorted(
                d // (2 * code.num_vertices) * code.num_vertices + d % (2 * code.num_vertices)
                for d in detectors
            )
            flips = sorted(t.val - 2 for t in targets if t.is_logical_observable_id())
            stim_mechanisms.append((nodes, flips, round(instruction.args_copy()[0], 12)))

    problem = build_problem(noise, distance)
    ours = [
        (
            sorted(nodes),
            [k for k, support in enumerate(problem.logical_supports) if edge in support],
            p,
        )
        for edge, nodes in enumerate(problem.edges.tolist())
    ]
    assert sorted(stim_mechanisms) == sorted(ours)


@pytest.mark.parametrize("name", ["pymatching", "fusion_blossom"])
@pytest.mark.parametrize("distance", [2, 3])
def test_baselines_find_a_minimum_weight_correction(name: str, distance: int) -> None:
    problem = build_problem("code_capacity", distance)
    edge_count = len(problem.edges)
    errors = (np.arange(2**edge_count)[:, None] >> np.arange(edge_count) & 1).astype(np.uint8)
    syndromes = problem.syndromes(errors)
    lightest: dict[bytes, int] = {}
    for syndrome, weight in zip(syndromes, errors.sum(axis=1).tolist(), strict=True):
        key = syndrome.tobytes()
        lightest[key] = min(weight, lightest.get(key, edge_count))
    batch = np.array([np.frombuffer(key, dtype=np.uint8) for key in lightest])
    corrections = DECODERS[name](problem.node_count, problem.edges).decode_batch(batch)
    np.testing.assert_array_equal(problem.syndromes(corrections), batch)
    assert corrections.sum(axis=1).tolist() == list(lightest.values())


def test_results_do_not_depend_on_workers_or_interruption(tmp_path) -> None:
    experiment = Experiment(
        name="demo",
        noise="phenomenological_periodic",
        decoders=("reference_weighted", "rust_weighted"),
        distances=(3, 4),
        probabilities=(0.03, 0.08),
        shots=700,
        seed=5,
    )

    def outcomes(path):
        rows = load_results(path)
        for row in rows:
            del row["decode_seconds"]
        return rows

    whole = run(experiment, tmp_path / "whole", workers=1)
    interrupted = run(experiment, tmp_path / "interrupted", workers=2)
    lines = interrupted.read_text().splitlines(keepends=True)
    interrupted.write_text("".join(lines[:5]))
    run(experiment, tmp_path / "interrupted", workers=2)
    assert outcomes(whole) == outcomes(interrupted)
    assert sum(row["syndrome_mismatches"] for row in outcomes(whole)) == 0
    # The two implementations fail on the same shots.
    assert sum(row["only_this_failed"] + row["only_first_failed"] for row in outcomes(whole)) == 0
    stored = json.loads(interrupted.with_suffix(".json").read_text())
    assert len(stored["runs"]) == 2


def test_threshold_fit_recovers_a_known_threshold() -> None:
    truth = Fit(
        p_th=0.099,
        nu=1.5,
        coefficients=(0.27, 1.6, 2.0),
        correction=0.02,
        omega=OMEGA,
        chi_squared=0.0,
        degrees_of_freedom=0,
    )
    distance, p = map(np.ravel, np.meshgrid([10.0, 18.0, 26.0, 34.0], np.linspace(0.092, 0.105, 9)))
    shots = np.full(len(p), 100_000.0)
    failures = np.random.default_rng(3).binomial(100_000, truth.predict(distance, p))
    estimate = estimate_threshold(Points(distance, p, shots, failures.astype(float)), bootstrap=100)
    low, high = estimate.main.interval
    assert low <= truth.p_th <= high
    assert high - low < 0.001
    assert estimate.main.fit.p_value > 0.01
