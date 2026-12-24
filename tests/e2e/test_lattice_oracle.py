"""qutric.lattice against geometry and a round-by-round measurement simulation."""

import numpy as np
import pytest

from qutric.lattice import ToricCode, project_space_time, space_time_edges
from simulations.oracle import sector
from simulations.simulator import Random


@pytest.mark.parametrize("distance", [2, 3, 4, 7])
def test_lattice_matches_geometry(distance):
    code = ToricCode(distance)
    x_sector, z_sector = sector(distance, "x"), sector(distance, "z")
    np.testing.assert_array_equal(code.star_matrix, z_sector.checks)
    np.testing.assert_array_equal(code.plaquette_matrix, x_sector.checks)
    for edges, checks in (
        (code.primal_edges, z_sector.checks),
        (code.dual_edges, x_sector.checks),
    ):
        ends = [np.flatnonzero(column).tolist() for column in checks.T]
        assert [sorted(pair) for pair in edges.tolist()] == ends

    x_error, z_error = (Random(1, distance).uniform(4 * distance**2) < 0.5).reshape(2, -1)
    error = np.concatenate([x_error, z_error]).astype(np.uint8)
    np.testing.assert_array_equal(
        code.syndrome(error),
        np.concatenate([z_sector.syndrome(z_error), x_sector.syndrome(x_error)]),
    )
    np.testing.assert_array_equal(
        code.logical_flips(error),
        np.concatenate([x_sector.logicals @ x_error % 2, z_sector.logicals @ z_error % 2]),
    )


@pytest.mark.parametrize(("distance", "layers"), [(2, 1), (3, 4), (5, 3)])
def test_space_time_graph_matches_repeated_measurement(distance, layers):
    """Simulate each round, then check the graph reports the same detectors."""
    checks, data = distance**2, 2 * distance**2
    primal = sector(distance, "z")
    edges = space_time_edges(ToricCode(distance).primal_edges, checks, layers)
    for seed in range(20):
        rng = Random(seed, distance, layers)
        new_errors = rng.uniform(layers * data).reshape(layers, data) < 0.2
        wrong = rng.uniform(layers * checks).reshape(layers, checks) < 0.2
        wrong[-1] = False  # The last round is noiseless.

        accumulated = np.zeros(data, dtype=bool)
        previous = np.zeros(checks, dtype=bool)
        detectors = []
        for round_errors, round_wrong in zip(new_errors, wrong, strict=True):
            accumulated ^= round_errors
            outcome = primal.syndrome(accumulated).astype(bool) ^ round_wrong
            detectors.append(outcome ^ previous)
            previous = outcome

        fault = np.concatenate([new_errors.ravel(), wrong[:-1].ravel()]).astype(np.uint8)
        from_graph = np.zeros(layers * checks, dtype=np.int64)
        np.add.at(from_graph, edges[fault.astype(bool)].ravel(), 1)
        np.testing.assert_array_equal(from_graph % 2, np.concatenate(detectors))
        np.testing.assert_array_equal(project_space_time(fault, data, layers), accumulated)
