"""qutric.lattice against geometry and a round-by-round measurement simulation."""

import numpy as np
import pytest

from qutric.lattice import ToricCode, project_space_time, space_time_edges
from simulations.oracle import sector
from simulations.simulator import Random
from simulations.spacetime import edges, measure, split


@pytest.mark.parametrize("distance", [2, 3, 4, 7])
def test_lattice_matches_geometry(distance):
    code = ToricCode(distance)
    x_sector, z_sector = sector(distance, "x"), sector(distance, "z")
    np.testing.assert_array_equal(code.star_matrix, z_sector.checks)
    np.testing.assert_array_equal(code.plaquette_matrix, x_sector.checks)
    for graph, checks in (
        (code.primal_edges, z_sector.checks),
        (code.dual_edges, x_sector.checks),
    ):
        ends = [np.flatnonzero(column).tolist() for column in checks.T]
        assert [sorted(pair) for pair in graph.tolist()] == ends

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
@pytest.mark.parametrize("name", ["x", "z"])
def test_space_time_graph_matches_repeated_measurement(distance, layers, name):
    """Simulate each round, then check the graph reports the same detectors."""
    nodes, data = distance**2, 2 * distance**2
    code = ToricCode(distance)
    sector_edges = code.dual_edges if name == "x" else code.primal_edges
    graph = space_time_edges(sector_edges, nodes, layers)
    np.testing.assert_array_equal(np.sort(graph, axis=1), edges(distance, layers, name))
    for seed in range(20):
        fault = (Random(seed, distance, layers).uniform(len(graph)) < 0.2).astype(np.uint8)
        from_graph = np.zeros(layers * nodes, dtype=np.int64)
        np.add.at(from_graph, graph[fault.astype(bool)].ravel(), 1)
        np.testing.assert_array_equal(from_graph % 2, measure(distance, layers, name, fault))
        accumulated = split(distance, layers, fault)[0].sum(axis=0) % 2
        np.testing.assert_array_equal(project_space_time(fault, data, layers), accumulated)
