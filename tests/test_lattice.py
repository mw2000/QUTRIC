"""Check the toric code against properties computed from its GF(2) matrices alone."""

import numpy as np
import pytest

from qutric.lattice import MAX_DISTANCE, ToricCode, project_space_time, space_time_edges

DISTANCES = [2, 3, 4, 5, 8]


def rank(matrix):
    """Rank over GF(2), with each row packed into a Python integer."""
    pivots = {}
    for row in matrix:
        value = int("".join(map(str, row)), 2)
        for _ in range(len(row)):  # Each step clears the highest bit.
            if value.bit_length() not in pivots:
                break
            value ^= pivots[value.bit_length()]
        if value:
            pivots[value.bit_length()] = value
    return len(pivots)


def test_numbering_matches_a_hand_drawn_lattice():
    code = ToricCode(3)
    assert set(code.star_qubits[0]) == {0, 2, 9, 15}
    assert set(code.plaquette_qubits[8]) == {8, 2, 17, 15}
    assert set(code.primal_edges[5]) == {5, 3}  # h(1, 2) wraps to column 0
    assert set(code.dual_edges[1]) == {1, 7}  # h(0, 1) borders plaquettes in rows 0 and 2


@pytest.mark.parametrize("distance", DISTANCES)
def test_code_is_a_two_qubit_css_code(distance):
    code = ToricCode(distance)
    hx, hz = code.star_matrix.astype(int), code.plaquette_matrix.astype(int)
    lx, lz = code.logical_x.astype(int), code.logical_z.astype(int)
    assert not (hx @ hz.T % 2).any()
    for matrix, edges in ((hx, code.primal_edges), (hz, code.dual_edges)):
        assert (matrix.sum(axis=1) == 4).all()
        assert (matrix.sum(axis=0) == 2).all()
        assert rank(matrix) == distance**2 - 1  # the product of all of them is the identity
        for edge, ends in enumerate(edges):
            assert set(np.flatnonzero(matrix[:, edge])) == set(ends)
    assert not (hx @ lz.T % 2).any()
    assert not (hz @ lx.T % 2).any()
    assert (lx @ lz.T % 2 == np.eye(2)).all()
    assert rank(np.vstack([hx, lx])) == rank(np.vstack([hz, lz])) == distance**2 + 1


@pytest.mark.parametrize("distance", [2, 3])
@pytest.mark.parametrize("sector", ["x", "z"])
def test_exhaustive_homology_and_distance(distance, sector):
    code = ToricCode(distance)
    n = code.num_qubits
    patterns = (np.arange(2**n)[:, None] >> np.arange(n) & 1).astype(np.uint8)
    errors = np.zeros((2**n, 2 * n), dtype=np.uint8)
    errors[:, slice(0, n) if sector == "x" else slice(n, None)] = patterns
    cycles = ~code.syndrome(errors).any(axis=1)
    logical = code.logical_flips(errors).any(axis=1)
    assert cycles.sum() == 2 ** (distance**2 + 1)
    assert (cycles & ~logical).sum() == 2 ** (distance**2 - 1)
    assert patterns[cycles & logical].sum(axis=1).min() == distance


def test_error_layout_and_stabilizer_invariance():
    code = ToricCode(5)
    n = code.num_qubits
    rng = np.random.default_rng(20261224)
    errors = rng.integers(0, 2, (200, 2 * n), dtype=np.uint8)
    x_error, z_error = errors[:, :n].astype(int), errors[:, n:].astype(int)
    stars = z_error @ code.star_matrix.T % 2
    plaquettes = x_error @ code.plaquette_matrix.T % 2
    assert (code.syndrome(errors) == np.hstack([stars, plaquettes])).all()
    flips = np.hstack([x_error @ code.logical_z.T % 2, z_error @ code.logical_x.T % 2])
    assert (code.logical_flips(errors) == flips).all()

    x_stabilizers = rng.integers(0, 2, (200, n // 2)) @ code.star_matrix.astype(int) % 2
    z_stabilizers = rng.integers(0, 2, (200, n // 2)) @ code.plaquette_matrix.astype(int) % 2
    moved = errors ^ np.hstack([x_stabilizers, z_stabilizers]).astype(np.uint8)
    assert (code.syndrome(moved) == code.syndrome(errors)).all()
    assert (code.logical_flips(moved) == code.logical_flips(errors)).all()


def test_space_time_projection_keeps_the_total_syndrome():
    code, layers = ToricCode(3), 4
    nodes, qubits = code.num_vertices, code.num_qubits
    edges = space_time_edges(code.primal_edges, nodes, layers)
    assert len(edges) == layers * qubits + (layers - 1) * nodes
    assert edges[2 * qubits + 5].tolist() == [2 * nodes + 5, 2 * nodes + 3]
    assert edges[layers * qubits + nodes + 7].tolist() == [nodes + 7, 2 * nodes + 7]

    rng = np.random.default_rng(1)
    correction = rng.integers(0, 2, len(edges), dtype=np.uint8)
    detectors = np.zeros(layers * nodes, dtype=np.uint8)
    np.bitwise_xor.at(detectors, edges, correction[:, None])
    projected = project_space_time(correction, qubits, layers)
    total = np.bitwise_xor.reduce(detectors.reshape(layers, nodes), axis=0)
    assert (code.star_matrix.astype(int) @ projected % 2 == total).all()


@pytest.mark.parametrize("distance", [1, 0, -3, MAX_DISTANCE + 1])
def test_rejects_distance_out_of_range(distance):
    with pytest.raises(ValueError):
        ToricCode(distance)


def test_rejects_malformed_errors():
    code = ToricCode(2)
    with pytest.raises(ValueError):
        code.syndrome(np.full(16, 2, dtype=np.uint8))
    with pytest.raises(ValueError):
        code.syndrome(np.zeros(8, dtype=np.uint8))
    with pytest.raises(TypeError):
        code.syndrome(np.zeros(16))
