"""Check the qutrit toric code against GF(3) linear algebra and against real state vectors."""

import itertools

import numpy as np
import pytest

from qutric.lattice import MAX_DISTANCE
from qutric.qutrit import QutritToricCode, project_space_time, space_time_edges

DISTANCES = [2, 3, 4, 5, 8]
OMEGA = np.exp(2j * np.pi / 3)


def rank(matrix):
    """Rank over GF(3) by Gaussian elimination."""
    rows = matrix.astype(int) % 3
    pivots = 0
    for column in range(rows.shape[1]):
        candidates = np.flatnonzero(rows[pivots:, column])
        if len(candidates) == 0:
            continue
        rows[[pivots, pivots + candidates[0]]] = rows[[pivots + candidates[0], pivots]]
        rows[pivots] = rows[pivots] * rows[pivots, column] % 3  # 1 and 2 are their own inverses.
        others = np.arange(len(rows)) != pivots
        rows[others] = (rows[others] - np.outer(rows[others, column], rows[pivots])) % 3
        pivots += 1
        if pivots == len(rows):
            break
    return pivots


def incidence(edges, num_nodes):
    """The matrix of a directed graph: +1 at each tail and -1 at each head."""
    matrix = np.zeros((num_nodes, len(edges)), dtype=int)
    for edge, (tail, head) in enumerate(edges):
        matrix[tail, edge] += 1
        matrix[head, edge] -= 1
    return matrix % 3


def signed(row):
    return {int(edge): (1 if row[edge] == 1 else -1) for edge in np.flatnonzero(row)}


def test_signs_match_a_hand_drawn_lattice():
    code = QutritToricCode(3)
    assert signed(code.star_matrix[4]) == {4: 1, 13: 1, 3: -1, 10: -1}
    assert signed(code.plaquette_matrix[4]) == {4: 1, 14: 1, 7: -1, 13: -1}
    # Vertex (0, 0) reaches h(0, 2) and v(2, 0) through the wrap, and plaquette (2, 2) reaches
    # v(2, 0) and h(0, 2).
    assert signed(code.star_matrix[0]) == {0: 1, 9: 1, 2: -1, 15: -1}
    assert signed(code.plaquette_matrix[8]) == {8: 1, 15: 1, 2: -1, 17: -1}


@pytest.mark.parametrize("distance", DISTANCES)
def test_code_is_a_two_qutrit_css_code(distance):
    code = QutritToricCode(distance)
    hx, hz = code.star_matrix.astype(int), code.plaquette_matrix.astype(int)
    lx, lz = code.logical_x.astype(int), code.logical_z.astype(int)
    assert not (hx @ hz.T % 3).any()
    for matrix, edges in ((hx, code.primal_edges), (hz, code.dual_edges)):
        assert (np.count_nonzero(matrix, axis=1) == 4).all()
        assert (matrix == incidence(edges, code.num_vertices)).all()
        assert not (matrix.sum(axis=0) % 3).any()  # the charges of each sector sum to 0
        assert rank(matrix) == distance**2 - 1
    assert not (hx @ lz.T % 3).any()
    assert not (hz @ lx.T % 3).any()
    assert (lx @ lz.T % 3 == np.eye(2)).all()
    assert rank(np.vstack([hx, lx])) == rank(np.vstack([hz, lz])) == distance**2 + 1


def sector_errors(patterns, sector):
    empty = np.zeros_like(patterns)
    return np.hstack([patterns, empty] if sector == "x" else [empty, patterns])


@pytest.mark.parametrize("sector", ["x", "z"])
def test_exhaustive_homology_at_distance_2(sector):
    code = QutritToricCode(2)
    patterns = np.array(list(itertools.product(range(3), repeat=8)), dtype=np.uint8)
    errors = sector_errors(patterns, sector)
    cycles = ~code.syndrome(errors).any(axis=1)
    logical = code.logical_shifts(errors).any(axis=1)
    assert cycles.sum() == 3**5
    assert (cycles & ~logical).sum() == 3**3


@pytest.mark.parametrize("distance", [2, 3, 4])
@pytest.mark.parametrize("sector", ["x", "z"])
def test_no_logical_operator_is_shorter_than_the_distance(distance, sector):
    code = QutritToricCode(distance)
    for weight in range(1, distance):
        edges = np.array(list(itertools.combinations(range(code.num_qutrits), weight)))
        powers = np.array(list(itertools.product([1, 2], repeat=weight)), dtype=np.uint8)
        patterns = np.zeros((len(powers), len(edges), code.num_qutrits), dtype=np.uint8)
        for index, power in enumerate(powers):
            np.put_along_axis(patterns[index], edges, power[None, :], axis=1)
        errors = sector_errors(patterns.reshape(-1, code.num_qutrits), sector)
        cycles = ~code.syndrome(errors).any(axis=1)
        assert not code.logical_shifts(errors[cycles]).any()


def test_error_layout_and_stabilizer_invariance():
    code = QutritToricCode(5)
    n = code.num_qutrits
    rng = np.random.default_rng(20261225)
    errors = rng.integers(0, 3, (200, 2 * n), dtype=np.uint8)
    x_powers, z_powers = errors[:, :n].astype(int), errors[:, n:].astype(int)
    stars = z_powers @ code.star_matrix.T % 3
    plaquettes = x_powers @ code.plaquette_matrix.T % 3
    assert (code.syndrome(errors) == np.hstack([stars, plaquettes])).all()
    shifts = np.hstack([x_powers @ code.logical_z.T % 3, z_powers @ code.logical_x.T % 3])
    assert (code.logical_shifts(errors) == shifts).all()

    x_stabilizers = rng.integers(0, 3, (200, n // 2)) @ code.star_matrix.astype(int)
    z_stabilizers = rng.integers(0, 3, (200, n // 2)) @ code.plaquette_matrix.astype(int)
    moved = ((errors + np.hstack([x_stabilizers, z_stabilizers])) % 3).astype(np.uint8)
    assert (code.syndrome(moved) == code.syndrome(errors)).all()
    assert (code.logical_shifts(moved) == code.logical_shifts(errors)).all()


def test_long_logical_operators_do_not_overflow():
    code = QutritToricCode(200)  # 200 powers of 2 sum to 400, which does not fit in uint8.
    error = np.full(2 * code.num_qutrits, 2, dtype=np.uint8)
    assert code.logical_shifts(error).tolist() == [400 % 3] * 4


def apply(state, x_powers, z_powers):
    """Apply X^x Z^z to a state with one axis of length 3 per qutrit: Z first, then X."""
    for axis, (x, z) in enumerate(zip(x_powers, z_powers, strict=True)):
        phases = OMEGA ** (int(z) * np.arange(3))
        state = state * phases.reshape([3 if other == axis else 1 for other in range(state.ndim)])
        state = np.roll(state, int(x), axis=axis)  # X|j> = |j+1>
    return state


@pytest.mark.parametrize("basis", ["x", "z"])
def test_signs_match_measured_eigenvalues_of_a_state_vector(basis):
    """An error turns the outcome of a Z-type operator into ω^s and of an X-type one into ω^-s."""
    code = QutritToricCode(2)
    n = code.num_qutrits
    empty = np.zeros(n, dtype=np.uint8)
    checks = [(row, empty) for row in code.star_matrix]
    checks += [(empty, row) for row in code.plaquette_matrix]
    signs = [-1] * 4 + [1] * 4
    if basis == "z":
        operators, signs = checks + [(empty, row) for row in code.logical_z], [*signs, 1, 1]
    else:
        operators, signs = checks + [(row, empty) for row in code.logical_x], [*signs, -1, -1]
    rng = np.random.default_rng(7)
    state = rng.normal(size=(3,) * n) + 1j * rng.normal(size=(3,) * n)
    for operator in operators:  # Project onto eigenvalue 1.
        once = apply(state, *operator)
        state = state + once + apply(once, *operator)
        state /= np.linalg.norm(state)
    for error in rng.integers(0, 3, (20, 2 * n), dtype=np.uint8):
        damaged = apply(state, error[:n], error[n:])
        shifts = code.logical_shifts(error)[slice(0, 2) if basis == "z" else slice(2, 4)]
        charges = np.concatenate([code.syndrome(error), shifts])
        for operator, sign, charge in zip(operators, signs, charges, strict=True):
            outcome = np.vdot(damaged, apply(damaged, *operator))
            assert np.isclose(outcome, OMEGA ** (sign * int(charge)))


@pytest.mark.parametrize("distance", [2, 3])
@pytest.mark.parametrize("sector", ["star", "plaquette"])
def test_space_time_graph_explains_repeated_noisy_measurements(distance, sector):
    code, layers = QutritToricCode(distance), 4
    nodes, qutrits = code.num_vertices, code.num_qutrits
    is_star = sector == "star"
    sector_edges = code.primal_edges if is_star else code.dual_edges
    matrix = (code.star_matrix if is_star else code.plaquette_matrix).astype(int)
    edges = space_time_edges(sector_edges, nodes, layers)
    assert edges[layers * qutrits + nodes + 3].tolist() == [nodes + 3, 2 * nodes + 3]

    rng = np.random.default_rng(1)
    data = rng.integers(0, 3, (layers, qutrits), dtype=np.uint8)
    wrong = rng.integers(0, 3, (layers, nodes), dtype=np.uint8)
    wrong[-1] = 0  # The last round is perfect.
    outcomes = (np.cumsum(data, axis=0) @ matrix.T + wrong) % 3
    detectors = np.diff(outcomes, axis=0, prepend=0) % 3
    error = np.concatenate([data.ravel(), wrong[:-1].ravel()])
    assert (incidence(edges, layers * nodes) @ error % 3 == detectors.ravel()).all()

    projected = project_space_time(error, qutrits, layers)
    assert (projected == data.sum(axis=0) % 3).all()
    assert (matrix @ projected % 3 == detectors.sum(axis=0) % 3).all()


@pytest.mark.parametrize("distance", [1, 0, -3, MAX_DISTANCE + 1])
def test_rejects_distance_out_of_range(distance):
    with pytest.raises(ValueError):
        QutritToricCode(distance)


def test_rejects_malformed_errors():
    code = QutritToricCode(2)
    with pytest.raises(ValueError):
        code.syndrome(np.full(16, 3, dtype=np.uint8))
    with pytest.raises(ValueError):
        code.syndrome(np.zeros(8, dtype=np.uint8))
    with pytest.raises(TypeError):
        code.syndrome(np.zeros(16))
    with pytest.raises(ValueError):
        project_space_time(np.zeros(16, dtype=np.uint8), 8, 2)  # The time edges are missing.
