"""Check the qutrit decoder against GF(3) algebra, its distance and a from-scratch growth model."""

from itertools import combinations, product

import numpy as np
import pytest

from qutric.qutrit import project_space_time, space_time_edges
from qutric.qutrit.reference import (
    DirectedGraph,
    ReferenceDecoder,
    UnsatisfiableSyndromeError,
    decode_graph,
)
from simulations.qutrit_oracle import sector

GROWTHS = ["weighted", "weighted-edges", "uniform"]
FORESTS = ["search", "joining"]


def graph_of(code):
    return DirectedGraph(len(code.checks), code.edges())


def signed_incidence(graph):
    """The check matrix over the integers, built without the graph's own syndrome."""
    tails, heads = np.array(graph.endpoints).reshape(-1, 2).T
    nodes = np.arange(graph.node_count)[:, None]
    return (nodes == tails).astype(int) - (nodes == heads).astype(int)


def space_time_graph(distance, layers):
    nodes = distance**2
    return DirectedGraph(
        layers * nodes, space_time_edges(sector(distance, "z").edges(), nodes, layers)
    )


def random_multigraph(rng):
    """Sparse enough to be disconnected often, with parallel and opposite edges."""
    nodes = int(rng.integers(2, 25))
    edges = rng.integers(0, nodes, size=(int(rng.integers(1, 50)), 2))
    return DirectedGraph(nodes, edges[edges[:, 0] != edges[:, 1]])


def sparse(length, powers):
    array = np.zeros(length, dtype=np.uint8)
    for position, power in powers:
        array[position] = (array[position] + power) % 3
    return array


def grow_from_scratch(graph, charges, erasure, growth):
    """Apply the documented rules, recomputing every cluster from the edges at every step.

    Returns the step that completed each grown edge, or 0 for an erased one.
    """
    support = [2 * int(bit) for bit in erasure]
    completed_at = {edge: 0 for edge, bit in enumerate(erasure) if bit}
    last_grown = [0] * graph.node_count  # per node: the step that last grew its cluster
    # Every step but the last adds a half-edge, and an edge holds two.
    for step in range(1, 2 * graph.edge_count + 2):
        label = list(range(graph.node_count))
        for _ in range(graph.node_count):
            for edge in completed_at:
                u, v = graph.endpoints[edge]
                label[u] = label[v] = min(label[u], label[v])
        charged = []
        for lowest in set(label):
            cluster = [n for n in range(graph.node_count) if label[n] == lowest]
            for node in cluster:
                last_grown[node] = max(last_grown[n] for n in cluster)
            if sum(int(charges[n]) for n in cluster) % 3 == 0:
                continue
            boundary = [n for n in cluster if any(support[e] < 2 for e in graph.incident[n])]
            size = len(boundary)
            if growth == "weighted-edges":
                ends = [n for e, s in enumerate(support) if s < 2 for n in graph.endpoints[e]]
                size = sum(n in cluster for n in ends)
            charged.append((size, last_grown[lowest], lowest, boundary))
        if not charged:
            return completed_at
        for _, _, _, boundary in charged if growth == "uniform" else [min(charged)]:
            for node in boundary:
                last_grown[node] = step
                for edge in graph.incident[node]:
                    support[edge] = min(2, support[edge] + 1)
                    if support[edge] == 2:
                        completed_at.setdefault(edge, step)
    raise AssertionError("growth did not stop")


def forest_edges(graph, completed_at, forest):
    """The documented forest of the grown edges, found without union-find."""
    kept = []
    if forest == "joining":
        for edge in sorted(completed_at, key=lambda e: (completed_at[e], e)):
            start, end = graph.endpoints[edge]
            reached = {start}
            for _ in range(graph.node_count):
                reached |= {n for e in kept for n in graph.endpoints[e]
                            if reached & set(graph.endpoints[e])}  # fmt: skip
            if end not in reached:
                kept.append(edge)
        return kept
    seen = set()
    for start in range(graph.node_count):
        queue = [] if start in seen else [start]
        seen.add(start)
        while queue:
            node = queue.pop(0)
            for edge in sorted(completed_at):
                ends = graph.endpoints[edge]
                if node in ends and not set(ends) <= seen:
                    kept.append(edge)
                    seen |= set(ends)
                    queue.append(sum(ends) - node)
    return kept


@pytest.mark.parametrize("growth", GROWTHS)
def test_follows_the_documented_rules_exactly(growth):
    """Correction and growth on 2D, 3D and random graphs, with unrelated erasures.

    A forest allows only one correction, so its edges and the syndrome fix every trit.
    """
    rng = np.random.default_rng(20261225)
    space_time = space_time_graph(3, 3)
    torus = graph_of(sector(4, "x"))
    for shot in range(300):
        graph = [torus, space_time, random_multigraph(rng)][shot % 3]
        error_rate, erasure_rate = rng.choice([0.02, 0.1, 0.3, 0.6]), rng.choice([0, 0.1, 0.4])
        erasure = (rng.random(graph.edge_count) < erasure_rate).astype(np.uint8)
        error = rng.integers(1, 3, graph.edge_count, dtype=np.uint8)
        error[rng.random(graph.edge_count) >= error_rate] = 0
        checks = signed_incidence(graph)
        charges = (checks @ error % 3).astype(np.uint8)
        assert np.array_equal(graph.syndrome_of(error), charges)
        completed_at = grow_from_scratch(graph, charges, erasure, growth)
        for forest in FORESTS:
            result = decode_graph(graph, charges, erasure, growth=growth, forest=forest)
            assert np.flatnonzero(result.grown).tolist() == sorted(completed_at), f"shot {shot}"
            outside = np.delete(result.correction, forest_edges(graph, completed_at, forest))
            assert not outside.any(), f"shot {shot}"
            assert np.array_equal(checks @ result.correction % 3, charges), f"shot {shot}"


@pytest.mark.parametrize("growth", GROWTHS)
@pytest.mark.parametrize("forest", FORESTS)
@pytest.mark.parametrize(
    ("distance", "errors", "erased"), [(3, 1, 0), (3, 0, 2), (4, 1, 1), (5, 2, 0)]
)
def test_corrects_everything_within_the_distance(distance, errors, erased, growth, forest):
    """Every s errors anywhere plus t erasures, with every power, when t + 2s < distance."""
    assert erased + 2 * errors < distance
    for name in "xz":
        code = sector(distance, name)
        graph = graph_of(code)
        edges = range(graph.edge_count)
        for lost in combinations(edges, erased):
            erasure = sparse(graph.edge_count, [(edge, 1) for edge in lost])
            for wrong in combinations(edges, errors):
                for powers in product((1, 2), repeat=errors):
                    for hidden in product((0, 1, 2), repeat=erased):
                        where = [*zip(wrong, powers, strict=True), *zip(lost, hidden, strict=True)]
                        error = sparse(graph.edge_count, where)
                        result = decode_graph(
                            graph, code.syndrome(error), erasure, growth=growth, forest=forest
                        )
                        residual = error.astype(int) - result.correction
                        assert not code.syndrome(residual).any(), where
                        assert code.logical_class(residual) == 0, where


def test_corrects_every_single_fault_in_space_time():
    code, graph = sector(3, "z"), space_time_graph(3, 4)
    for edge, power in product(range(graph.edge_count), (1, 2)):
        error = sparse(graph.edge_count, [(edge, power)])
        correction = decode_graph(graph, graph.syndrome_of(error)).correction
        residual = project_space_time((error + 3 - correction) % 3, 18, 4).astype(int)
        assert not code.syndrome(residual).any()
        assert code.logical_class(residual) == 0


def test_pure_erasure_decoding_is_maximum_likelihood():
    """Every erasure of the L = 2 code: success is 1 / (number of equally likely classes)."""
    code = sector(2, "z")
    graph = graph_of(code)
    errors = np.array(list(product((0, 1, 2), repeat=8)), dtype=np.uint8)
    for erasure in np.array(list(product((0, 1), repeat=8)), dtype=np.uint8):
        inside = errors[~errors[:, erasure == 0].any(axis=1)]
        corrections, classes, successes = {}, set(), 0
        for error in inside:
            syndrome = code.syndrome(error)
            if not syndrome.any():
                classes.add(code.logical_class(error))
            if syndrome.tobytes() not in corrections:
                result = decode_graph(graph, syndrome, erasure)
                assert np.array_equal(result.grown, erasure), "an erasure alone must not grow"
                corrections[syndrome.tobytes()] = result.correction.astype(int)
            successes += code.logical_class(error - corrections[syndrome.tobytes()]) == 0
        assert successes * len(classes) == len(inside)


@pytest.mark.parametrize("growth", GROWTHS)
def test_three_equal_charges_are_neutral_and_two_are_not(growth):
    star = DirectedGraph(5, [(0, 1), (2, 0), (0, 3), (3, 4)])
    result = decode_graph(star, np.array([0, 1, 1, 1, 0], dtype=np.uint8), growth=growth)
    assert result.correction.tolist() == [2, 1, 2, 0]
    path = DirectedGraph(3, [(0, 1), (2, 1)])
    result = decode_graph(path, np.array([1, 1, 1], dtype=np.uint8), growth=growth)
    assert result.correction.tolist() == [1, 1]
    with pytest.raises(UnsatisfiableSyndromeError):
        decode_graph(path, np.array([1, 0, 1], dtype=np.uint8), growth=growth)


def test_toric_decoder_keeps_the_sector_order():
    """The decoder, on QUTRIC's lattice, against the oracle's checks and logicals."""
    decoder = ReferenceDecoder(5)
    x, z = sector(5, "x"), sector(5, "z")
    rng = np.random.default_rng(7)
    errors = rng.integers(1, 3, (40, 100), dtype=np.uint8) * (rng.random((40, 100)) < 0.06)
    erasures = (rng.random((40, 50)) < 0.05).astype(np.uint8)
    syndromes = np.array([np.concatenate([z.syndrome(e[50:]), x.syndrome(e[:50])]) for e in errors])
    corrections = decoder.decode_batch(syndromes, erasures)
    successes = 0
    for error, correction, syndrome in zip(errors, corrections, syndromes, strict=True):
        assert np.array_equal(z.syndrome(correction[50:]), syndrome[:25])
        assert np.array_equal(x.syndrome(correction[:50]), syndrome[25:])
        residual = error.astype(int) - correction
        success = x.logical_class(residual[:50]) == z.logical_class(residual[50:]) == 0
        shifts = decoder.code.logical_shifts(np.stack([error, correction]))
        assert np.array_equal(shifts[0], shifts[1]) == success
        successes += success
    assert successes >= 30, "random guessing succeeds once in 81 shots"


def test_rejects_malformed_input():
    graph = DirectedGraph(3, [(0, 1), (1, 2)])
    fine = np.zeros(3, dtype=np.uint8)
    with pytest.raises(ValueError, match="only 0, 1 and 2"):
        decode_graph(graph, np.full(3, 3, dtype=np.uint8))
    with pytest.raises(ValueError, match="length 3"):
        decode_graph(graph, np.zeros(4, dtype=np.uint8))
    with pytest.raises(TypeError, match="uint8"):
        decode_graph(graph, np.zeros(3, dtype=np.int64))
    with pytest.raises(ValueError, match="only 0 and 1"):
        decode_graph(graph, fine, np.full(2, 2, dtype=np.uint8))
    with pytest.raises(ValueError, match="growth must be one of"):
        decode_graph(graph, fine, growth="fast")
    with pytest.raises(ValueError, match="forest must be one of"):
        decode_graph(graph, fine, forest="tree")
