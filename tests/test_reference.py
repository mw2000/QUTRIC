"""Check the reference decoder against its paper's guarantees and a from-scratch growth model."""

from itertools import combinations

import numpy as np
import pytest

from qutric.lattice import ToricCode, project_space_time, space_time_edges
from qutric.reference import (
    DecodeMetrics,
    DecodingGraph,
    ReferenceDecoder,
    UnsatisfiableSyndromeError,
    decode_graph,
    evaluate_correction,
    evaluate_toric_correction,
)

GROWTHS = ["weighted", "weighted-edges", "uniform"]


def sectors(code):
    """Each sector's graph with the logical operators that its errors can flip."""
    return [
        (DecodingGraph(code.num_vertices, code.primal_edges), code.logical_x),
        (DecodingGraph(code.num_vertices, code.dual_edges), code.logical_z),
    ]


def space_time_sector(distance, layers):
    code = ToricCode(distance)
    nodes = code.num_vertices
    edges = space_time_edges(code.primal_edges, nodes, layers)
    time_edges = np.zeros((2, (layers - 1) * nodes), dtype=np.uint8)
    logicals = np.hstack([np.tile(code.logical_x, (1, layers)), time_edges])
    return DecodingGraph(layers * nodes, edges), logicals


def bits(length, ones):
    array = np.zeros(length, dtype=np.uint8)
    array[list(ones)] = 1
    return array


def random_multigraph(rng):
    """Sparse enough to be disconnected often, with parallel edges."""
    nodes = int(rng.integers(2, 25))
    edges = rng.integers(0, nodes, size=(int(rng.integers(1, 50)), 2))
    edges = edges[edges[:, 0] != edges[:, 1]]
    return DecodingGraph(nodes, edges.reshape(-1, 2))


def grow_from_scratch(graph, defects, erasure, growth):
    """Grow as the paper describes, recomputing every cluster from the edges at every step.

    Returns the step that completed each grown edge, or 0 for an erased one.
    """
    support = [2 * int(bit) for bit in erasure]
    completed_at = {edge: 0 for edge, bit in enumerate(erasure) if bit}
    last_grown = [0] * graph.node_count  # per node: the step that last grew its cluster
    # Every step but the last adds a half-edge, and an edge holds two.
    for step in range(1, 2 * graph.edge_count + 2):
        label = list(range(graph.node_count))
        for _ in range(graph.node_count):
            for edge, (u, v) in enumerate(graph.endpoints):
                if support[edge] == 2:
                    label[u] = label[v] = min(label[u], label[v])
        clusters = [[n for n in range(graph.node_count) if label[n] == c] for c in set(label)]
        for cluster in clusters:
            for node in cluster:
                last_grown[node] = max(last_grown[n] for n in cluster)
        odd = []
        for cluster in clusters:
            if sum(int(defects[n]) for n in cluster) % 2:
                boundary = [n for n in cluster if any(support[e] < 2 for e in graph.incident[n])]
                size = len(boundary)
                if growth == "weighted-edges":
                    ends = [n for e, s in enumerate(support) if s < 2 for n in graph.endpoints[e]]
                    size = sum(n in cluster for n in ends)
                odd.append((size, last_grown[cluster[0]], min(cluster), boundary))
        if not odd:
            return completed_at
        for _, _, _, boundary in odd if growth == "uniform" else [min(odd)]:
            for node in boundary:
                last_grown[node] = step
                for edge in graph.incident[node]:
                    support[edge] = min(2, support[edge] + 1)
                    if support[edge] == 2:
                        completed_at.setdefault(edge, step)
    raise AssertionError("growth did not stop")


def joining_edges(graph, completed_at):
    """The edges whose ends no earlier edge connects, ordered by completion step, then by ID."""
    joining, earlier = [], []
    for edge in sorted(completed_at, key=lambda e: (completed_at[e], e)):
        start, end = graph.endpoints[edge]
        reached = {start}
        for _ in range(graph.node_count):
            reached |= {n for pair in earlier if reached & set(pair) for n in pair}
        if end not in reached:
            joining.append(edge)
        earlier.append(graph.endpoints[edge])
    return joining


@pytest.mark.parametrize("growth", GROWTHS)
def test_growth_matches_a_model_without_union_find(growth):
    rng = np.random.default_rng(20261224)
    space_time, _ = space_time_sector(3, 3)
    torus = sectors(ToricCode(4))[0][0]
    for shot in range(450):
        graph = [torus, space_time, random_multigraph(rng)][shot % 3]
        error_rate, erasure_rate = rng.choice([0.02, 0.1, 0.3, 0.5]), rng.choice([0, 0.1, 0.4])
        erasure = (rng.random(graph.edge_count) < erasure_rate).astype(np.uint8)
        error = (rng.random(graph.edge_count) < error_rate).astype(np.uint8)
        defects = graph.syndrome_of(error)
        # decode_graph itself checks the syndrome and that the correction is inside `grown`.
        result = decode_graph(graph, defects, erasure, growth=growth, check_invariants=True)
        completed_at = grow_from_scratch(graph, defects, erasure, growth)
        expected = bits(graph.edge_count, completed_at)
        assert np.array_equal(result.grown, expected), f"shot {shot}"

        # The joining edges form a forest, so only one correction inside them fits the syndrome.
        joined = decode_graph(
            graph, defects, erasure, growth=growth, forest="joining", check_invariants=True
        )
        assert np.array_equal(joined.grown, expected), f"shot {shot}"
        outside = np.delete(joined.correction, joining_edges(graph, completed_at))
        assert not outside.any(), f"shot {shot}"


@pytest.mark.parametrize("growth", GROWTHS)
@pytest.mark.parametrize(
    ("distance", "errors", "erased"), [(3, 1, 0), (3, 0, 2), (4, 1, 1), (5, 2, 0)]
)
def test_corrects_everything_theorem_1_promises(distance, errors, erased, growth):
    """Theorem 1: s errors anywhere plus t erasures always succeed when t + 2s < distance."""
    assert erased + 2 * errors < distance
    for graph, logicals in sectors(ToricCode(distance)):
        edges = range(graph.edge_count)
        for lost in combinations(edges, erased):
            erasure = bits(graph.edge_count, lost)
            for flipped in combinations(edges, errors):
                for count in range(erased + 1):
                    for hidden in combinations(lost, count):
                        error = bits(graph.edge_count, flipped)
                        error[list(hidden)] ^= 1
                        syndrome = graph.syndrome_of(error)
                        result = decode_graph(graph, syndrome, erasure, growth=growth)
                        outcome = evaluate_correction(graph, logicals, error, result.correction)
                        assert outcome.success, (flipped, lost, hidden)


def test_corrects_every_single_fault_in_space_time():
    graph, logicals = space_time_sector(3, 4)
    code = ToricCode(3)
    for edge in range(graph.edge_count):
        error = bits(graph.edge_count, [edge])
        correction = decode_graph(graph, graph.syndrome_of(error)).correction
        assert evaluate_correction(graph, logicals, error, correction).success
        data = project_space_time(error ^ correction, code.num_qubits, 4)
        assert not (data[code.star_qubits].sum(axis=1) % 2).any()


def test_pure_erasure_decoding_is_maximum_likelihood():
    """Every erasure of the L = 2 code: success is 1 / (number of equally likely classes)."""
    graph, logicals = sectors(ToricCode(2))[0]
    for mask in range(2**graph.edge_count):
        lost = [edge for edge in range(graph.edge_count) if mask >> edge & 1]
        erasure = bits(graph.edge_count, lost)
        successes, classes = 0, set()
        for choice in range(2 ** len(lost)):
            error = bits(graph.edge_count, [e for i, e in enumerate(lost) if choice >> i & 1])
            syndrome = graph.syndrome_of(error)
            if not syndrome.any():
                classes.add(tuple(logicals @ error % 2))
            result = decode_graph(graph, syndrome, erasure)
            assert np.array_equal(result.grown, erasure), "an erasure alone must not grow"
            successes += evaluate_correction(graph, logicals, error, result.correction).success
        assert successes * len(classes) == 2 ** len(lost)


def test_toric_decoder_keeps_sector_order_and_counts_metrics():
    decoder = ReferenceDecoder(5)
    code = decoder.code
    rng = np.random.default_rng(7)
    errors = (rng.random((40, 2 * code.num_qubits)) < 0.08).astype(np.uint8)
    erasures = (rng.random((40, code.num_qubits)) < 0.05).astype(np.uint8)
    syndromes = code.syndrome(errors)
    metrics = DecodeMetrics()
    corrections = decoder.decode_batch(syndromes, erasures, metrics=metrics)
    assert np.array_equal(code.syndrome(corrections), syndromes)
    for error, correction in zip(errors, corrections, strict=True):
        metrics.record_outcome(evaluate_toric_correction(code, error, correction))
    assert metrics.sectors_decoded == 80
    assert metrics.defects == syndromes.sum()
    assert metrics.correction_weight == corrections.sum()
    assert metrics.logical_successes + metrics.logical_failures == 40
    assert metrics.inconsistent_corrections == 0

    # A logical operator has no syndrome, so the decoder cannot see it and must fail.
    for index, logical in enumerate([code.logical_x[0], code.logical_x[1]]):
        error = np.concatenate([logical, np.zeros_like(logical)])
        outcome = evaluate_toric_correction(code, error, decoder.decode(code.syndrome(error)))
        assert outcome.logical_failure
        assert outcome.flips.tolist() == [index == 0, index == 1, 0, 0]


def test_inconsistent_correction_is_not_a_logical_failure():
    code = ToricCode(3)
    error = bits(2 * code.num_qubits, [0])
    outcome = evaluate_toric_correction(code, error, np.zeros_like(error))
    assert not outcome.syndrome_consistent
    assert not outcome.success
    assert not outcome.logical_failure


@pytest.mark.parametrize("growth", GROWTHS)
def test_rejects_impossible_and_malformed_input(growth):
    graph = DecodingGraph(4, [(0, 1), (0, 1), (2, 3)])  # two components, one parallel pair
    for ones in ([0], [0, 2]):  # odd overall, then odd in each component
        with pytest.raises(UnsatisfiableSyndromeError):
            decode_graph(graph, bits(4, ones), growth=growth)
    with pytest.raises(ValueError, match="length 4"):
        decode_graph(graph, bits(5, []), growth=growth)
    with pytest.raises(ValueError, match="only 0 and 1"):
        decode_graph(graph, np.full(4, 2, dtype=np.uint8), growth=growth)
    with pytest.raises(ValueError, match="forest must be one of"):
        decode_graph(graph, bits(4, []), growth=growth, forest="tree")
    with pytest.raises(ValueError, match="self-loops"):
        DecodingGraph(2, [(1, 1)])
