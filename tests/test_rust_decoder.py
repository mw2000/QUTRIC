"""Differential tests of the Rust decoders against the Python reference.

Both follow the same rules for every choice the paper leaves open, so their corrections must be
equal bit for bit, not just equivalent. The assertion message holds the seed that replays a failure.
"""

import numpy as np
import pytest

from qutric import GraphUnionFindDecoder, LogicalUnionFindDecoder, ToricCode, UnionFindDecoder
from qutric.lattice import space_time_edges
from qutric.reference import DecodeMetrics, DecodingGraph, ReferenceDecoder, decode_graph

GROWTHS = ["weighted", "weighted-edges", "uniform"]
FORESTS = ["search", "joining"]


def random_graph(rng: np.random.Generator) -> tuple[int, np.ndarray]:
    """A torus sector, a space-time graph, or a random multigraph that may be disconnected."""
    kind = rng.integers(3)
    if kind == 2:
        nodes = int(rng.integers(2, 40))
        first = rng.integers(nodes, size=rng.integers(1, 100))
        second = (first + rng.integers(1, nodes, size=len(first))) % nodes
        return nodes, np.stack([first, second], axis=1)
    code = ToricCode(int(rng.integers(2, 8)))
    edges = code.primal_edges if rng.integers(2) else code.dual_edges
    layers = int(rng.integers(1, 6)) if kind == 1 else 1
    return layers * code.num_vertices, space_time_edges(edges, code.num_vertices, layers)


@pytest.mark.parametrize("forest", FORESTS)
@pytest.mark.parametrize("growth", GROWTHS)
def test_graph_corrections_and_work_match_the_reference(growth, forest):
    for seed in range(1500):
        rng = np.random.default_rng(seed)
        nodes, edges = random_graph(rng)
        graph = DecodingGraph(nodes, edges)
        error = (rng.random(len(edges)) < rng.choice([0.02, 0.1, 0.2, 0.5])).astype(np.uint8)
        syndrome = graph.syndrome_of(error)
        erased = rng.choice([0.0, 0.0, 0.1, 0.5])
        erasure = (rng.random(len(edges)) < erased).astype(np.uint8) if erased else None

        metrics = DecodeMetrics()
        rules = {"growth": growth, "forest": forest}
        expected = decode_graph(graph, syndrome, erasure, **rules, metrics=metrics)
        decoder = GraphUnionFindDecoder(nodes, edges, **rules)
        correction, work = decoder.decode_with_metrics(syndrome, erasure)
        np.testing.assert_array_equal(correction, expected.correction, f"{seed=}")
        for name in (
            "defects",
            "growth_iterations",
            "half_edges_grown",
            "merges",
            "max_cluster_size",
        ):
            assert work[name] == getattr(metrics, name), f"{name}, {seed=}"


@pytest.mark.parametrize("forest", FORESTS)
@pytest.mark.parametrize("growth", GROWTHS)
@pytest.mark.parametrize(
    ("distance", "rate"), [(2, 0.2), (3, 0.1), (5, 0.1), (12, 0.1), (24, 0.095)]
)
def test_toric_batches_match_the_reference(distance, rate, growth, forest):
    code = ToricCode(distance)
    rng = np.random.default_rng(distance)
    shots = 40
    errors = (rng.random((shots, 2 * code.num_qubits)) < rate).astype(np.uint8)
    syndromes = code.syndrome(errors)
    erasures = (rng.random((shots, code.num_qubits)) < 0.05).astype(np.uint8)
    reference = ReferenceDecoder(distance, growth, forest=forest)
    decoder = UnionFindDecoder(distance, growth=growth, forest=forest)
    for erased in (None, erasures):
        corrections = decoder.decode_batch(syndromes, erased)
        np.testing.assert_array_equal(corrections, reference.decode_batch(syndromes, erased))


@pytest.mark.parametrize("forest", FORESTS)
@pytest.mark.parametrize("growth", GROWTHS)
def test_logical_flips_equal_those_of_the_reference_correction(growth, forest):
    """Random masks, unlike real logicals, make almost every loop count as a wrap."""
    peeled = unpeeled = 0
    for seed in range(1500):
        rng = np.random.default_rng(seed)
        nodes, edges = random_graph(rng)
        graph = DecodingGraph(nodes, edges)
        error = (rng.random(len(edges)) < rng.choice([0.02, 0.1, 0.2, 0.5])).astype(np.uint8)
        syndrome = graph.syndrome_of(error)
        erased = rng.choice([0.0, 0.0, 0.1, 0.5])
        erasure = (rng.random(len(edges)) < erased).astype(np.uint8) if erased else None
        density = rng.choice([0.05, 0.5])
        logicals = (rng.random((rng.integers(9), len(edges))) < density).astype(np.uint8)

        rules = {"growth": growth, "forest": forest}
        correction = decode_graph(graph, syndrome, erasure, **rules).correction
        decoder = LogicalUnionFindDecoder(nodes, edges, logicals, **rules)
        # Twice, so that state left behind by the first decode would show.
        for _ in range(2):
            flips, work = decoder.decode_with_metrics(syndrome, erasure)
            np.testing.assert_array_equal(flips, logicals @ correction % 2, f"{seed=}")
        peeled += work["peeled_edges"] > 0
        unpeeled += work["merges"] > 0 and work["peeled_edges"] == 0
    if forest == "search":
        assert min(peeled, unpeeled) > 200, "both paths must be common"
    else:
        assert peeled == 0, "the masks follow the joining edges, so nothing needs peeling"


@pytest.mark.parametrize("forest", FORESTS)
@pytest.mark.parametrize("growth", GROWTHS)
@pytest.mark.parametrize(("distance", "layers", "rate"), [(3, 1, 0.1), (12, 1, 0.1), (6, 7, 0.026)])
def test_logical_flips_match_on_toric_batches(distance, layers, rate, growth, forest):
    code = ToricCode(distance)
    nodes = layers * code.num_vertices
    edges = space_time_edges(code.primal_edges, code.num_vertices, layers)
    time_edges = np.zeros((2, len(edges) - layers * code.num_qubits), dtype=np.uint8)
    logicals = np.hstack([np.tile(code.logical_x, layers), time_edges])
    rng = np.random.default_rng(distance)
    errors = (rng.random((2000, len(edges))) < rate).astype(np.uint8)
    graph = DecodingGraph(nodes, edges)
    syndromes = np.stack([graph.syndrome_of(error) for error in errors])
    rules = {"growth": growth, "forest": forest}
    corrections = GraphUnionFindDecoder(nodes, edges, **rules).decode_batch(syndromes)
    flips = LogicalUnionFindDecoder(nodes, edges, logicals, **rules).decode_batch(syndromes)
    np.testing.assert_array_equal(flips, corrections.astype(int) @ logicals.T % 2)


def test_growth_order_after_the_first_round_matches_the_reference():
    """Random shots almost never depend on when each cluster last grew, but this syndrome does."""
    code = ToricCode(8)
    syndrome = np.zeros(code.num_vertices, dtype=np.uint8)
    syndrome[[6, 8, 17, 24, 31, 34, 35, 39, 42, 50, 53, 60, 62, 63]] = 1
    graph = DecodingGraph(code.num_vertices, code.primal_edges)
    correction = GraphUnionFindDecoder(code.num_vertices, code.primal_edges).decode(syndrome)
    np.testing.assert_array_equal(correction, decode_graph(graph, syndrome).correction)


def test_array_layouts_give_the_same_corrections():
    code = ToricCode(4)
    rng = np.random.default_rng(0)
    syndromes = code.syndrome((rng.random((6, 64)) < 0.15).astype(np.uint8))
    decoder = UnionFindDecoder(4)
    expected = decoder.decode_batch(syndromes)
    reversed_twice = syndromes[::-1, ::-1].copy()[::-1, ::-1]
    for same in (np.asfortranarray(syndromes), syndromes.astype(bool), reversed_twice):
        np.testing.assert_array_equal(decoder.decode_batch(same), expected)
        np.testing.assert_array_equal(decoder.decode(same[3]), expected[3])
    assert decoder.decode_batch(syndromes[:0]).shape == (0, 64)


def test_bad_arguments_raise_type_or_value_errors():
    decoder = UnionFindDecoder(3)
    good = np.zeros(18, dtype=np.uint8)
    lone_defect = good.copy()
    lone_defect[4] = 1
    twos = np.full(18, 2, np.uint8)
    # NumPy bools can hold bytes other than 0 and 1.
    for bad in (good[:17], good[None], twos, twos.view(bool), lone_defect):
        with pytest.raises(ValueError):
            decoder.decode(bad)
    for bad in (good.astype(np.int64), good.tolist(), None):
        with pytest.raises(TypeError):
            decoder.decode(bad)
    with pytest.raises(ValueError, match="shot 1"):
        decoder.decode_batch(np.stack([good, lone_defect]))
    assert not decoder.decode(good).any()

    for distance in (-1, 0, 1, 1025, 2**31, 2**63, 2**64):
        with pytest.raises(ValueError):
            UnionFindDecoder(distance)
    with pytest.raises(ValueError, match="growth"):
        UnionFindDecoder(3, growth="fast")
    with pytest.raises(ValueError, match="forest"):
        UnionFindDecoder(3, forest="tree")
    edges = np.array([[0, 1], [1, 2]])
    for logicals in (np.zeros((9, 2)), np.zeros((1, 3)), np.zeros(2), np.full((1, 2), 2)):
        with pytest.raises(ValueError):
            LogicalUnionFindDecoder(3, edges, logicals.astype(np.uint8))
    for edges in ([[0, 3]], [[0, -1]], [[1, 1]], [[0, 2**32]], [0, 1]):
        with pytest.raises(ValueError):
            GraphUnionFindDecoder(3, np.array(edges))
