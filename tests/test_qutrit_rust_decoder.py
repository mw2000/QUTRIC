"""Differential tests of the Rust qutrit decoders against the Python reference.

Both follow the rules in docs/qutrit-decoder.md, so their corrections must be equal trit for trit,
not just equivalent. The assertion message holds the seed that replays a failure.
"""

import numpy as np
import pytest

from qutric.qutrit import QutritToricCode, space_time_edges
from qutric.qutrit.decoders import (
    QutritGraphUnionFindDecoder,
    QutritLogicalUnionFindDecoder,
    QutritUnionFindDecoder,
)
from qutric.qutrit.reference import DirectedGraph, ReferenceDecoder, decode_graph

RULES = [
    {"growth": growth, "forest": forest}
    for growth in ("weighted", "weighted-edges", "uniform")
    for forest in ("search", "joining")
]


def random_powers(rng: np.random.Generator, shape: tuple[int, ...], rate: float) -> np.ndarray:
    return ((rng.random(shape) < rate) * rng.integers(1, 3, size=shape)).astype(np.uint8)


def random_shot(rng: np.random.Generator) -> tuple[DirectedGraph, np.ndarray, np.ndarray | None]:
    """Charges and maybe an erasure on a torus, a space-time graph or a random multigraph."""
    kind = rng.integers(3)
    if kind == 2:
        nodes = int(rng.integers(2, 40))
        tails = rng.integers(nodes, size=rng.integers(1, 100))
        heads = (tails + rng.integers(1, nodes, size=len(tails))) % nodes
        graph = DirectedGraph(nodes, np.stack([tails, heads], axis=1))
    else:
        code = QutritToricCode(int(rng.integers(2, 8)))
        layers = int(rng.integers(1, 6)) if kind == 1 else 1
        edges = code.primal_edges if rng.integers(2) else code.dual_edges
        edges = space_time_edges(edges, code.num_vertices, layers)
        graph = DirectedGraph(layers * code.num_vertices, edges)
    error = random_powers(rng, (graph.edge_count,), rng.choice([0.02, 0.1, 0.2, 0.5]))
    erased = rng.choice([0.0, 0.0, 0.1, 0.5])
    erasure = (rng.random(graph.edge_count) < erased).astype(np.uint8) if erased else None
    return graph, graph.syndrome_of(error), erasure


@pytest.mark.parametrize("rules", RULES, ids=str)
def test_corrections_and_logical_shifts_match_the_reference(rules):
    """Random logicals, unlike real ones, make almost every loop count as a wrap."""
    peeled = unpeeled = 0
    for seed in range(1500):
        rng = np.random.default_rng(seed)
        graph, charges, erasure = random_shot(rng)
        expected = decode_graph(graph, charges, erasure, **rules).correction
        edges = np.array(graph.endpoints)
        decoder = QutritGraphUnionFindDecoder(graph.node_count, edges, **rules)
        np.testing.assert_array_equal(decoder.decode(charges, erasure), expected, f"{seed=}")

        shape = (rng.integers(5), graph.edge_count)
        logicals = random_powers(rng, shape, rng.choice([0.05, 0.6]))
        logical = QutritLogicalUnionFindDecoder(graph.node_count, edges, logicals, **rules)
        # Twice, so that state left behind by the first decode would show.
        for _ in range(2):
            shifts, work = logical.decode_with_metrics(charges, erasure)
            np.testing.assert_array_equal(shifts, logicals @ expected.astype(int) % 3, f"{seed=}")
        peeled += work["peeled_edges"] > 0
        unpeeled += work["merges"] > 0 and work["peeled_edges"] == 0
    if rules["forest"] == "search":
        assert min(peeled, unpeeled) > 200, "both paths must be common"
    else:
        assert peeled == 0, "the masks follow the joining edges, so nothing needs peeling"


@pytest.mark.parametrize("rules", [{}, *RULES], ids=str)
@pytest.mark.parametrize(
    ("distance", "rate"), [(2, 0.2), (3, 0.1), (5, 0.15), (12, 0.1), (24, 0.1)]
)
def test_toric_batches_match_the_reference(distance, rate, rules):
    """Without rules, this also checks that the defaults agree."""
    code = QutritToricCode(distance)
    rng = np.random.default_rng(distance)
    shots = 40
    charges = code.syndrome(random_powers(rng, (shots, 2 * code.num_qutrits), rate))
    erasures = (rng.random((shots, code.num_qutrits)) < 0.05).astype(np.uint8)
    reference = ReferenceDecoder(distance, **rules)
    decoder = QutritUnionFindDecoder(distance, **rules)
    assert decoder.distance == distance
    for erased in (None, erasures):
        corrections = decoder.decode_batch(charges, erased)
        np.testing.assert_array_equal(corrections, reference.decode_batch(charges, erased))
        np.testing.assert_array_equal(code.syndrome(corrections), charges)


def test_bad_arguments_raise_type_or_value_errors():
    decoder = QutritUnionFindDecoder(3)
    good = np.zeros(18, dtype=np.uint8)
    equal_charges = good.copy()
    equal_charges[[0, 4]] = 1  # A qubit decoder would pair these.
    for bad in (good[:17], good[None], np.full(18, 3, np.uint8), equal_charges):
        with pytest.raises(ValueError):
            decoder.decode(bad)
    with pytest.raises(TypeError):
        decoder.decode(good.astype(np.int64))
    with pytest.raises(ValueError, match="erasure entries must be 0 or 1"):
        decoder.decode(good, np.full(18, 2, np.uint8))
    with pytest.raises(ValueError, match=r"shot 1.*sum to 0 modulo 3"):
        decoder.decode_batch(np.stack([good, equal_charges]))
    assert not decoder.decode(good).any()
    edges = np.array([[0, 1], [1, 2]])
    for logicals in (np.zeros((5, 2)), np.full((1, 2), 3)):
        with pytest.raises(ValueError):
            QutritLogicalUnionFindDecoder(3, edges, logicals.astype(np.uint8))
