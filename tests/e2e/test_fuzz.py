"""A short, fixed slice of `python -m fuzz`, and inputs a decoder must reject."""

import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from fuzz.__main__ import violation
from fuzz.inputs import (
    INVALID_DISTANCES,
    equivalent_layouts,
    invalid_syndromes,
    valid_input,
)
from qutric import GraphUnionFindDecoder
from qutric.lattice import MAX_DISTANCE
from qutric.reference import DecodingGraph, decode_graph
from simulations.simulator import Random
from simulations.targets import DECODERS, TARGETS

ROOT = Path(__file__).parents[2]


@pytest.mark.parametrize("distance", [2, 3, 5, 8, 16])
def test_arbitrary_syndromes_and_erasures(target, distance):
    decode = TARGETS[target]().toric
    for seed in range(60):
        assert violation(decode, distance, seed) is None, f"distance={distance} seed={seed}"


@pytest.mark.parametrize("name", DECODERS)
@pytest.mark.parametrize("distance", [2, 5])
def test_invalid_syndromes_raise_and_leave_the_decoder_usable(name, distance):
    decoder = DECODERS[name](distance)
    syndrome, erasure = valid_input(distance, seed=3)
    before = decoder.decode(syndrome, erasure)
    for label, bad in invalid_syndromes(distance):
        with pytest.raises((ValueError, TypeError)):
            decoder.decode(bad)
            pytest.fail(f"accepted {label}")
        with pytest.raises((ValueError, TypeError)):
            decoder.decode_batch(np.stack([syndrome, bad]) if np.ndim(bad) == 1 else bad)
            pytest.fail(f"batch accepted {label}")
        np.testing.assert_array_equal(decoder.decode(syndrome, erasure), before, label)


@pytest.mark.parametrize("name", DECODERS)
def test_invalid_erasures_raise(name):
    distance = 3
    decoder = DECODERS[name](distance)
    clean = np.zeros(2 * distance**2, dtype=np.uint8)
    for bad in (clean[:-1], clean + 2, clean - 0.5, clean.astype(np.int64) - 1, clean[None], "0"):
        with pytest.raises((ValueError, TypeError)):
            decoder.decode(clean, bad)
            pytest.fail(f"accepted {bad!r}")


@pytest.mark.parametrize("distance", (*INVALID_DISTANCES, MAX_DISTANCE + 1), ids=repr)
@pytest.mark.parametrize("name", DECODERS)
def test_impossible_distances_raise(name, distance):
    """Including sizes whose qubit count overflows 32 or 64 bits.

    Runs in a child with 2 GiB of address space, because a decoder without a size limit
    otherwise takes the whole machine down. Running out of memory is a failure: the
    decoder must refuse before it allocates.
    """
    script = f"""
import resource
resource.setrlimit(resource.RLIMIT_AS, (2 << 30, 2 << 30))
from simulations.targets import DECODERS
try:
    DECODERS[{name!r}]({distance!r})
except (ValueError, TypeError, OverflowError) as error:
    print("rejected:", error)
"""
    child = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, timeout=60, cwd=ROOT
    )
    assert child.stdout.startswith("rejected:"), child.stderr[-500:] or "accepted"


@pytest.mark.parametrize("name", DECODERS)
def test_batch_and_memory_layout_do_not_change_the_answer(name):
    """Decoding is a function of the values alone, not of earlier shots or array strides."""
    for distance in (2, 5, 8):
        decoder = DECODERS[name](distance)
        inputs = [valid_input(distance, seed) for seed in range(20)]
        syndromes = np.stack([syndrome for syndrome, _ in inputs])
        single = np.stack([DECODERS[name](distance).decode(row) for row in syndromes])
        np.testing.assert_array_equal(decoder.decode_batch(syndromes), single)
        np.testing.assert_array_equal(decoder.decode_batch(syndromes[::-1]), single[::-1])
        np.testing.assert_array_equal(decoder.decode_batch(np.asfortranarray(syndromes)), single)
        assert decoder.decode_batch(syndromes[:0]).shape == (0, 4 * distance**2)
        for label, layout in equivalent_layouts(syndromes[1]):
            np.testing.assert_array_equal(decoder.decode(layout), single[1], label)


@pytest.mark.parametrize("name", ["qutric.GraphUnionFindDecoder", "qutric.reference.DecodingGraph"])
def test_invalid_graphs_raise(name):
    """In a child with capped memory, like the distances above."""
    module, build = name.rsplit(".", 1)
    script = f"""
import resource
resource.setrlimit(resource.RLIMIT_AS, (2 << 30, 2 << 30))
from fuzz.inputs import invalid_graphs
from {module} import {build}
for label, node_count, edges in invalid_graphs():
    try:
        {build}(node_count, edges)
        print(label, "was accepted")
    except (ValueError, TypeError):
        pass
    except BaseException as error:
        print(label, "raised", type(error).__name__)
print("done")
"""
    child = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, timeout=60, cwd=ROOT
    )
    *wrong, last = child.stdout.splitlines() or [""]
    assert last == "done", child.stderr[-500:]
    if name == "qutric.reference.DecodingGraph" and wrong == [
        "node count over 64 bits raised MemoryError",
        "fractional node count raised IndexError",
    ]:
        pytest.xfail("node_count is not validated; reported to the reference decoder's owner")
    assert not wrong


@pytest.mark.parametrize("growth", ["weighted", "uniform"])
def test_graph_batches_match_single_shots_and_survive_a_bad_shot(growth):
    """On multigraphs with isolated nodes and parallel edges, where components can be odd."""
    for seed in range(200):
        rng = Random(seed, 99)
        nodes, count, shots = 2 + rng.below(12), 1 + rng.below(30), 4
        first = (rng.uniform(count) * nodes).astype(np.int64)
        second = (first + 1 + (rng.uniform(count) * (nodes - 1)).astype(np.int64)) % nodes
        edges = np.stack([first, second], axis=1)
        faults = (rng.uniform(shots * count) < 0.3).reshape(shots, count)
        incidence = np.zeros((nodes, count), dtype=np.int64)
        np.add.at(incidence, (edges.T, np.arange(count)), 1)
        syndromes = (faults @ incidence.T % 2).astype(np.uint8)
        erasures = (rng.uniform(shots * count) < 0.3).reshape(shots, count).astype(np.uint8)

        decoder = GraphUnionFindDecoder(nodes, edges, growth=growth)
        fresh = [
            GraphUnionFindDecoder(nodes, edges, growth=growth).decode(*shot)
            for shot in zip(syndromes, erasures, strict=True)
        ]
        corrections = decoder.decode_batch(syndromes, erasures)
        np.testing.assert_array_equal(corrections, fresh, f"{seed=}")
        np.testing.assert_array_equal(corrections @ incidence.T % 2, syndromes, f"{seed=}")

        # One extra defect makes its component odd, so nothing can explain it.
        bad = syndromes.copy()
        bad[2, rng.below(nodes)] ^= 1
        with pytest.raises(ValueError, match="shot 2"):
            decoder.decode_batch(bad, erasures)
        with pytest.raises(ValueError):
            decode_graph(DecodingGraph(nodes, edges), bad[2], erasures[2], growth=growth)
        np.testing.assert_array_equal(decoder.decode_batch(syndromes, erasures), fresh)
