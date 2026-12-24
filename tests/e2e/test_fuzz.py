"""A short, fixed slice of `python -m fuzz`, and inputs a decoder must reject."""

import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from fuzz.__main__ import violation
from fuzz.inputs import INVALID_DISTANCES, equivalent_layouts, invalid_syndromes, valid_input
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


@pytest.mark.parametrize("distance", INVALID_DISTANCES, ids=repr)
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
    if name == "reference" and "MemoryError" in child.stderr:
        pytest.xfail("ToricCode has no maximum distance; reported to its owner")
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
