"""Adapters that give every decoder the signature the simulator calls.

    decode(distance, syndrome, erasure or None) -> correction

Syndromes and corrections use the layouts in docs/conventions.md. This is the
only file in `simulations/` that may know a decoder's API.
"""

from __future__ import annotations

from collections.abc import Callable
from functools import cache

import numpy as np
import pymatching

from qutric.reference import ReferenceDecoder
from simulations.oracle import sector
from simulations.simulator import Decode


def _pymatching(distance: int, syndrome: np.ndarray, erasure: np.ndarray | None) -> np.ndarray:
    """Minimum-weight matching on the oracle's own matrices, so it shares no QUTRIC code."""
    checks = distance**2
    parts = {"z": syndrome[:checks], "x": syndrome[checks:]}
    return np.concatenate(
        [_matching(distance, name, erasure).decode(parts[name]) for name in ("x", "z")]
    ).astype(np.uint8)


def _matching(distance: int, name: str, erasure: np.ndarray | None) -> pymatching.Matching:
    if erasure is None:
        return _plain_matching(distance, name)
    return pymatching.Matching(sector(distance, name).checks, weights=1.0 - erasure)


@cache
def _plain_matching(distance: int, name: str) -> pymatching.Matching:
    return pymatching.Matching(sector(distance, name).checks)


_reference_decoder = cache(ReferenceDecoder)


def _reference(distance: int, syndrome: np.ndarray, erasure: np.ndarray | None) -> np.ndarray:
    return _reference_decoder(distance, "weighted").decode(syndrome, erasure)


def _reference_uniform(
    distance: int, syndrome: np.ndarray, erasure: np.ndarray | None
) -> np.ndarray:
    return _reference_decoder(distance, "uniform").decode(syndrome, erasure)


TARGETS: dict[str, Callable[[], Decode]] = {
    "pymatching": lambda: _pymatching,
    "reference": lambda: _reference,
    "reference-uniform": lambda: _reference_uniform,
}
