"""Every scenario behind one interface: generate, check, save and load."""

from __future__ import annotations

import faulthandler
import json
import tempfile
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

from simulations.simulator import GENERATORS, Case, Outcome, check, generate
from simulations.spacetime import (
    SPACE_TIME_GENERATORS,
    SpaceTimeCase,
    check_space_time,
    generate_space_time,
)
from simulations.targets import Target

REGRESSIONS = Path(__file__).parent / "regressions"
SCENARIOS = [*GENERATORS, *SPACE_TIME_GENERATORS]
assert len(set(SCENARIOS)) == len(SCENARIOS), "a scenario's name decides its generator"
HANG_SECONDS = 60

AnyCase = Case | SpaceTimeCase


def generate_case(scenario: str, distance: int, seed: int) -> AnyCase:
    if scenario in GENERATORS:
        return generate(scenario, distance, seed)
    assert scenario in SPACE_TIME_GENERATORS
    return generate_space_time(scenario, distance, seed)


def check_case(case: AnyCase, target: Target) -> Outcome:
    if isinstance(case, Case):
        return check(case, target.toric)
    assert isinstance(case, SpaceTimeCase)
    return check_space_time(case, target.graph)


def load_case(path: Path) -> AnyCase:
    raw = {
        key: tuple(value) if isinstance(value, list) else value
        for key, value in json.loads(path.read_text()).items()
    }
    return (SpaceTimeCase if "layers" in raw else Case)(**raw)


@contextmanager
def hang_guard(label: str) -> Iterator[None]:
    """End the process if the body hangs, leaving `label` in a file.

    A decoder stuck in native code can hold the GIL, so the label is written
    first and faulthandler's own thread does the exit.
    """
    _HANG_FILE.write_text(label + "\n")
    faulthandler.dump_traceback_later(HANG_SECONDS, exit=True)
    try:
        yield
    finally:
        faulthandler.cancel_dump_traceback_later()


_HANG_FILE = Path(tempfile.gettempdir()) / "qutric-last-case.txt"
