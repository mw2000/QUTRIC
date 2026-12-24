"""Search for decoder bugs, or replay one.

uv run python -m simulations --target pymatching --seconds 60
uv run python -m simulations --target pymatching --replay simulations/regressions/NAME.json

A violation is shrunk and saved as a regression, and the exit code is 1. A decoder
that hangs ends the process and leaves the scenario in qutric-last-case.txt in the
system's temporary directory.
"""

from __future__ import annotations

import argparse
import sys
import time
from itertools import count
from pathlib import Path

from simulations.simulator import shrink
from simulations.suite import (
    REGRESSIONS,
    SCENARIOS,
    AnyCase,
    check_case,
    generate_case,
    hang_guard,
    load_case,
)
from simulations.targets import TARGETS


def main() -> int:
    parser = argparse.ArgumentParser(prog="python -m simulations", description=__doc__)
    parser.add_argument("--target", choices=sorted(TARGETS), required=True)
    parser.add_argument("--replay", type=Path)
    parser.add_argument("--seconds", type=float, default=30)
    parser.add_argument("--seed", type=int, default=0, help="first seed to run")
    parser.add_argument("--distances", type=int, nargs="+", default=[2, 3, 4, 5, 7, 8, 11, 16])
    arguments = parser.parse_args()

    if arguments.replay:
        outcome = check_case(load_case(arguments.replay), TARGETS[arguments.target]())
        print(outcome.violation or f"no violation; logical failures: {outcome.failed}")
        return int(outcome.violation is not None)
    return search(arguments.target, arguments.distances, arguments.seed, arguments.seconds)


def search(name: str, distances: list[int], seed_first: int, seconds: float) -> int:
    """Run every scenario at every distance, seed after seed, until the time is up."""
    assert len(distances) > 0
    target = TARGETS[name]()
    deadline = time.monotonic() + seconds
    cases = 0
    for seed in count(seed_first):  # The deadline bounds this loop.
        for distance in distances:
            for scenario in SCENARIOS:
                with hang_guard(f"{scenario} distance={distance} seed={seed}"):
                    case = generate_case(scenario, distance, seed)
                    outcome = check_case(case, target)
                if outcome.violation:
                    return report(case, outcome.violation, name)
                cases += 1
        if time.monotonic() >= deadline:
            break
    print(f"{name}: {cases} cases, seeds {seed_first}..{seed}, no violation")
    return 0


def report(case: AnyCase, violation: str, name: str) -> int:
    target = TARGETS[name]()
    small = shrink(case, lambda candidate: check_case(candidate, target).violation is not None)
    path = REGRESSIONS / f"{case.origin.replace(' ', '-').replace('=', '')}.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(small.to_json())
    print(f"{name} violated an invariant on {case.origin}\n  {violation}", file=sys.stderr)
    print(f"  smallest case found: {check_case(small, target).violation}", file=sys.stderr)
    print(f"  replay: python -m simulations --target {name} --replay {path}", file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
