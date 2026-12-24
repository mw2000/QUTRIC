"""Decode arbitrary even-parity syndromes with arbitrary erasures.

uv run python -m fuzz --target pymatching --seconds 60

A violation prints its distance and seed, which rebuild the input exactly.
"""

from __future__ import annotations

import argparse
import sys
import time
from itertools import count

from fuzz.inputs import valid_input
from simulations.simulator import Decode, check_correction
from simulations.suite import hang_guard
from simulations.targets import TARGETS


def main() -> int:
    parser = argparse.ArgumentParser(prog="python -m fuzz", description=__doc__)
    parser.add_argument("--target", choices=sorted(TARGETS), required=True)
    parser.add_argument("--seconds", type=float, default=30)
    parser.add_argument("--seed", type=int, default=0, help="first seed to run")
    parser.add_argument("--distances", type=int, nargs="+", default=[2, 3, 4, 5, 8, 13, 32])
    arguments = parser.parse_args()
    name, distances = arguments.target, arguments.distances
    decode = TARGETS[name]().toric
    deadline = time.monotonic() + arguments.seconds
    for seed in count(arguments.seed):  # The deadline bounds this loop.
        for distance in distances:
            with hang_guard(f"fuzz distance={distance} seed={seed}"):
                found = violation(decode, distance, seed)
            if found:
                print(f"{name} distance={distance} seed={seed}: {found}", file=sys.stderr)
                return 1
        if time.monotonic() >= deadline:
            break
    print(f"{name}: seeds {arguments.seed}..{seed} at distances {distances}, no violation")
    return 0


def violation(decode: Decode, distance: int, seed: int) -> str | None:
    syndrome, erasure = valid_input(distance, seed)
    try:
        correction = decode(distance, syndrome.copy(), erasure)
    except Exception as error:
        return f"raised {type(error).__name__}: {error}"
    return check_correction(distance, syndrome, correction)


if __name__ == "__main__":
    sys.exit(main())
