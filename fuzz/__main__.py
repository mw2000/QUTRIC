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


def violation(decode: Decode, distance: int, seed: int) -> str | None:
    syndrome, erasure = valid_input(distance, seed)
    try:
        correction = decode(distance, syndrome.copy(), erasure)
    except Exception as error:
        return f"raised {type(error).__name__}: {error}"
    return check_correction(distance, syndrome, correction)


def main() -> int:
    parser = argparse.ArgumentParser(prog="python -m fuzz", description=__doc__)
    parser.add_argument("--target", choices=sorted(TARGETS), required=True)
    parser.add_argument("--seconds", type=float, default=30)
    parser.add_argument("--seed", type=int, default=0, help="first seed to run")
    parser.add_argument("--distances", type=int, nargs="+", default=[2, 3, 4, 5, 8, 13, 32])
    args = parser.parse_args()
    decode = TARGETS[args.target]().toric
    deadline = time.monotonic() + args.seconds
    for seed in count(args.seed):
        for distance in args.distances:
            with hang_guard(f"fuzz distance={distance} seed={seed}"):
                found = violation(decode, distance, seed)
            if found:
                print(f"{args.target} distance={distance} seed={seed}: {found}", file=sys.stderr)
                return 1
        if time.monotonic() >= deadline:
            break
    print(f"{args.target}: seeds {args.seed}..{seed} at distances {args.distances}, no violation")
    return 0


if __name__ == "__main__":
    sys.exit(main())
