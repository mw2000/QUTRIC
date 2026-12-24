"""Search for decoder bugs, or replay one.

uv run python -m simulations --target pymatching --seconds 60
uv run python -m simulations --target pymatching --replay simulations/regressions/NAME.json

A violation is shrunk and saved as a regression, and the exit code is 1.
"""

from __future__ import annotations

import argparse
import faulthandler
import sys
import tempfile
import time
from collections import Counter
from itertools import count
from pathlib import Path

from simulations.simulator import GENERATORS, REGRESSIONS, Case, check, generate, shrink
from simulations.targets import TARGETS

HANG_SECONDS = 60


def main() -> int:
    parser = argparse.ArgumentParser(prog="python -m simulations", description=__doc__)
    parser.add_argument("--target", choices=sorted(TARGETS), required=True)
    parser.add_argument("--replay", type=Path)
    parser.add_argument("--seconds", type=float, default=30)
    parser.add_argument("--seed", type=int, default=0, help="first seed to run")
    parser.add_argument("--distances", type=int, nargs="+", default=[2, 3, 4, 5, 7, 8, 11, 16])
    args = parser.parse_args()
    decode = TARGETS[args.target]()

    if args.replay:
        outcome = check(Case.from_json(args.replay.read_text()), decode)
        print(outcome.violation or f"no violation; logical failures: {outcome.failed}")
        return int(outcome.violation is not None)

    # A decoder stuck in native code can hold the GIL, so record each case first
    # and let faulthandler's own thread end the process.
    running = Path(tempfile.mkstemp(prefix="qutric-case-", suffix=".json")[1])
    print(f"a hang longer than {HANG_SECONDS} s exits and leaves its case in {running}")

    deadline = time.monotonic() + args.seconds
    tally: Counter[str] = Counter()
    for seed in count(args.seed):
        for distance in args.distances:
            for name in GENERATORS:
                case = generate(name, distance, seed)
                running.write_text(case.to_json())
                faulthandler.dump_traceback_later(HANG_SECONDS, exit=True)
                outcome = check(case, decode)
                faulthandler.cancel_dump_traceback_later()
                if outcome.violation:
                    return report(case, outcome.violation, args.target, decode)
                tally[name] += 1
        if time.monotonic() >= deadline:
            break
    running.unlink()
    print(f"{args.target}: {tally.total()} cases, seeds {args.seed}..{seed}, no violation")
    print("  " + ", ".join(f"{name} {n}" for name, n in tally.items()))
    return 0


def report(case: Case, violation: str, target: str, decode) -> int:
    small = shrink(case, lambda candidate: check(candidate, decode).violation is not None)
    path = REGRESSIONS / f"{case.origin.replace(' ', '-').replace('=', '')}.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(small.to_json())
    print(f"{target} violated an invariant on {case.origin}\n  {violation}", file=sys.stderr)
    print(f"  smallest case found: {check(small, decode).violation}", file=sys.stderr)
    print(f"  replay: python -m simulations --target {target} --replay {path}", file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
