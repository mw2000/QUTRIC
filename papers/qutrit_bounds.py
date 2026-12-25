"""Hashing bounds for the qutrit toric code, in the total chance p of any error.

    uv run python papers/qutrit_bounds.py

docs/qutrit-research.md quotes the output. The qubit rows check the method against the known
11.00% and 18.93%.
"""

import math

from scipy.optimize import brentq


def main() -> None:
    # A CSS code with two sectors spends half of each qudit's capacity on each of them.
    print(f"qubit, independent:    {bound(errors=1, entropy=math.log(2) / 2):.2%}")
    print(f"qubit, depolarizing:   {bound(errors=3, entropy=math.log(2)):.2%}")
    print(f"qutrit, independent:   {bound(errors=2, entropy=math.log(3) / 2):.2%}")
    print(f"qutrit, depolarizing:  {bound(errors=8, entropy=math.log(3)):.2%}")


def bound(*, errors: int, entropy: float) -> float:
    """The p at which equally likely errors reach the given entropy, in nats."""

    def excess(p: float) -> float:
        return -(1 - p) * math.log(1 - p) - p * math.log(p / errors) - entropy

    return brentq(excess, 1e-9, 0.5)


if __name__ == "__main__":
    main()
