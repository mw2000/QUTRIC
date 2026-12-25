"""`qutric run`, with the other authors' decoders added to the ones it knows.

    uv run --with qldpc==0.5.1 --with cvxpy==1.9.3 experiments/qutrit/authors/run.py [name ...]

Runs the named files of `configs`, or all of them, into `results`. Finished points are kept.
"""

import os
import sys
from pathlib import Path

# qLDPC's field arithmetic starts one Numba thread per core. With a worker process on every core
# too, the threads wait for each other and decoding becomes over 50 times slower.
os.environ["NUMBA_NUM_THREADS"] = "1"

import decoders  # noqa: F401  (Registers the decoders.)

from qutric.cli import main as qutric

FOLDER = Path(__file__).parent


def main() -> None:
    names = sys.argv[1:] or sorted(path.stem for path in (FOLDER / "configs").glob("*.toml"))
    for name in names:
        config = FOLDER / "configs" / f"{name}.toml"
        qutric(["run", str(config), "--output-dir", str(FOLDER / "results")])


if __name__ == "__main__":
    main()
