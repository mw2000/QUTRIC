"""Does a correction built from the edges that joined clusters beat the default correction?

    uv run python experiments/joining_edges.py check                      # against this repository
    uv run python experiments/joining_edges.py run experiments/configs/joining-2d.toml
    uv run python experiments/joining_edges.py report                     # differences, intervals

Union-find decoding ends with clusters of grown edges, and any spanning forest of them gives a valid
correction. The default searches breadth-first through all grown edges. The candidate keeps the
edges that joined two different clusters while they grew. Growth is the same in both, so corrections
can disagree about a logical operator only if a cluster wraps around the torus.

joining_edges.cpp implements the candidate. Needs g++.
"""

import ctypes
import json
import subprocess
import sys
import tempfile
from functools import cache
from pathlib import Path

import numpy as np

from qutric.experiments import DECODERS, NOISE_MODELS, Experiment, build_problem, load_results, run
from qutric.experiments import sample_errors as sample

HERE = Path(__file__).parent
RESULTS = HERE / "results"


@cache
def _library() -> ctypes.CDLL:
    with tempfile.TemporaryDirectory() as directory:
        path = f"{directory}/joining_edges.so"
        source = str(HERE / "joining_edges.cpp")
        flags = ["-std=c++20", "-O3", "-shared", "-fPIC"]
        subprocess.run(["g++", *flags, "-o", path, source], check=True)
        return ctypes.CDLL(path)


class ForestDecoder:
    def __init__(self, node_count: int, edges: np.ndarray, joining: bool) -> None:
        self._node_count = node_count
        self._edges = np.ascontiguousarray(edges, dtype=np.int64)
        self._joining = joining

    def decode_batch(self, syndromes: np.ndarray) -> np.ndarray:
        if syndromes.dtype != np.uint8 or syndromes.shape[1:] != (self._node_count,):
            raise ValueError(f"syndromes must be a uint8 (shots, {self._node_count}) array")
        syndromes = np.ascontiguousarray(syndromes)
        corrections = np.empty((len(syndromes), len(self._edges)), dtype=np.uint8)
        status = _library().decode_batch(
            ctypes.c_int(self._node_count),
            ctypes.c_int(len(self._edges)),
            self._edges.ctypes.data_as(ctypes.c_void_p),
            ctypes.c_bool(self._joining),
            ctypes.c_int64(len(syndromes)),
            syndromes.ctypes.data_as(ctypes.c_void_p),
            corrections.ctypes.data_as(ctypes.c_void_p),
        )
        if status:
            raise ValueError("a syndrome has no correction")
        return corrections


def joining_decoder(node_count: int, edges: np.ndarray) -> ForestDecoder:
    return ForestDecoder(node_count, edges, joining=True)


def check() -> None:
    """The same code with the default forest must return the Rust decoder's corrections."""
    for noise in NOISE_MODELS:
        rates = (0.03, 0.08, 0.1, 0.2) if noise == "code_capacity" else (0.005, 0.015, 0.027, 0.06)
        for distance in (2, 3, 6, 11, 18):
            problem = build_problem(noise, distance)
            graph = (problem.node_count, problem.edges)
            changed = shots = 0
            for p in rates:
                syndromes = problem.syndromes(sample(noise, distance, p, 1, 0, 500))
                default = DECODERS["rust_weighted"](*graph).decode_batch(syndromes)
                ours = ForestDecoder(*graph, joining=False).decode_batch(syndromes)
                np.testing.assert_array_equal(ours, default)
                joined = joining_decoder(*graph).decode_batch(syndromes)
                np.testing.assert_array_equal(problem.syndromes(joined), syndromes)
                changed += int((joined != default).any(axis=1).sum())
                shots += len(syndromes)
            print(f"{noise} L={distance}: default matches on {shots}; joining differs on {changed}")


def _difference(row: dict) -> tuple[float, float]:
    """A decoder's failure rate minus that of joining, on the same shots, and its standard error."""
    worse, better, shots = row["only_this_failed"], row["only_first_failed"], row["shots"]
    mean = (worse - better) / shots
    return mean, ((worse + better) / shots - mean**2) ** 0.5 / shots**0.5


def report() -> None:
    summary = []
    for path in sorted(RESULTS.glob("joining-*.csv")):
        print(
            f"\n{path.stem}: failure rates, then joining's change from the default (95% interval)"
        )
        rows = {(r["distance"], r["p"], r["decoder"]): r for r in load_results(path)}
        for distance, p in sorted({key[:2] for key in rows}):
            joining, default, matching = (
                rows[distance, p, name] for name in ("joining", "rust_weighted", "pymatching")
            )
            rates = [row["failures"] / row["shots"] for row in (default, joining, matching)]
            gain, gain_error = _difference(default)
            matching_excess, left_error = _difference(matching)
            left = -matching_excess
            entry = {
                "results": path.stem,
                "distance": distance,
                "p": p,
                "shots": default["shots"],
                "default": rates[0],
                "joining": rates[1],
                "matching": rates[2],
                "gain": gain,
                "gain_95": [gain - 1.96 * gain_error, gain + 1.96 * gain_error],
                "joining_minus_matching": left,
                "joining_minus_matching_95": [left - 1.96 * left_error, left + 1.96 * left_error],
            }
            line = f"L={distance} p={p}: " + ", ".join(f"{rate:.4%}" for rate in rates)
            if rates[0] > rates[2]:
                # gap closed = gain / (gain + left). The counts do not record how the errors of
                # gain and left correlate, so add them, which is safe for any correlation.
                gap = gain + left
                error = (abs(left) * gain_error + abs(gain) * left_error) / gap**2
                entry["gap_closed"] = gain / gap
                entry["gap_closed_95"] = [gain / gap - 1.96 * error, gain / gap + 1.96 * error]
                line += (
                    f"; {-gain / rates[0]:+.1%} [{-entry['gain_95'][1] / rates[0]:+.1%}, "
                    f"{-entry['gain_95'][0] / rates[0]:+.1%}]; closes {gain / gap:.0%} +- "
                    f"{1.96 * error:.0%} of the gap to matching"
                )
            print(line)
            summary.append(entry)
    (RESULTS / "joining-summary.json").write_text(json.dumps(summary, indent=2) + "\n")


def main() -> None:
    DECODERS["joining"] = joining_decoder  # Worker processes are forked, so they inherit this.
    match sys.argv[1:]:
        case ["check"]:
            check()
        case ["run", *configs] if configs:
            _library()  # Compile once, before forking.
            for config in configs:
                run(Experiment.load(Path(config)), RESULTS, 4, lambda line: print(line, flush=True))
        case ["report"]:
            report()
        case _:
            raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
