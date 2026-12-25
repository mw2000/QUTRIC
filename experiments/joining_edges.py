"""Does a correction built from the edges that joined clusters beat the default correction?

    uv run python experiments/joining_edges.py check                      # against this repository
    uv run python experiments/joining_edges.py run experiments/configs/joining-2d.toml
    uv run python experiments/joining_edges.py wrapped                   # where the two can differ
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
from concurrent.futures import ProcessPoolExecutor
from functools import cache, partial
from itertools import product
from pathlib import Path

import numpy as np

from qutric import LogicalUnionFindDecoder
from qutric.experiments import (
    CHUNK_SHOTS,
    DECODERS,
    NOISE_MODELS,
    Experiment,
    build_problem,
    load_results,
    run,
)
from qutric.experiments import sample_errors as sample

HERE = Path(__file__).parent
RESULTS = HERE / "results"
WORKERS = 4
Z_95 = 1.96
"""Standard errors on each side of a 95% interval."""

# Noise, shots, distances and error rates. The seed is that of the joining-* configurations.
WRAPPED = [
    ("code_capacity", 400_000, (10, 18, 26, 34), (0.05, 0.06, 0.08, 0.099)),
    ("phenomenological", 200_000, (6, 10, 14, 18), (0.014, 0.018, 0.022, 0.026)),
]
WRAPPED_SEED = 20261225


def main() -> None:
    DECODERS["joining"] = joining_decoder  # Worker processes are forked, so they inherit this.
    match sys.argv[1:]:
        case ["check"]:
            check()
        case ["run", *configs] if configs:
            _library()  # Compile once, before forking.
            report_line = partial(print, flush=True)
            for config in configs:
                run(Experiment.load(Path(config)), RESULTS, WORKERS, report_line)
        case ["wrapped"]:
            _library()
            wrapped()
        case ["report"]:
            report()
            report_wrapped()
        case _:
            raise SystemExit(__doc__)


@cache
def _library() -> ctypes.CDLL:
    with tempfile.TemporaryDirectory() as directory:
        path = f"{directory}/joining_edges.so"
        source = str(HERE / "joining_edges.cpp")
        flags = ["-std=c++20", "-O3", "-shared", "-fPIC"]
        subprocess.run(["g++", *flags, "-o", path, source], check=True)
        return ctypes.CDLL(path)


class ForestDecoder:
    def __init__(self, node_count: int, edges: np.ndarray, *, joining: bool) -> None:
        assert edges.ndim == 2
        assert edges.shape[1] == 2
        self._node_count = node_count
        self._edges = np.ascontiguousarray(edges, dtype=np.int64)
        self._joining = joining

    def decode_batch(self, syndromes: np.ndarray) -> np.ndarray:
        if syndromes.dtype != np.uint8 or syndromes.shape[1:] != (self._node_count,):
            raise ValueError(f"syndromes must be a uint8 (shots, {self._node_count}) array")
        assert not np.any(syndromes > 1), "the C++ code uses each byte as a parity"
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
                syndromes = problem.syndromes(
                    sample(noise, distance, p, seed=1, chunk=0, shots=500)
                )
                default = DECODERS["rust_weighted"](*graph).decode_batch(syndromes)
                ours = ForestDecoder(*graph, joining=False).decode_batch(syndromes)
                np.testing.assert_array_equal(ours, default)
                joined = joining_decoder(*graph).decode_batch(syndromes)
                np.testing.assert_array_equal(problem.syndromes(joined), syndromes)
                changed += int((joined != default).any(axis=1).sum())
                shots += len(syndromes)
            print(f"{noise} L={distance}: default matches on {shots}; joining differs on {changed}")


def _wrapped_chunk(task: tuple[str, int, float, int]) -> np.ndarray:
    noise, distance, p, chunk = task
    problem = build_problem(noise, distance)
    graph = (problem.node_count, problem.edges)
    logicals = np.zeros((2, len(problem.edges)), dtype=np.uint8)
    for row, support in zip(logicals, problem.logical_supports, strict=True):
        row[support] = 1
    errors = sample(noise, distance, p, seed=WRAPPED_SEED, chunk=chunk, shots=CHUNK_SHOTS)
    syndromes = problem.syndromes(errors)
    # This decoder peels only if a cluster wraps around a logical operator.
    probe = LogicalUnionFindDecoder(*graph, logicals)
    wrapped = np.array(
        [probe.decode_with_metrics(syndrome)[1]["peeled_edges"] > 0 for syndrome in syndromes]
    )
    counts = [len(errors), wrapped.sum()]
    failed = []
    for name in ("rust_weighted", "joining", "pymatching"):
        residual = errors ^ DECODERS[name](*graph).decode_batch(syndromes)
        failed.append(problem.logical_flips(residual).any(axis=1))
        counts += [(failed[-1] & ~wrapped).sum(), (failed[-1] & wrapped).sum()]
    if (failed[0] != failed[1])[~wrapped].any():
        raise AssertionError("the forest changed the outcome of a shot without a wrapping cluster")
    return np.array(counts, dtype=np.int64)


def wrapped() -> None:
    fields = ["shots", "wrapped"]
    fields += [
        f"{decoder}_{part}"
        for decoder in ("default", "joining", "matching")
        for part in ("other", "wrapped")
    ]
    summary = []
    with ProcessPoolExecutor(WORKERS) as pool:
        for noise, shots, distances, rates in WRAPPED:
            assert shots % CHUNK_SHOTS == 0, "a partial chunk would be dropped"
            for distance, p in product(distances, rates):
                tasks = [(noise, distance, p, chunk) for chunk in range(shots // CHUNK_SHOTS)]
                counts = sum(pool.map(_wrapped_chunk, tasks)).tolist()
                entry = dict(zip(fields, counts, strict=True))
                summary.append({"noise": noise, "distance": distance, "p": p} | entry)
                print(noise, f"L={distance} p={p}", entry, flush=True)
    (RESULTS / "joining-wrapped.json").write_text(
        json.dumps({"seed": WRAPPED_SEED, "points": summary}, indent=2) + "\n"
    )


def report_wrapped() -> None:
    """What the failures would be if matching decoded only the shots with a wrapping cluster."""
    path = RESULTS / "joining-wrapped.json"
    summary = json.loads(path.read_text())
    print("\nwrapped shots, and matching on those shots only (95% interval)")
    for point in summary["points"]:
        print(_add_wrapped_shares(point))
    path.write_text(json.dumps(summary, indent=2) + "\n")


def _add_wrapped_shares(point: dict) -> str:
    """Add the derived shares to one point and describe it."""
    default, matching = (
        point[f"{name}_other"] + point[f"{name}_wrapped"] for name in ("default", "matching")
    )
    gain = point["default_wrapped"] - point["matching_wrapped"]
    left = point["default_other"] - point["matching_other"]
    assert gain + left == default - matching
    point["wrapped_share"] = point["wrapped"] / point["shots"]
    point["matching_on_wrapped"] = point["default_other"] + point["matching_wrapped"]
    line = f"{point['noise']} L={point['distance']} p={point['p']}: "
    line += f"{point['wrapped_share']:.3%} wrapped; failures {default} default, "
    line += f"{point['matching_on_wrapped']} matching on wrapped, {matching} matching"
    if default > matching > 0:  # Without matching failures the error estimate is too small.
        # The counts do not say which shots failed under both decoders. Counting every failure
        # as a disagreement can only widen the interval. gain and left come from separate shots.
        gain_variance = point["default_wrapped"] + point["matching_wrapped"]
        left_variance = point["default_other"] + point["matching_other"]
        gap = gain + left
        error = (left**2 * gain_variance + gain**2 * left_variance) ** 0.5 / gap**2
        share = gain / gap
        point["gap_closed"] = share
        point["gap_closed_95"] = _interval_95(share, error)
        line += f"; closes {share:.0%} +- {Z_95 * error:.0%} of the gap"
    return line


def _interval_95(value: float, error: float) -> list[float]:
    assert error >= 0
    return [value - Z_95 * error, value + Z_95 * error]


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
        rows = {(row["distance"], row["p"], row["decoder"]): row for row in load_results(path)}
        for distance, p in sorted({key[:2] for key in rows}):
            entry, line = _compare_point(
                *(rows[distance, p, name] for name in ("joining", "rust_weighted", "pymatching"))
            )
            summary.append({"results": path.stem} | entry)
            print(line)
    (RESULTS / "joining-summary.json").write_text(json.dumps(summary, indent=2) + "\n")


def _compare_point(joining: dict, default: dict, matching: dict) -> tuple[dict, str]:
    """The summary entry of one (L, p) and a line that describes it."""
    assert joining["errors_sha256"] == default["errors_sha256"]
    assert matching["errors_sha256"] == default["errors_sha256"]
    distance, p = default["distance"], default["p"]
    default_rate, joining_rate, matching_rate = rates = [
        row["failures"] / row["shots"] for row in (default, joining, matching)
    ]
    gain, gain_error = _difference(default)
    matching_excess, left_error = _difference(matching)
    left = -matching_excess
    gain_95 = _interval_95(gain, gain_error)
    entry = {
        "distance": distance,
        "p": p,
        "shots": default["shots"],
        "default": default_rate,
        "joining": joining_rate,
        "matching": matching_rate,
        "gain": gain,
        "gain_95": gain_95,
        "joining_minus_matching": left,
        "joining_minus_matching_95": _interval_95(left, left_error),
    }
    line = f"L={distance} p={p}: " + ", ".join(f"{rate:.4%}" for rate in rates)
    if default_rate > matching_rate:
        # gap closed = gain / (gain + left). The counts do not record how the errors of
        # gain and left correlate, so add them, which is safe for any correlation.
        gap = gain + left
        error = (abs(left) * gain_error + abs(gain) * left_error) / gap**2
        entry["gap_closed"] = gain / gap
        entry["gap_closed_95"] = _interval_95(gain / gap, error)
        line += (
            f"; {-gain / default_rate:+.1%} [{-gain_95[1] / default_rate:+.1%}, "
            f"{-gain_95[0] / default_rate:+.1%}]; closes {gain / gap:.0%} +- "
            f"{Z_95 * error:.0%} of the gap to matching"
        )
    return entry, line


if __name__ == "__main__":
    main()
