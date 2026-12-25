"""Monte Carlo logical error rates for toric-code decoders on identical error samples.

One experiment decodes the Z-error sector: independent Z errors at rate p on the qubits, detected
by the star stabilizers. With `noise = "phenomenological"`, L noisy measurement rounds, whose
outcomes flip at the same rate p, are followed by one perfect round. Qubits suffer fresh errors
before every round, the perfect one included. `noise = "phenomenological_periodic"` has L noisy
rounds and joins the last to the first instead. No experiment can do that, but simulations of
the bulk threshold often do, because it removes the time boundary.

A shot fails when the residual error flips either logical qubit. Both are also counted alone.

Errors are drawn with NumPy rather than Stim, because Stim does not promise the same samples for
the same seed on different machines. A sample depends only on the experiment seed, the noise
model, L, p and the chunk index, so any decoder run later with the same configuration sees the
same errors. The digest in each result row proves it.
"""

import csv
import functools
import hashlib
import importlib.metadata
import json
import os
import platform
import subprocess
import time
import tomllib
from collections.abc import Callable, Iterable
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, fields
from pathlib import Path
from typing import Protocol

import numpy as np
import scipy.sparse

from qutric import GraphUnionFindDecoder
from qutric.baselines import FusionBlossomDecoder, PyMatchingDecoder
from qutric.lattice import ToricCode, space_time_edges
from qutric.reference import DecodingGraph, Growth, decode_graph

CHUNK_SHOTS = 500
NOISE_MODELS = ("code_capacity", "phenomenological", "phenomenological_periodic")


class BatchDecoder(Protocol):
    def decode_batch(self, syndromes: np.ndarray) -> np.ndarray: ...


class ReferenceUnionFind:
    """The Python union-find decoder. `docs/reference-decoder.md` states its tie-break rule."""

    def __init__(self, node_count: int, edges: np.ndarray, growth: Growth) -> None:
        self._graph = DecodingGraph(node_count, edges)
        self._growth: Growth = growth

    def decode_batch(self, syndromes: np.ndarray) -> np.ndarray:
        decoded = [decode_graph(self._graph, s, growth=self._growth) for s in syndromes]
        return np.stack([result.correction for result in decoded])


# Each factory takes (node_count, edges) and returns a BatchDecoder.
DECODERS: dict[str, Callable[[int, np.ndarray], BatchDecoder]] = {
    "pymatching": PyMatchingDecoder,
    "fusion_blossom": FusionBlossomDecoder,
    # The Rust decoders return the same corrections as the reference decoders.
    "rust_weighted": functools.partial(GraphUnionFindDecoder, growth="weighted"),
    "rust_weighted_edges": functools.partial(GraphUnionFindDecoder, growth="weighted-edges"),
    "rust_uniform": functools.partial(GraphUnionFindDecoder, growth="uniform"),
    "reference_weighted": functools.partial(ReferenceUnionFind, growth="weighted"),
    "reference_weighted_edges": functools.partial(ReferenceUnionFind, growth="weighted-edges"),
    "reference_uniform": functools.partial(ReferenceUnionFind, growth="uniform"),
}


@dataclass(frozen=True)
class Experiment:
    """One configuration file. Every decoder sees the same `shots` errors at each (L, p)."""

    name: str
    noise: str
    decoders: tuple[str, ...]
    distances: tuple[int, ...]
    probabilities: tuple[float, ...]
    shots: int
    seed: int

    def __post_init__(self) -> None:
        if self.noise not in NOISE_MODELS:
            raise ValueError(f"noise must be one of {NOISE_MODELS}, got {self.noise!r}")
        unknown = set(self.decoders) - set(DECODERS)
        if unknown or not self.decoders:
            raise ValueError(f"decoders must be drawn from {sorted(DECODERS)}, got {self.decoders}")
        if not self.distances or min(self.distances) < 2:
            raise ValueError("distances must be at least 2")
        if not self.probabilities or not all(0 < p < 0.5 for p in self.probabilities):
            raise ValueError("probabilities must lie strictly between 0 and 0.5")
        if self.shots < 1:
            raise ValueError(f"shots must be positive, got {self.shots}")
        if self.seed < 0:
            raise ValueError(f"seed must be non-negative, got {self.seed}")

    @classmethod
    def load(cls, path: Path) -> "Experiment":
        raw = tomllib.loads(Path(path).read_text())
        if set(raw) != {f.name for f in fields(cls)}:
            raise ValueError(f"{path} must set exactly {[f.name for f in fields(cls)]}")
        return cls(
            **{
                key: tuple(value) if isinstance(value, list) else value
                for key, value in raw.items()
            }
        )


@dataclass(frozen=True)
class Problem:
    """A decoding graph with the two logical observables that a Z error can flip."""

    node_count: int
    edges: np.ndarray
    # Edge IDs whose residual parity decides whether X1 and X2 flip.
    logical_supports: tuple[np.ndarray, np.ndarray]
    # Rows are nodes, columns are edges.
    incidence: scipy.sparse.csr_array

    def syndromes(self, errors: np.ndarray) -> np.ndarray:
        assert errors.ndim == 2
        assert errors.shape[1] == len(self.edges)
        # A node meets at most six edges, so uint8 sums cannot overflow.
        return np.ascontiguousarray((self.incidence @ errors.T).T & 1).astype(np.uint8)

    def logical_flips(self, errors: np.ndarray) -> np.ndarray:
        assert errors.ndim == 2
        assert errors.shape[1] == len(self.edges)
        parities = [errors[:, support].sum(axis=1) & 1 for support in self.logical_supports]
        return np.stack(parities, axis=1).astype(bool)


@dataclass
class Counts:
    """Outcomes of one decoder at one (L, p). The first decoder is the paired reference."""

    shots: int = 0
    failures: int = 0
    failures_logical_1: int = 0
    failures_logical_2: int = 0
    syndrome_mismatches: int = 0
    only_this_failed: int = 0
    only_first_failed: int = 0
    decode_seconds: float = 0.0

    def __add__(self, other: "Counts") -> "Counts":
        return Counts(*(getattr(self, f.name) + getattr(other, f.name) for f in fields(self)))


# Takes (experiment, distance, p, chunk). Returns the counts per decoder and a digest of the errors.
ChunkRunner = Callable[[Experiment, int, float, int], tuple[list[Counts], bytes]]

RESULT_COLUMNS = (
    "distance",
    "noisy_rounds",
    "p",
    "decoder",
    *(f.name for f in fields(Counts)),
    "errors_sha256",
)


@functools.lru_cache(maxsize=4)
def build_problem(noise: str, distance: int) -> Problem:
    """The graph that detects Z errors, with one layer of vertices per measurement round."""
    if noise not in NOISE_MODELS:
        raise ValueError(f"noise must be one of {NOISE_MODELS}, got {noise!r}")
    code = ToricCode(distance)
    layers = {"code_capacity": 1, "phenomenological": distance + 1}.get(noise, distance)
    edges = space_time_edges(code.primal_edges, code.num_vertices, layers)
    if noise == "phenomenological_periodic":
        first_layer = np.arange(code.num_vertices)
        last_layer = first_layer + (layers - 1) * code.num_vertices
        edges = np.concatenate([edges, np.stack([last_layer, first_layer], axis=1)])
    node_count = layers * code.num_vertices
    assert edges.min() == 0, "the first node has edges"
    assert edges.max() == node_count - 1, "the last node has edges"
    offsets = code.num_qubits * np.arange(layers)[:, None]
    first, second = ((offsets + np.flatnonzero(row)).ravel() for row in code.logical_x)
    ones = np.ones(edges.size, dtype=np.uint8)
    columns = np.repeat(np.arange(len(edges)), 2)
    incidence = scipy.sparse.csr_array(
        (ones, (edges.ravel(), columns)), shape=(node_count, len(edges))
    )
    return Problem(node_count, edges, (first, second), incidence)


@functools.lru_cache(maxsize=16)
def _build_decoder(name: str, noise: str, distance: int) -> BatchDecoder:
    problem = build_problem(noise, distance)
    return DECODERS[name](problem.node_count, problem.edges)


def sample_errors(
    noise: str, distance: int, p: float, seed: int, chunk: int, shots: int
) -> np.ndarray:
    """Independent edge errors, one uint8 row per shot."""
    assert 0 <= p <= 1
    assert chunk >= 0
    assert shots >= 1
    key = [seed, NOISE_MODELS.index(noise), distance, round(p * 10**9), chunk]
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(key)))
    edge_count = len(build_problem(noise, distance).edges)
    return (rng.random((shots, edge_count)) < p).astype(np.uint8)


def _run_chunk(
    experiment: Experiment, distance: int, p: float, chunk: int
) -> tuple[list[Counts], bytes]:
    problem = build_problem(experiment.noise, distance)
    shots = min(CHUNK_SHOTS, experiment.shots - chunk * CHUNK_SHOTS)
    assert shots >= 1, "the chunk lies past the last shot"
    errors = sample_errors(
        experiment.noise, distance, p, seed=experiment.seed, chunk=chunk, shots=shots
    )
    syndromes = problem.syndromes(errors)
    counts = []
    first_failed = None
    for name in experiment.decoders:
        decoder = _build_decoder(name, experiment.noise, distance)
        start = time.perf_counter()
        corrections = decoder.decode_batch(syndromes)
        seconds = time.perf_counter() - start
        # NumPy would broadcast a wrong shape without an error.
        assert corrections.shape == errors.shape
        residual = errors ^ corrections
        flips = problem.logical_flips(residual)
        failed = flips.any(axis=1)
        if first_failed is None:
            first_failed = failed
        counts.append(
            Counts(
                shots=shots,
                failures=int(failed.sum()),
                failures_logical_1=int(flips[:, 0].sum()),
                failures_logical_2=int(flips[:, 1].sum()),
                syndrome_mismatches=int(problem.syndromes(residual).any(axis=1).sum()),
                only_this_failed=int((failed & ~first_failed).sum()),
                only_first_failed=int((first_failed & ~failed).sum()),
                decode_seconds=seconds,
            )
        )
    return counts, hashlib.sha256(np.packbits(errors)).digest()


def _environment() -> dict:
    def git(*args: str) -> str:
        return subprocess.run(
            ["git", *args], cwd=Path(__file__).parent, capture_output=True, text=True, check=True
        ).stdout.strip()

    packages = ("qutric", "numpy", "scipy", "stim", "pymatching", "fusion-blossom", "qldpc")
    installed = {package.name for package in importlib.metadata.distributions()}
    return {
        "python": platform.python_version(),
        "packages": {
            name: importlib.metadata.version(name) for name in packages if name in installed
        },
        "machine": platform.machine(),
        "cpu_count": os.cpu_count(),
        "git_commit": git("rev-parse", "HEAD"),
        # Untracked files are listed too: a result from uncommitted code must say so.
        "git_dirty": bool(
            git("status", "--porcelain", "--", ".", *("../../crates", "../../benchmarks/baselines"))
        ),
    }


def run(
    experiment: Experiment,
    output_dir: Path,
    workers: int,
    report: Callable[[str], None] = lambda line: None,
    run_chunk: ChunkRunner | None = None,
) -> Path:
    """Run every (L, p), write `<name>.csv` and `<name>.json`, and return the CSV path.

    `run_chunk` samples and decodes one chunk. The qutrit experiments bring their own.

    Points already in the CSV are kept when the stored configuration is identical, so an
    interrupted run can continue.
    """
    if workers < 1:
        raise ValueError(f"workers must be positive, got {workers}")
    output_dir.mkdir(parents=True, exist_ok=True)
    csv_path = output_dir / f"{experiment.name}.csv"
    done = _open_results(experiment, csv_path, workers)
    with ProcessPoolExecutor(workers) as pool:
        for distance in experiment.distances:
            for p in experiment.probabilities:
                if (distance, p) in done:
                    continue
                totals, errors_sha256 = _run_point(
                    pool, run_chunk or _run_chunk, experiment, distance, p
                )
                _append_rows(csv_path, experiment, distance, p, totals, errors_sha256)
                for name, total in zip(experiment.decoders, totals, strict=True):
                    report(
                        f"L={distance} p={p} {name}: {total.failures}/{total.shots} failed, "
                        f"{total.syndrome_mismatches} syndrome mismatches"
                    )
    return csv_path


def _open_results(experiment: Experiment, csv_path: Path, workers: int) -> set[tuple[int, float]]:
    """Create or check the result files, log this run, and return the points already done."""
    json_path = csv_path.with_name(f"{experiment.name}.json")
    # Round-trip through JSON so tuples compare equal to the stored lists.
    config = json.loads(json.dumps(asdict(experiment)))
    done = set()
    runs = []
    if csv_path.exists():
        stored = json.loads(json_path.read_text())
        if stored["experiment"] != config or stored["chunk_shots"] != CHUNK_SHOTS:
            raise FileExistsError(f"{csv_path} holds results of a different configuration")
        done = {(row["distance"], row["p"]) for row in load_results(csv_path)}
        runs = stored["runs"]
    else:
        with csv_path.open("w", newline="") as file:
            csv.writer(file, lineterminator="\n").writerow(RESULT_COLUMNS)
    # Write the metadata before any result, so no row can exist without its provenance.
    runs.append(
        _environment() | {"workers": workers, "started": time.strftime("%FT%TZ", time.gmtime())}
    )
    metadata = {"experiment": config, "chunk_shots": CHUNK_SHOTS, "runs": runs}
    json_path.write_text(json.dumps(metadata, indent=2) + "\n")
    return done


def _run_point(
    pool: ProcessPoolExecutor,
    run_chunk: ChunkRunner,
    experiment: Experiment,
    distance: int,
    p: float,
) -> tuple[list[Counts], str]:
    """Totals per decoder at one (L, p), and the digest of the errors they all saw."""
    chunk_count = -(-experiment.shots // CHUNK_SHOTS)
    futures = [
        pool.submit(run_chunk, experiment, distance, p, chunk) for chunk in range(chunk_count)
    ]
    totals = [Counts() for _ in experiment.decoders]
    digest = hashlib.sha256()
    for future in futures:  # In chunk order, because the digest depends on it.
        counts, chunk_digest = future.result()
        totals = [total + count for total, count in zip(totals, counts, strict=True)]
        digest.update(chunk_digest)
    for total in totals:
        assert total.shots == experiment.shots
        assert total.failures <= total.shots
    return totals, digest.hexdigest()


def _append_rows(
    csv_path: Path,
    experiment: Experiment,
    distance: int,
    p: float,
    totals: list[Counts],
    errors_sha256: str,
) -> None:
    noisy_rounds = 0 if experiment.noise == "code_capacity" else distance
    with csv_path.open("a", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        for name, total in zip(experiment.decoders, totals, strict=True):
            values = asdict(total) | {"decode_seconds": round(total.decode_seconds, 4)}
            row = [distance, noisy_rounds, p, name, *values.values(), errors_sha256]
            assert len(row) == len(RESULT_COLUMNS)
            writer.writerow(row)


def load_results(path: Path) -> list[dict]:
    """Read a result CSV with numbers converted from text."""
    text = {"decoder", "errors_sha256"}
    real = {"p", "decode_seconds"}
    with Path(path).open(newline="") as file:
        return [
            {
                name: value if name in text else float(value) if name in real else int(value)
                for name, value in row.items()
            }
            for row in csv.DictReader(file)
        ]


def total_mismatches(rows: Iterable[dict]) -> int:
    """Shots whose correction left a nonzero syndrome. Anything but zero is a decoder bug."""
    return sum(row["syndrome_mismatches"] for row in rows)
