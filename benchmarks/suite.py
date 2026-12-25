"""Benchmark QUTRIC decoders and baselines on identical seeded samples.

    uv run benchmarks/suite.py --config quick --out /tmp/bench
    uv run benchmarks/suite.py --config full --out benchmarks/results/<name>

Each decoder and workload pair runs in its own pinned process, so memory and
warm-up never leak from one decoder to the next. benchmarks/README.md defines
every number this writes.
"""

import argparse
import ctypes
import importlib
import json
import multiprocessing
import os
import resource
import statistics
import subprocess
import sys
import tempfile
import time
from collections.abc import Callable
from multiprocessing.queues import Queue
from multiprocessing.synchronize import Barrier
from pathlib import Path
from typing import Any

import machine
import numpy as np
from decoders import DECODERS, QUBIT_DECODERS
from workloads import Problem, Samples, problem_of, sample

from qutric.qutrit.baselines import native_module

HERE = Path(__file__).resolve().parent
NATIVE = HERE.parent / "target" / "native"
AGREEMENT_SHOTS = 300
QUANTILES = {"p50": 0.5, "p95": 0.95, "p99": 0.99, "p99.9": 0.999}
clock = time.perf_counter_ns
Decode = Callable[[np.ndarray], np.ndarray]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", default="quick", help="a name in benchmarks/configs")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--decoders", nargs="+", choices=DECODERS)
    arguments = parser.parse_args()
    config = json.loads((HERE / "configs" / f"{arguments.config}.json").read_text())
    # Qutrit configurations name their decoders. The others run every qubit decoder.
    decoders = arguments.decoders or config.get("decoders", list(QUBIT_DECODERS))
    build_native()
    native_module()
    arguments.out.mkdir(parents=True, exist_ok=False)
    offset = machine.clock_offset()
    report = {"config": config, "machine": machine.describe(), "results": []}

    with tempfile.TemporaryDirectory() as scratch:
        shim = Path(scratch) / "alloc_counter.so"
        subprocess.run(
            ["cc", "-O2", "-shared", "-fPIC", "-o", shim, HERE / "alloc_counter.c"], check=True
        )
        for workload in config["workloads"]:
            entries = []
            for name in decoders:
                job = {**config["defaults"], **workload, "decoder": name}
                entries.append(run_job(job, arguments.out, shim))
                # A paused machine may resume on another host, so its results would not compare.
                shift = machine.clock_offset() - offset
                if abs(shift) > 1:
                    raise RuntimeError(
                        f"the machine was suspended or its clock moved {shift:.0f} s"
                    )
            share_failures(entries)
            hashes = {entry["timing"]["syndrome_sha256"] for entry in entries}
            assert len(hashes) == 1, "decoders saw different samples"
            report["results"] += entries
    (arguments.out / "results.json").write_text(json.dumps(report, indent=1) + "\n")


def run_job(job: dict, folder: Path, shim: Path) -> dict:
    """Measure one decoder on one workload, each mode in a child process of its own."""
    label = f"{job['decoder']}-{job['noise']}-L{job['distance']}-p{job['probability']}"
    latency_path = folder / f"latency-{label}.npz"
    print(label, file=sys.stderr, flush=True)
    timing = run_child("timing", {**job, "latency_path": str(latency_path)})
    entry = {
        "decoder": job["decoder"],
        "output": DECODERS[job["decoder"]].output,
        "noise": job["noise"],
        "distance": job["distance"],
        "probability": job["probability"],
        "seed": job["seed"],
        "timing": timing,
        "stages": derive(timing, timing["syndrome_bits"]),
        "allocations": run_child("allocations", job, preload=shim),
    }
    if job.get("scaling"):
        entry["scaling"] = run_child("scaling", job)
    return entry


def calls_ns(decode: Decode, rows: list[np.ndarray]) -> np.ndarray:
    """Time each call on its own. The clock itself costs tens of nanoseconds."""
    times = np.empty(len(rows), dtype=np.int64)
    for index, row in enumerate(rows):
        start = clock()
        decode(row)
        times[index] = clock() - start
    return times


def summarize(times: np.ndarray, shots: int) -> dict:
    """Mean and quantiles, omitting any quantile with under ten distinct shots beyond it."""
    summary = {"samples": len(times), "mean": float(times.mean())}
    for name, quantile in QUANTILES.items():
        enough = shots * (1 - quantile) >= 10 - 1e-9
        summary[name] = float(np.quantile(times, quantile)) if enough else None
    return summary


def batch_ns_per_shot(
    decode_batch: Decode, syndromes: np.ndarray, size: int, repeats: int
) -> list[float]:
    """Decode every row in chunks of `size`, so each size sees the same shots."""
    assert 0 < size <= len(syndromes)
    chunks = [syndromes[i : i + size] for i in range(0, len(syndromes), size)]
    walls = []
    for _ in range(repeats):
        start = clock()
        for chunk in chunks:
            decode_batch(chunk)
        walls.append((clock() - start) / len(syndromes))
    return walls


def check_outcomes(
    kind: str, problem: Problem, samples: Samples, output: np.ndarray
) -> dict | None:
    """Count corrections that miss the syndrome separately from logical failures."""
    if kind == "none":
        return None
    output = np.asarray(output, dtype=np.uint8)
    shots = len(output)
    syndromes, flips = samples.syndromes[:shots], samples.logical_flips[:shots]
    mismatches = None
    predicted = output
    if kind == "correction":
        mismatches = int((problem.syndromes(output) != syndromes).any(axis=1).sum())
        predicted = problem.logical_flips(output)
    failed = np.flatnonzero((predicted != flips).any(axis=1)).tolist()
    return {"syndrome_mismatches": mismatches, "failed_shots": failed}


def share_failures(entries: list[dict]) -> None:
    """Count failures on the shots that every decoder finished, so the counts compare."""
    outcomes = [e["timing"]["outcomes"] for e in entries if e["timing"]["outcomes"]]
    shared = min(e["timing"]["shots"] for e in entries)
    for outcome in outcomes:
        failed = outcome.pop("failed_shots")
        outcome["logical_failures"] = len(failed)
        outcome["shared_shots"] = shared
        outcome["shared_logical_failures"] = sum(shot < shared for shot in failed)


def measure_import(module: str) -> dict:
    """Load a library in a fresh interpreter that holds NumPy but nothing else of ours."""
    code = (
        "import importlib, json, sys, time, numpy, machine\n"
        "kib, start = machine.status_kib('VmRSS'), time.perf_counter_ns()\n"
        "importlib.import_module(sys.argv[1])\n"
        "ns = time.perf_counter_ns() - start\n"
        "print(json.dumps({'ns': ns, 'rss_kib': machine.status_kib('VmRSS') - kib}))"
    )
    command = [sys.executable, "-c", code, module]
    result = subprocess.run(command, cwd=HERE, check=True, stdout=subprocess.PIPE)
    return json.loads(result.stdout)


def check_agreement(
    build: type, problem: Problem, syndromes: np.ndarray, output: np.ndarray
) -> dict:
    """Stop the run unless the Rust corrections equal the reference decoder's."""
    shots = min(len(output), AGREEMENT_SHOTS)
    expected = build.reference(problem).decode_batch(syndromes[:shots])
    different = int((expected != output[:shots]).any(axis=1).sum())
    if different:
        raise RuntimeError(f"{different} of {shots} corrections differ from the reference")
    return {"shots": shots, "different": different}


def check_flips(build: type, problem: Problem, syndromes: np.ndarray, output: np.ndarray) -> dict:
    """Stop the run unless predicted flips equal those of the full corrections, on every shot."""
    expected = problem.logical_flips(build.corrections(problem).decode_batch(syndromes))
    different = int((expected != output).any(axis=1).sum())
    if different:
        raise RuntimeError(f"{different} of {len(output)} logical flips differ from the correction")
    return {"shots": len(output), "different": different}


def build_native() -> None:
    manifest = HERE / "native" / "Cargo.toml"
    build = ["cargo", "build", "--release", "--locked", "--manifest-path", manifest]
    subprocess.run([*build, "--target-dir", NATIVE], check=True)


def measure_native(
    build: type, problem: Problem, syndromes: np.ndarray, output: np.ndarray, repeats: int
) -> dict:
    """Time the same decoder from Rust, on the same syndromes, without Python."""
    with tempfile.TemporaryDirectory() as folder:
        paths = [Path(folder) / name for name in ("syndromes", "corrections", "edges")]
        paths[0].write_bytes(syndromes.tobytes())
        paths[2].write_bytes(problem.edges.astype("<u4").tobytes())
        toric = problem.noise == "code_capacity"
        shape = ["toric", problem.distance] if toric else ["graph", problem.node_count, paths[2]]
        binary = NATIVE / "release" / "qutric-native-benchmark"
        command = [binary, "time", build.growth, repeats, paths[0], paths[1], *shape]
        text = subprocess.run(map(str, command), check=True, stdout=subprocess.PIPE).stdout
        if paths[1].read_bytes() != output.tobytes():
            raise RuntimeError("the native and Python calls returned different corrections")
    return json.loads(text)


def measure(job: dict) -> dict:
    """Run every timing for one decoder on one workload, inside its own process."""
    problem = problem_of(job)
    samples = sample(problem, job["probability"], job["shots"], job["seed"])
    syndromes, repeats = samples.syndromes, job["repeats"]
    build = DECODERS[job["decoder"]]

    steal = machine.steal_ms()
    imports = [measure_import(build.module) for _ in range(repeats)]
    importlib.import_module(build.module)
    rss = {"before_build": machine.status_kib("VmRSS")}
    decoder, construction = measure_construction(build, problem, syndromes[0], repeats)
    rss["after_build"] = machine.status_kib("VmRSS")

    shots = affordable_shots(decoder, syndromes, job)
    used = syndromes[:shots]
    zeros = np.zeros_like(used)
    rows, zero_rows = list(used), list(zeros)
    calls_ns(decoder.decode, rows)
    passes = np.stack([calls_ns(decoder.decode, rows) for _ in range(repeats)])
    zero_calls = calls_ns(decoder.decode, zero_rows)
    batches = measure_batches(decoder.decode_batch, used, zeros, job["batch_sizes"], repeats)

    output, events = measure_events(decoder.decode_batch, used)
    rss["after_decode"] = machine.status_kib("VmRSS")
    rss["peak"] = machine.status_kib("VmHWM")

    singles = np.stack([decoder.decode(row) for row in used[:200]])
    rust = {}
    if hasattr(build, "reference"):
        rust = {
            "agreement": check_agreement(build, problem, used, output),
            "workspace_bytes": decoder.workspace_bytes,
        }
        if problem.dimension == 2:  # The driver in `native/` only runs the qubit decoders.
            rust["native"] = measure_native(build, problem, used, output, repeats)
    if hasattr(build, "corrections"):
        rust = {"agreement": check_flips(build, problem, used, output)}
    np.savez_compressed(job["latency_path"], ns=passes.astype(np.uint32))
    return {
        "shots": shots,
        "syndrome_bits": problem.node_count,
        "simulation_ns_per_shot": {
            "errors": samples.error_ns / job["shots"],
            "syndromes": samples.syndrome_ns / job["shots"],
        },
        "syndrome_sha256": samples.sha256,
        "imports": imports,
        **construction,
        "latency_ns": summarize(passes.ravel(), shots),
        "best_of_passes_ns": summarize(passes.min(axis=0), shots),
        "zero_syndrome_call_ns": summarize(zero_calls, shots),
        "batches": batches,
        **events,
        "steal_ms": machine.steal_ms() - steal,
        "rss_kib": rss,
        "defects_per_shot": float(used.sum() / shots),
        "outcomes": check_outcomes(build.output, problem, samples, output),
        **rust,
        "single_matches_batch": bool((singles == np.asarray(output)[:200]).all()),
    }


def measure_construction(
    build: type, problem: Problem, syndrome: np.ndarray, repeats: int
) -> tuple[Any, dict]:
    """Build the decoder `repeats` times. Returns the last one and the times."""
    assert repeats > 0
    constructions, first_decodes = [], []
    for _ in range(repeats):
        start = clock()
        decoder = build(problem)
        built = clock()
        # Some decoders finish building their graph on the first decode.
        decoder.decode(syndrome)
        first_decodes.append(clock() - built)
        constructions.append(built - start)
    return decoder, {"construction_ns": constructions, "first_decode_ns": first_decodes}


def affordable_shots(decoder: Any, syndromes: np.ndarray, job: dict) -> int:
    """Slow decoders get a prefix of the same samples, sized by a short trial."""
    trial = min(20, len(syndromes))
    start = clock()
    for row in syndromes[:trial]:
        decoder.decode(row)
    per_shot = (clock() - start) / trial
    passes = job["repeats"] * (1 + len(job["batch_sizes"]))
    affordable = int(job["seconds"] * 1e9 / per_shot / passes)
    return max(trial, min(len(syndromes), affordable))


def measure_batches(
    decode_batch: Decode, used: np.ndarray, zeros: np.ndarray, sizes: list[int], repeats: int
) -> dict[int, dict]:
    """Time each batch size that fits, and all shots in one call."""
    assert used.shape == zeros.shape
    shots = len(used)
    fitting = [size for size in sizes if size <= shots]
    if shots not in fitting:
        fitting.append(shots)
    return {
        size: {
            "ns_per_shot": batch_ns_per_shot(decode_batch, used, size, repeats),
            "zero_ns_per_shot": batch_ns_per_shot(decode_batch, zeros, size, repeats),
        }
        for size in fitting
    }


def measure_events(decode_batch: Decode, used: np.ndarray) -> tuple[np.ndarray, dict]:
    """Decode everything once under the event counters. Returns the output and the counts."""
    counters = machine.EventCounters()
    switches = resource.getrusage(resource.RUSAGE_SELF).ru_nivcsw
    cpu, wall = time.process_time_ns(), clock()
    with counters:
        output = decode_batch(used)
    cpu, wall = time.process_time_ns() - cpu, clock() - wall
    switches = resource.getrusage(resource.RUSAGE_SELF).ru_nivcsw - switches
    return output, {
        "cpu_utilization": cpu / wall,
        "events_per_shot": {name: count / len(used) for name, count in counters.counts.items()},
        "involuntary_context_switches": switches,
    }


def measure_allocations(job: dict) -> dict:
    """Count allocations per decode. Runs under the preloaded alloc_counter.c."""
    libc = ctypes.CDLL(None)
    calls, size = libc.qutric_alloc_calls, libc.qutric_alloc_bytes
    calls.restype = size.restype = ctypes.c_ulong
    problem = problem_of(job)
    shots = min(job["shots"], 200)
    syndromes = sample(problem, job["probability"], shots, job["seed"]).syndromes
    decoder = DECODERS[job["decoder"]](problem)
    rows = list(syndromes)

    def count(work: Callable[[], object]) -> tuple[int, int]:
        work()  # Let workspaces grow to their final size first.
        before = calls(), size()
        work()
        return calls() - before[0], size() - before[1]

    def singles() -> None:
        for row in rows:
            decoder.decode(row)

    single = count(singles)
    batch = count(lambda: decoder.decode_batch(syndromes))
    half = count(lambda: decoder.decode_batch(syndromes[: shots // 2]))
    rest = shots - shots // 2
    return {
        "shots": shots,
        "single_calls_per_decode": single[0] / shots,
        "single_bytes_per_decode": single[1] / shots,
        # The slope between two batch sizes removes what each batch call costs.
        "batch_calls_per_extra_shot": (batch[0] - half[0]) / rest,
        "batch_bytes_per_extra_shot": (batch[1] - half[1]) / rest,
    }


def _scaling_worker(job: dict, cpu: int, barrier: Barrier, queue: Queue) -> None:
    """Decode for a fixed time on one CPU, starting together with the other workers."""
    os.sched_setaffinity(0, {cpu})
    problem = problem_of(job)
    syndromes = sample(problem, job["probability"], 1024, job["seed"]).syndromes
    decoder = DECODERS[job["decoder"]](problem)
    start = clock()
    decoder.decode_batch(syndromes[:16])
    chunk = max(1, min(1024, int(16 * 0.05e9 / (clock() - start))))
    decoder.decode_batch(syndromes[:chunk])
    barrier.wait()
    start = clock()
    deadline = start + int(job["scaling_seconds"] * 1e9)
    shots = 0
    while clock() < deadline:  # The deadline bounds this loop.
        decoder.decode_batch(syndromes[:chunk])
        shots += chunk
    queue.put(shots / (clock() - start) * 1e9)


def measure_scaling(job: dict) -> dict[int, dict]:
    """Total throughput of independent processes, one per CPU."""
    order, physical = machine.cpu_order()
    context = multiprocessing.get_context("spawn")
    counts = sorted(count for count in {1, 2, physical, len(order)} if count <= len(order))
    result = {n: {"cpus": order[:n], "shots_per_second": []} for n in counts}
    # Interleave the worker counts so that slow machine drift hits all of them.
    for _ in range(job["repeats"]):
        for workers in counts:
            barrier, queue = context.Barrier(workers), context.Queue()
            processes = [
                context.Process(target=_scaling_worker, args=(job, cpu, barrier, queue))
                for cpu in order[:workers]
            ]
            for process in processes:
                process.start()
            total = sum(queue.get(timeout=300) for _ in processes)
            for process in processes:
                process.join()
            result[workers]["shots_per_second"].append(total)
    return result


MODES = {"timing": measure, "allocations": measure_allocations, "scaling": measure_scaling}


def run_child(mode: str, job: dict, preload: Path | None = None) -> dict:
    environment = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    if preload is not None:
        # Route small Python objects through malloc so the shim sees them.
        environment.update(LD_PRELOAD=str(preload), PYTHONMALLOC="malloc")
    command = [sys.executable, __file__, "--child", mode, json.dumps(job)]
    result = subprocess.run(
        command, env=environment, stdout=subprocess.PIPE, text=True, check=False
    )
    if result.returncode != 0:
        raise RuntimeError(f"{mode} failed for {job}")
    return json.loads(result.stdout.splitlines()[-1])


def child(mode: str, job: str) -> None:
    if mode != "scaling":
        os.sched_setaffinity(0, {machine.cpu_order()[0][-1]})
    print(json.dumps(MODES[mode](json.loads(job))))


def derive(timing: dict, bits: int) -> dict[str, float]:
    """Split the measured times into the stages the report compares."""
    batches = timing["batches"]
    largest = str(max(map(int, batches)))
    per_shot = statistics.median(batches[largest]["ns_per_shot"])
    zero = statistics.median(batches[largest]["zero_ns_per_shot"])
    stages = {
        "shots_per_second": 1e9 / per_shot,
        "syndrome_bits_per_second": bits * 1e9 / per_shot,
        "decoding_ns": per_shot - zero,
        "batch_per_shot_overhead_ns": zero,
        "single_call_overhead_ns": timing["zero_syndrome_call_ns"]["p50"] - zero,
    }
    if "1" in batches:
        stages["batch_call_overhead_ns"] = (
            statistics.median(batches["1"]["zero_ns_per_shot"]) - zero
        )
    return stages


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        child(*sys.argv[2:4])
    else:
        main()
