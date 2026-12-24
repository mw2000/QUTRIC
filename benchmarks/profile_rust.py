"""Show where the Rust decoder spends its time, by phase and by source line.

    uv run benchmarks/profile_rust.py --distance 17 --probability 0.05 --growth weighted

Samples the native driver with `perf` on the CPU clock, which needs no hardware counters. Phases
come from the inlined call chain of each sample. Needs `perf` and `addr2line`.
"""

import argparse
import json
import re
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np
from decoders import DECODERS
from suite import NATIVE, build_native
from workloads import problem_for, sample

BINARY = NATIVE / "release" / "qutric-native-benchmark"
# The first name found in a sample's call chain, innermost frame first, is its phase.
PHASES = {
    "BinaryHeap": "priority queue",
    "sift_": "priority queue",
    "enqueue": "priority queue",
    "check_inputs": "input check",
    "check_binary": "input check",
    "initialize": "syndrome scan and setup",
    "retain_odd_roots": "active cluster list",
    "grow_first_round": "first round",
    "grow_half_edge": "edge growth",
    "merge_fused": "cluster merging",
    "peel": "forest and peeling",
    "reset": "workspace reset",
    "grow_first_round": "first growth round",
    "grow_weighted": "growth loop",
    "grow_uniform": "growth loop",
    "decode_checked": "clearing the correction",
}


def run(*command):
    return subprocess.run(map(str, command), check=True, capture_output=True, text=True).stdout


def load_segments():
    """(file offset, size, virtual address) of each loadable segment."""
    rows = re.findall(r"LOAD\s+(\S+)\s+(\S+)\s+\S+\s+(\S+)", run("readelf", "-lW", BINARY))
    return [(int(offset, 16), int(size, 16), int(at, 16)) for offset, at, size in rows]


def sampled_addresses(data):
    """Samples per virtual address in the driver, and samples per other library."""
    inside, outside = Counter(), Counter()
    segments = load_segments()
    for line in run("perf", "script", "-i", data, "-F", "ip,dso,dsoff").splitlines():
        library, offset = re.search(r"\((.*?)(?:\+0x([0-9a-f]+))?\)\s*$", line).groups()
        if Path(library).name != BINARY.name or offset is None:
            outside[Path(library).name] += 1
            continue
        offset = int(offset, 16)
        inside[next(offset - o + at for o, size, at in segments if o <= offset < o + size)] += 1
    return inside, outside


def call_chains(addresses):
    """The inlined (function, location) frames at each address, innermost first."""
    functions = {}

    def enclosing(name, location):
        """The function around a line of our crates. addr2line can name an outer one instead."""
        path, _, line = location.split(" ")[0].rpartition(":")
        if "crates/" not in path or not line.isdigit():
            return name
        if path not in functions:
            text = Path(path).read_text().splitlines()
            starts = [(n, re.search(r"\bfn (\w+)", row)) for n, row in enumerate(text, 1)]
            functions[path] = [(n, match[1]) for n, match in starts if match]
        before = [function for n, function in functions[path] if n <= int(line)]
        return before[-1] if before else name

    listing = run("addr2line", "-aifC", "-e", BINARY, *map(hex, addresses)).splitlines()
    chains, frames = {}, []
    for line in listing:
        if line.startswith("0x"):
            frames = chains.setdefault(int(line, 16), [])
        else:
            frames.append(line)
    return {
        at: [(enclosing(*frame), frame[1]) for frame in zip(f[::2], f[1::2], strict=True)]
        for at, f in chains.items()
    }


def phase_of(chain):
    for function, _ in chain:
        for name, phase in PHASES.items():
            if name in function:
                return phase
    return "other"


def source_line(chain):
    """The innermost frame inside our own crates."""
    for _, location in chain:
        match = re.search(r"crates/(\S+)", location)
        if match:
            return match[1]
    return "outside crates/"


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--noise", default="code_capacity")
    parser.add_argument("--distance", type=int, required=True)
    parser.add_argument("--probability", type=float, required=True)
    parser.add_argument("--growth", choices=("weighted", "uniform"), default="weighted")
    parser.add_argument("--shots", type=int, default=4000)
    parser.add_argument("--seconds", type=float, default=8)
    parser.add_argument("--seed", type=int, default=20261224)
    options = parser.parse_args()
    build_native()

    problem = problem_for(options.noise, options.distance)
    samples = sample(problem, options.probability, options.shots, options.seed)
    decoder = DECODERS[f"rust-{options.growth}"](problem)
    counts = [decoder.decode_with_metrics(row)[1] for row in samples.syndromes]
    work = {key: float(np.mean([count[key] for count in counts])) for key in counts[0]}
    work.pop("decoding_ns")

    with tempfile.TemporaryDirectory() as name:
        folder = Path(name)
        (folder / "syndromes").write_bytes(samples.syndromes.tobytes())
        (folder / "edges").write_bytes(problem.edges.astype("<u4").tobytes())
        toric = options.noise == "code_capacity"
        shape = ["graph", problem.node_count, folder / "edges"]
        files = [folder / "syndromes", folder / "corrections"]
        files += ["toric", options.distance] if toric else shape

        def loop(repeats, *prefix):
            output = run(*prefix, BINARY, "loop", options.growth, repeats, *files)
            return json.loads(output.splitlines()[-1])["batch_ns_per_shot"]

        repeats = max(1, int(options.seconds * 1e9 / (loop(5) * options.shots)))
        plain = loop(repeats)
        data = folder / "perf.data"
        record = ["perf", "record", "-q", "-e", "cpu-clock:u", "-F", 2999, "-o", data, "--"]
        sampled = loop(repeats, *record)
        inside, outside = sampled_addresses(data)

    chains = call_chains(list(inside))
    phases, lines = Counter(), Counter()
    for library, count in outside.items():
        phases[f"in {library}"] += count
    for address, count in inside.items():
        phases[phase_of(chains[address])] += count
        lines[source_line(chains[address])] += count
    total = sum(phases.values())
    print(json.dumps({"options": vars(options), "samples": total, "work_per_shot": work}))
    print(f"{plain:.0f} ns per shot, {sampled:.0f} under perf")
    for title, table in (("Phase", phases), ("Source line", lines)):
        print(f"\n| {title} | Share | ns per shot |\n| --- | --- | --- |")
        for key, count in table.most_common(14):
            print(f"| {key} | {count / total:.1%} | {plain * count / total:.0f} |")


if __name__ == "__main__":
    main()
