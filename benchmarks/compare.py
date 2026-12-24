"""Compare two versions of one decoder, or two decoders, from alternating suite runs on one machine.

    uv run benchmarks/compare.py rust-weighted --old A.json B.json --new C.json D.json
    uv run benchmarks/compare.py rust-logicals --old-decoder rust-weighted --old A.json --new A.json

Each file is a results.json from benchmarks/suite.py.
"""

import argparse
import json
import statistics
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("decoder")
    parser.add_argument("--old-decoder", help="the decoder to compare with, if it is another one")
    parser.add_argument("--old", nargs="+", type=Path, required=True)
    parser.add_argument("--new", nargs="+", type=Path, required=True)
    arguments = parser.parse_args()
    old_decoder = arguments.old_decoder or arguments.decoder
    old_commit, old = load(arguments.old, old_decoder)
    new_commit, new = load(arguments.new, arguments.decoder)
    versions = f"{old_decoder} {old_commit[:7]} to {arguments.decoder} {new_commit[:7]}"
    print(f"{versions}, batch µs per shot\n")
    print("| Noise | L | p | Before | After | Speedup | Lowest to highest | p99 speedup |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- |")
    for key, before in old.items():
        after = new[key]
        assert before["sha"] == after["sha"], f"different syndromes: {key}"
        ratio = statistics.median(before["ns"]) / statistics.median(after["ns"])
        low = min(before["ns"]) / max(after["ns"])
        high = max(before["ns"]) / min(after["ns"])
        tail = statistics.median(before["p99"]) / statistics.median(after["p99"])
        noise, distance, probability = key
        print(
            f"| {noise} | {distance} | {probability:.1%} "
            f"| {statistics.median(before['ns']) / 1000:.2f} "
            f"| {statistics.median(after['ns']) / 1000:.2f} "
            f"| {ratio:.2f}x | {low:.2f}x to {high:.2f}x | {tail:.2f}x |"
        )


def load(paths: list[Path], decoder: str) -> tuple[str, dict]:
    """Pool the repeats of every run, keyed by workload."""
    pooled = {}
    commits = set()
    for path in paths:
        report = json.loads(path.read_text())
        commits.add(report["machine"]["git_commit"])
        for entry in report["results"]:
            if entry["decoder"] != decoder:
                continue
            timing = entry["timing"]
            key = entry["noise"], entry["distance"], entry["probability"]
            row = pooled.setdefault(key, {"sha": set(), "ns": [], "p99": []})
            row["sha"].add(timing["syndrome_sha256"])
            batches = timing["batches"]
            row["ns"] += batches[max(batches, key=int)]["ns_per_shot"]
            row["p99"].append(timing["best_of_passes_ns"]["p99"])
    assert len(commits) == 1, f"runs come from different commits: {commits}"
    assert len(pooled) > 0, f"no run holds {decoder}"
    return commits.pop(), pooled


if __name__ == "__main__":
    main()
