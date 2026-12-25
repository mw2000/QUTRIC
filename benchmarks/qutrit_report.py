"""Turn the results.json of a qutrit benchmark into summary.md and a figure, next to it.

uv run benchmarks/qutrit_report.py benchmarks/results/<name>
"""

import argparse
import json
import statistics
from pathlib import Path

import matplotlib.pyplot as plt
from report import finish, microseconds, per_shot, point, save, section_header, speedup, table

BASELINE = "qutrit-clustering"
"""The fastest published decoder, which every speedup is measured against."""

# Color, marker, and what a reader must know to compare the times.
DECODERS = {
    "qutrit-rust": ("#ff7f0e", "D", "Rust, QUTRIC"),
    "qutrit-rust-logicals": ("#9467bd", "*", "Rust, QUTRIC, returns only the logical shifts"),
    "qutrit-clustering": ("#1f77b4", "o", "Rust, our code for a published decoder"),
    "qutrit-clustering-neighbors": (
        "#17becf",
        "p",
        "Rust, our code, with the charge rule of the paper",
    ),
    "qutrit-matching-clustering": ("#2ca02c", "^", "Rust, our code for a published decoder"),
    "qutrit-qldpc-union-find": ("#8c564b", "h", "Python, the authors' code"),
    "qutrit-minimum-weight": ("#7f7f7f", "s", "HiGHS called from Python"),
    "qutrit-reference": ("#d62728", "v", "Python, QUTRIC"),
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder
    report = json.loads((folder / "results.json").read_text())
    results = [entry for entry in report["results"] if entry["decoder"] in DECODERS]
    draw(results, folder)
    parts = [
        *section_header(report["config"], report["machine"]),
        "All times are for the Z-error sector alone. Faulty workloads have L noisy rounds and a "
        "perfect one. Microseconds per shot are for the largest batch, as medians over repeats. "
        "P50 and P99 are for single calls from Python.",
        table(["Decoder", "Code"], [[name, DECODERS[name][2]] for name in names_in(results)]),
        "**Speedup** divides the time of `qutrit-clustering` by the time of the row, so below 1 "
        "is slower. Brackets give the range over repeats. **Failures** are logical failures. Slow "
        "decoders finish fewer shots, so the last failure column counts only the shots that every "
        "decoder in that workload finished.",
        workload_table(results),
        "![Decoding time by distance](qutrit-times.png)",
    ]
    (folder / "summary.md").write_text("\n\n".join(parts) + "\n")


def names_in(results: list[dict]) -> list[str]:
    present = {entry["decoder"] for entry in results}
    return [name for name in DECODERS if name in present]


def workload_table(results: list[dict]) -> str:
    by_key = {(*point(entry), entry["decoder"]): entry for entry in results}
    rows = []
    for workload in sorted({point(entry) for entry in results}):
        for name in names_in(results):
            entry = by_key.get((*workload, name))
            if entry is None:
                continue
            baseline = per_shot(by_key[(*workload, BASELINE)])
            outcomes, latency = entry["timing"]["outcomes"], entry["timing"]["latency_ns"]
            wrong = outcomes["syndrome_mismatches"]
            rows.append(
                [
                    "perfect" if workload[0] == "code_capacity" else "faulty",
                    *workload[1:],
                    name,
                    microseconds(statistics.median(per_shot(entry))),
                    speedup(baseline, per_shot(entry)),
                    microseconds(latency["p50"]),
                    microseconds(latency["p99"]),
                    f"{outcomes['logical_failures']} of {entry['timing']['shots']}",
                    "{shared_logical_failures} of {shared_shots}".format(**outcomes),
                    "n/a" if wrong is None else wrong,
                ]
            )
    header = ["Noise", "L", "p", "Decoder", "µs per shot", "Speedup", "P50", "P99"]
    return table([*header, "Failures", "On shared shots", "Wrong syndromes"], rows)


def draw(results: list[dict], folder: Path) -> None:
    """Time against distance, one panel per noise model, at its most sampled error rate."""
    figure, axes = plt.subplots(1, 2, figsize=(11, 4.4))
    titles = {"code_capacity": "Perfect measurement", "phenomenological": "L noisy rounds"}
    for axis, (noise, title) in zip(axes, titles.items(), strict=True):
        entries = [entry for entry in results if entry["noise"] == noise]
        rate = statistics.mode(p for _, p in sorted({point(entry)[1:] for entry in entries}))
        for name in names_in(results):
            color, marker, _ = DECODERS[name]
            chosen = [e for e in entries if e["decoder"] == name and e["probability"] == rate]
            points = sorted((e["distance"], statistics.median(per_shot(e)) / 1e3) for e in chosen)
            axis.plot(*zip(*points, strict=True), color=color, marker=marker, label=name)
        finish(axis, f"{title}, p = {rate}", "code distance L", "µs per shot, batched")
        ticks = sorted({entry["distance"] for entry in entries})
        axis.set_xticks(ticks, [str(tick) for tick in ticks])
        axis.minorticks_off()
    save(figure, folder / "qutrit-times.png")


if __name__ == "__main__":
    main()
