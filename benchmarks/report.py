"""Turn a results.json into summary.md and figures, next to it.

uv run benchmarks/report.py benchmarks/results/<name>
"""

import argparse
import json
import statistics
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure

Focus = tuple[str, int, float]
"""Noise model, distance and error rate: one workload."""

STYLE = {
    "noop": ("#888888", "x"),
    "pymatching": ("#1f77b4", "o"),
    "pymatching-logicals": ("#7fb8e0", "s"),
    "fusion-blossom": ("#2ca02c", "^"),
    "reference-weighted": ("#d62728", "v"),
    "reference-uniform": ("#f0a0a0", "<"),
    "rust-weighted": ("#ff7f0e", "D"),
    "rust-uniform": ("#ffc27f", "P"),
    "rust-logicals": ("#9467bd", "*"),
    "rust-joining-logicals": ("#8c564b", "h"),
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder
    report = json.loads((folder / "results.json").read_text())
    results = report["results"]
    focus = next(point(e) for e in results if "scaling" in e)
    names = list(dict.fromkeys(e["decoder"] for e in results))
    draw_figures(results, focus, names, folder)
    (folder / "summary.md").write_text(summarize_report(report, focus))


def microseconds(value: float | None) -> str:
    return "n/a" if value is None else f"{value / 1000:,.2f}"


def per_shot(entry: dict) -> list[float]:
    """Batched time per shot in nanoseconds, one value per repeat, at the largest batch."""
    batches = entry["timing"]["batches"]
    return batches[max(batches, key=int)]["ns_per_shot"]


def point(entry: dict) -> Focus:
    return entry["noise"], entry["distance"], entry["probability"]


def spread(axis: Axes, name: str, points: list[tuple[float, list[float]]]) -> None:
    """Plot the median of each list of repeats, with bars from its minimum to its maximum."""
    color, marker = STYLE[name]
    points = sorted(points)
    middle = np.array([statistics.median(values) for _, values in points])
    low = middle - np.array([min(values) for _, values in points])
    high = np.array([max(values) for _, values in points]) - middle
    axis.errorbar(
        [x for x, _ in points],
        middle,
        yerr=[low, high],
        color=color,
        marker=marker,
        markersize=5,
        capsize=2,
        label=name,
    )


def finish(axis: Axes, title: str, x: str, y: str) -> None:
    axis.set(title=title, xlabel=x, ylabel=y)
    axis.set_xscale("log")
    axis.set_yscale("log")
    axis.grid(visible=True, which="both", alpha=0.25)


def save(figure: Figure, path: Path) -> None:
    """Save with one legend, outside the axes, so that it never covers data."""
    handles, labels = figure.axes[0].get_legend_handles_labels()
    figure.tight_layout()
    figure.legend(handles, labels, loc="center left", bbox_to_anchor=(1, 0.5), fontsize=9)
    figure.savefig(path, dpi=160, bbox_inches="tight")
    plt.close(figure)


def draw_figures(results: list[dict], focus: Focus, names: list[str], folder: Path) -> None:
    decoders = [name for name in names if name != "noop"]
    draw_scaling(results, focus, decoders, folder)
    draw_throughput(results, focus, decoders, folder)
    draw_latency(focus, names, folder)


def draw_scaling(results: list[dict], focus: Focus, names: list[str], folder: Path) -> None:
    """Time per shot against distance and error rate, then against distance with faulty rounds."""
    noise, distance, probability = focus
    faulty = [entry for entry in results if entry["noise"] == "phenomenological"]
    rate = min((e["probability"] for e in faulty), key=lambda p: abs(p - 0.01), default=None)
    figure, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    panels = (
        (
            axes[0],
            f"Perfect measurement, p = {probability}",
            [e for e in results if e["noise"] == noise and e["probability"] == probability],
            "distance",
        ),
        (
            axes[1],
            f"Perfect measurement, L = {distance}",
            [e for e in results if e["noise"] == noise and e["distance"] == distance],
            "probability",
        ),
        (
            axes[2],
            f"L noisy rounds, one sector, p = {rate}",
            [e for e in faulty if e["probability"] == rate],
            "distance",
        ),
    )
    for axis, title, entries, key in panels:
        for name in names:
            points = [
                (e[key], [value / 1000 for value in per_shot(e)])
                for e in entries
                if e["decoder"] == name
            ]
            if points:
                spread(axis, name, points)
        label = "code distance L" if key == "distance" else "physical error rate p"
        finish(axis, title, label, "µs per shot, batched")
        ticks = sorted({e[key] for e in entries})
        axis.set_xticks(ticks, [str(tick) for tick in ticks], fontsize=8, rotation=45)
        axis.minorticks_off()
    save(figure, folder / "scaling.png")


def draw_throughput(results: list[dict], focus: Focus, names: list[str], folder: Path) -> None:
    """Shots per second against batch size, and against the number of processes."""
    _, distance, probability = focus
    figure, (left, right) = plt.subplots(1, 2, figsize=(11, 4.4))
    for name in names:
        entry = next(e for e in results if e["decoder"] == name and point(e) == focus)
        batches = entry["timing"]["batches"]
        rates = [(int(b), [1e9 / v for v in batches[b]["ns_per_shot"]]) for b in batches]
        spread(left, name, rates)
        scaling = entry["scaling"]
        spread(right, name, [(int(n), scaling[n]["shots_per_second"]) for n in scaling])
        counts = sorted(map(int, scaling))
    title = f"L = {distance}, p = {probability}"
    finish(left, f"Throughput and batch size, {title}", "shots per batch call", "shots per second")
    finish(right, f"Independent processes, {title}", "processes", "shots per second")
    right.set_xticks(counts, [str(count) for count in counts])
    right.minorticks_off()
    save(figure, folder / "throughput.png")


def draw_latency(focus: Focus, names: list[str], folder: Path) -> None:
    """The fraction of single calls slower than each time."""
    noise, distance, probability = focus
    title = f"L = {distance}, p = {probability}"
    figure, axis = plt.subplots(figsize=(9, 4.4))
    for name in names:
        path = folder / f"latency-{name}-{noise}-L{distance}-p{probability}.npz"
        times = np.load(path)["ns"]
        color, _ = STYLE[name]
        for values, line, label in (
            (times.ravel(), "-", name),
            (times.min(axis=0), ":", None),
        ):
            values = np.sort(values) / 1000
            above = 1 - np.arange(len(values)) / len(values)
            axis.plot(values, above, line, color=color, label=label)
    finish(
        axis,
        f"Single-call latency, {title}\nSolid: every call. Dotted: best of the passes per shot",
        "µs",
        "fraction of calls at least this slow",
    )
    save(figure, folder / "latency.png")


def table(header: list[str], rows: list[list]) -> str:
    assert all(len(row) == len(header) for row in rows)
    lines = ["| " + " | ".join(header) + " |", "|" + " --- |" * len(header)]
    return "\n".join(lines + ["| " + " | ".join(map(str, row)) + " |" for row in rows])


def speedup(slow: list[float], fast: list[float]) -> str:
    """Ratio of medians, then the range from the least to the most favourable repeats."""
    ratio = statistics.median(slow) / statistics.median(fast)
    return f"{ratio:.2f}x ({min(slow) / max(fast):.2f} to {max(slow) / min(fast):.2f})"


def compare_with_matching(results: list[dict]) -> str:
    """Rust union-find against PyMatching, one row per workload.

    Like is compared with like: full corrections, then logical flips. Runs from before
    `rust-logicals` existed compare the full Rust correction with PyMatching's flips instead.
    """
    by_key = {(*point(e), e["decoder"]): e for e in results}
    flips = any(e["decoder"] == "rust-logicals" for e in results)
    names = ["pymatching", "pymatching-logicals", "rust-weighted"]
    header = ["Noise", "L", "p", "PyMatching", "PyMatching, logicals only", "Rust weighted"]
    if flips:
        names.append("rust-logicals")
        header += ["Rust, logicals only", "Speedup, full correction", "Speedup, logicals only"]
    else:
        header += ["Rust speedup", "Speedup over logicals only"]
    rows = []
    for workload in sorted({point(e) for e in results}):
        entries = [by_key.get((*workload, name)) for name in names]
        if all(entries):
            noise = "perfect" if workload[0] == "code_capacity" else "faulty"
            times = [per_shot(entry) for entry in entries]
            medians = [microseconds(statistics.median(values)) for values in times]
            gains = [speedup(times[0], times[2]), speedup(times[1], times[-1])]
            rows.append([noise, *workload[1:], *medians, *gains])
    return table(header, rows)


def summarize_report(report: dict, focus: Focus) -> str:
    """The Markdown of summary.md. Each section is a list of paragraphs and tables."""
    results = report["results"]
    at_focus = [e for e in results if point(e) == focus]
    assert len(at_focus) > 0
    workload = f"L = {focus[1]}, p = {focus[2]}, perfect measurement"
    parts = [
        *section_header(report["config"], report["machine"]),
        *section_stages(at_focus, workload),
        "## Rust union-find and PyMatching\n\n"
        "Microseconds per batched shot, medians. Brackets give the range over repeats. Where it "
        "reaches below 1, noise could explain the difference. "
        "Union-find is less accurate: see the logical failures in the last table.",
        compare_with_matching(results),
        *section_native(at_focus, workload),
        *section_memory(at_focus, workload),
        *section_workloads(results),
        "![Decoding time by distance and error rate](scaling.png)",
        "![Throughput by batch size and process count](throughput.png)",
        "![Single-call latency distribution](latency.png)",
    ]
    return "\n\n".join(parts) + "\n"


def section_header(config: dict, host: dict) -> list[str]:
    """Where the numbers come from, and what this machine could not measure."""
    packages = ", ".join(f"{k} {v}" for k, v in host["packages"].items() if v)
    missing = sorted(host["counters_unavailable"])
    return [
        "# Decoder benchmark results",
        "Generated by `benchmarks/report.py` from `results.json`. "
        "[benchmarks/README.md](../../README.md) defines every column.",
        f"Commit `{host['git_commit']}`{' with uncommitted changes' if host['git_dirty'] else ''}, "
        f"seed {config['defaults']['seed']}. {host['cpu']}, {host['logical_cpus']} logical CPUs on "
        f"{host['physical_cores']} reported cores, {host['hypervisor'] or 'no'} hypervisor, "
        f"kernel {host['kernel']}. Python {host['python']}, {host['rustc']}, {packages}.",
        "This machine cannot count: " + (", ".join(missing).replace("_", " ") or "nothing") + ".",
    ]


def section_stages(at_focus: list[dict], workload: str) -> list[str]:
    """What each stage of a decode costs."""
    return [
        f"## Stages at {workload}\n\nMicroseconds, medians. The first three columns happen once "
        "per process or decoder; the rest are per shot.",
        table(
            [
                "Decoder",
                "Import",
                "Construct",
                "First decode",
                "Simulate",
                "Decode",
                "Batch overhead",
                "Extra in a batch call of one",
                "Extra in a single call",
            ],
            [
                [
                    e["decoder"],
                    microseconds(statistics.median(i["ns"] for i in e["timing"]["imports"])),
                    microseconds(statistics.median(e["timing"]["construction_ns"])),
                    microseconds(statistics.median(e["timing"]["first_decode_ns"])),
                    microseconds(sum(e["timing"]["simulation_ns_per_shot"].values())),
                    microseconds(e["stages"]["decoding_ns"]),
                    microseconds(e["stages"]["batch_per_shot_overhead_ns"]),
                    microseconds(e["stages"]["batch_call_overhead_ns"]),
                    microseconds(e["stages"]["single_call_overhead_ns"]),
                ]
                for e in at_focus
            ],
        ),
    ]


def section_native(at_focus: list[dict], workload: str) -> list[str]:
    """The same calls from Rust and from Python."""
    return [
        f"## Rust with and without Python at {workload}\n\nMicroseconds. The native driver makes "
        "the same calls on the same syndromes from Rust. Python cost is the difference.",
        table(
            [
                "Decoder",
                "Native batch, per shot",
                "Python batch, per shot",
                "Native single call, P50",
                "Python single call, P50",
                "Python cost per single call",
                "Shots equal to the reference",
            ],
            [
                [
                    e["decoder"],
                    microseconds(statistics.median(native["batch_ns_per_shot"])),
                    microseconds(statistics.median(per_shot(e))),
                    microseconds(native["call_ns_p50"]),
                    microseconds(e["timing"]["latency_ns"]["p50"]),
                    microseconds(e["timing"]["latency_ns"]["p50"] - native["call_ns_p50"]),
                    "{shots} of {shots}".format(**e["timing"]["agreement"]),
                ]
                for e in at_focus
                if "native" in e["timing"]
                for native in [e["timing"]["native"]]
            ],
        ),
    ]


def section_memory(at_focus: list[dict], workload: str) -> list[str]:
    """Memory, allocations and CPU use."""
    return [
        f"## Memory, allocations and CPU at {workload}",
        table(
            [
                "Decoder",
                "Library MiB",
                "Decoder MiB",
                "Peak MiB",
                "Workspace KiB",
                "Allocations per single call",
                "Allocations per batched shot",
                "CPU use",
            ],
            [
                [
                    e["decoder"],
                    f"{statistics.median(i['rss_kib'] for i in e['timing']['imports']) / 1024:.1f}",
                    f"{(rss['after_decode'] - rss['before_build']) / 1024:.1f}",
                    f"{rss['peak'] / 1024:.1f}",
                    f"{e['timing']['workspace_bytes'] / 1024:.1f}"
                    if "workspace_bytes" in e["timing"]
                    else "n/a",
                    f"{e['allocations']['single_calls_per_decode']:.1f}",
                    f"{max(0, e['allocations']['batch_calls_per_extra_shot']):.1f}",
                    f"{e['timing']['cpu_utilization']:.0%}",
                ]
                for e in at_focus
                for rss in [e["timing"]["rss_kib"]]
            ],
        ),
    ]


def section_workloads(results: list[dict]) -> list[str]:
    """One row per decoder and workload."""
    return [
        "## Every workload\n\nPerfect workloads measure without errors and decode both sectors. "
        "Faulty ones decode the Z-error sector over L noisy rounds and a perfect one. Latency is "
        "per single call, in microseconds. A percentile is n/a when too few shots lie beyond it. "
        "Shared shots are the ones every decoder finished, so compare failures there.",
        table(
            [
                "Noise",
                "L",
                "p",
                "Decoder",
                "Shots",
                "Batched shots/s",
                "Syndrome Mbit/s",
                "Mean",
                "P50",
                "P95",
                "P99",
                "P99.9",
                "Logical failures",
                "On shared shots",
                "Wrong syndromes",
            ],
            [
                [
                    "perfect" if e["noise"] == "code_capacity" else "faulty",
                    e["distance"],
                    e["probability"],
                    e["decoder"],
                    f"{e['timing']['shots']:,}",
                    f"{e['stages']['shots_per_second']:,.0f}",
                    f"{e['stages']['syndrome_bits_per_second'] / 1e6:,.1f}",
                    *(
                        microseconds(e["timing"]["latency_ns"][key])
                        for key in ("mean", "p50", "p95", "p99", "p99.9")
                    ),
                    e["timing"]["outcomes"]["logical_failures"],
                    "{shared_logical_failures} of {shared_shots}".format(**e["timing"]["outcomes"]),
                    "n/a"
                    if e["timing"]["outcomes"]["syndrome_mismatches"] is None
                    else e["timing"]["outcomes"]["syndrome_mismatches"],
                ]
                for e in sorted(results, key=point)
                if e["timing"]["outcomes"]
            ],
        ),
    ]


if __name__ == "__main__":
    main()
