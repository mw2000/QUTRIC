"""Turn the results into results/summary.md and two figures.

    uv run experiments/qutrit/authors/report.py

Every comparison is paired: both decoders saw the same errors. The ratio of failure rates has a 95%
interval from the shots that only one of the two failed.
"""

import json
import math
from pathlib import Path

import matplotlib.pyplot as plt

from qutric.experiments import load_results, total_mismatches
from qutric.thresholds import clopper_pearson

RESULTS = Path(__file__).parent / "results"
OURS = "rust_weighted"
CONFIGS = [
    "perfect-small",
    "perfect-crossover-low",
    "perfect-crossover",
    "perfect",
    "perfect-slow",
    "perfect-exact",
    "perfect-exact-small",
    "perfect-low",
    "noisy-small",
    "noisy",
    "noisy-large",
]
# Label, language, color and marker.
DECODERS = {
    "rust_weighted": ("QUTRIC union-find", "Rust", "#ff7f0e", "D"),
    "reference_weighted": ("QUTRIC union-find, readable version", "Python", "#d62728", "v"),
    "clustering": ("Clustering, our code", "Rust", "#1f77b4", "o"),
    "bp_osd": ("BP+OSD, qutrit-depth5-qldpc", "Rust", "#2ca02c", "s"),
    "bp_osd_order_0": ("BP+OSD, the same with order 0", "Rust", "#98df8a", "s"),
    "bridgeman_clustering": ("Clustering, Bridgeman et al.", "Python", "#9467bd", "^"),
    "qtop_renormalization": ("Renormalization, QTop", "Python 2", "#e377c2", "P"),
    "qldpc_union_find": ("Union-find, qLDPC", "Python", "#8c564b", "h"),
    "ttc_greedy": ("Greedy fusion, ttc-simulator", "TypeScript", "#17becf", "X"),
    "qldpc_integer_program": ("Integer program, qLDPC", "Python, HiGHS", "#7f7f7f", "*"),
    "spencer_integer_program": ("Integer program, Spencer et al.", "Python, CBC", "#bcbd22", "*"),
}


def main() -> None:
    rows = {name: load_results(RESULTS / f"{name}.csv") for name in CONFIGS}
    timing = json.loads((RESULTS / "timing.json").read_text())
    checked = sum(row["shots"] for table in rows.values() for row in table)
    wrong = sum(total_mismatches(table) for table in rows.values())
    parts = [
        "# Results",
        "Written by `report.py`. Do not edit.",
        f"{wrong} of {checked:,} corrections left a syndrome.",
        "## Logical failures",
        "Rates are percentages with 95% Clopper-Pearson intervals. The ratio divides a decoder's "
        "failure rate by that of QUTRIC's union-find on the same errors, so above 1 favors "
        "QUTRIC. **Bold** ratios have a 95% interval that excludes 1.",
    ]
    for name, table in rows.items():
        parts += [f"### {name}", failure_table(table)]
    parts += ["## Decoding time", timing_text(timing), timing_table(timing["results"])]
    (RESULTS / "summary.md").write_text("\n\n".join(parts) + "\n")
    draw_failures(rows)
    draw_tradeoff(rows, timing["results"])


def failure_table(table: list[dict]) -> str:
    lines = ["| L | p | Decoder | Failures | Shots | Rate (%) | Ratio to QUTRIC |"]
    lines.append("| --- | --- | --- | --- | --- | --- | --- |")
    ours = {(row["distance"], row["p"]): row for row in table if row["decoder"] == OURS}
    for row in table:
        reference = ours[row["distance"], row["p"]]
        assert row["errors_sha256"] == reference["errors_sha256"]
        low, high = (100 * float(end) for end in clopper_pearson(row["failures"], row["shots"]))
        rate = f"{100 * row['failures'] / row['shots']:.3g} [{low:.3g}, {high:.3g}]"
        ratio = "" if row is reference else ratio_text(row, reference)
        cells = [row["distance"], row["p"], DECODERS[row["decoder"]][0], f"{row['failures']:,}"]
        cells += [f"{row['shots']:,}", rate, ratio]
        lines.append("| " + " | ".join(map(str, cells)) + " |")
    return "\n".join(lines)


def ratio_text(row: dict, reference: dict) -> str:
    if min(row["failures"], reference["failures"]) == 0:
        return "too few failures"
    ratio, low, high = paired_ratio(row, reference)
    text = f"{ratio:.2f} [{low:.2f}, {high:.2f}]"
    return f"**{text}**" if low > 1 or high < 1 else text


def paired_ratio(row: dict, reference: dict) -> tuple[float, float, float]:
    """The ratio of two failure rates on the same shots, with a 95% interval on a log scale."""
    ours, theirs = reference["failures"], row["failures"]
    discordant = row["only_this_failed"] + row["only_first_failed"]
    assert theirs - ours == row["only_this_failed"] - row["only_first_failed"]
    spread = math.exp(1.96 * math.sqrt(discordant / (ours * theirs)))
    return theirs / ours, theirs / ours / spread, theirs / ours * spread


def timing_text(timing: dict) -> str:
    machine = timing["machine"]
    return (
        f"Microseconds per shot on one core of a {machine['cpu']}, for decoding alone: the median "
        "of five repeats, with their range. QUTRIC's row for the same workload sets the ratio."
    )


def timing_table(results: list[dict]) -> str:
    lines = ["| Noise | L | p | Decoder | Language | µs per shot | Time against QUTRIC in Rust |"]
    lines.append("| --- | --- | --- | --- | --- | --- | --- |")
    ours = {workload(row): row["microseconds"] for row in results if row["decoder"] == OURS}
    for row in results:
        label, language = DECODERS[row["decoder"]][:2]
        low, high = row["microseconds_range"]
        time = f"{row['microseconds']:,.3g} [{low:,.3g}, {high:,.3g}]"
        noise = "perfect" if row["noise"] == "code_capacity" else "noisy"
        ratio = f"{row['microseconds'] / ours[workload(row)]:,.3g}"
        cells = [noise, row["distance"], row["p"], label, language, time, ratio]
        lines.append("| " + " | ".join(map(str, cells)) + " |")
    return "\n".join(lines)


def workload(row: dict) -> tuple[str, int, float]:
    return row["noise"], row["distance"], row["p"]


def draw_failures(rows: dict[str, list[dict]]) -> None:
    """Failure rate against distance, at one rate well below threshold and one close to it."""
    figure, axes = plt.subplots(1, 3, figsize=(12.5, 4.4), layout="constrained")
    perfect = ["perfect-small", "perfect-crossover", "perfect", "perfect-slow"]
    panels = [
        (perfect, 0.07, "Perfect measurement, p = 7%"),
        (perfect, 0.11, "Perfect measurement, p = 11%"),
        (["noisy-small", "noisy", "noisy-large"], 0.02, "L noisy rounds, p = 2%"),
    ]
    for axis, (names, p, title) in zip(axes, panels, strict=True):
        chosen = [row for name in names for row in rows[name] if row["p"] == p]
        for name, (label, _, color, marker) in DECODERS.items():
            # Some decoders are in several files. Keep the point with the most shots.
            points = {}
            for row in sorted(chosen, key=lambda row: row["shots"]):
                if row["decoder"] == name and row["failures"] > 0:
                    points[row["distance"]] = row
            if not points:
                continue
            distances = sorted(points)
            rates = [points[d]["failures"] / points[d]["shots"] for d in distances]
            ends = [clopper_pearson(points[d]["failures"], points[d]["shots"]) for d in distances]
            below = [rate - low for rate, (low, _) in zip(rates, ends, strict=True)]
            above = [high - rate for rate, (_, high) in zip(rates, ends, strict=True)]
            style = {"color": color, "marker": marker, "markersize": 5, "linewidth": 1.2}
            axis.errorbar(distances, rates, [below, above], label=label, capsize=2, **style)
        axis.set(title=title, xlabel="code distance L", yscale="log")
        axis.grid(alpha=0.3)
    axes[0].set_ylabel("logical failure rate")
    handles, labels = axes[0].get_legend_handles_labels()
    figure.legend(handles, labels, loc="outside lower center", ncols=4, frameon=False, fontsize=9)
    figure.savefig(RESULTS / "failures.png", dpi=160)
    plt.close(figure)


def draw_tradeoff(rows: dict[str, list[dict]], timing: list[dict]) -> None:
    """Failure rate against decoding time at L = 9 and p = 11%, where every decoder was run."""
    chosen = {}
    for name in ["perfect-exact", "perfect-slow", "perfect"]:  # The most shots last.
        for row in rows[name]:
            if (row["distance"], row["p"]) == (9, 0.11):
                chosen[row["decoder"]] = row
    times = {
        row["decoder"]: row["microseconds"]
        for row in timing
        if workload(row) == ("code_capacity", 9, 0.11)
    }
    figure, axis = plt.subplots(figsize=(9.5, 4.2), layout="constrained")
    for name, (label, language, color, marker) in DECODERS.items():
        if name in times and name in chosen:
            rate = 100 * chosen[name]["failures"] / chosen[name]["shots"]
            style = {"color": color, "marker": marker, "markersize": 10, "linestyle": "none"}
            axis.plot(times[name], rate, label=f"{label} ({language})", **style)
    best = chosen["qldpc_integer_program"]
    rate = 100 * best["failures"] / best["shots"]
    axis.axhline(rate, color="#7f7f7f", linestyle="--", linewidth=1, label="Minimum weight")
    axis.set(xscale="log", ylim=(0, None), title="Perfect measurement, L = 9, p = 11%")
    axis.set(xlabel="µs per shot, one core", ylabel="logical failure rate (%)", xlim=(1, 1e5))
    axis.grid(alpha=0.3)
    figure.legend(loc="outside right center", frameon=False, fontsize=8)
    figure.savefig(RESULTS / "tradeoff.png", dpi=160)
    plt.close(figure)


if __name__ == "__main__":
    main()
