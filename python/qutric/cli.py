"""`qutric run` samples an experiment; `qutric analyze` fits and plots stored results."""

import argparse
import json
import os
from dataclasses import asdict
from itertools import pairwise
from pathlib import Path

import numpy as np

from qutric.experiments import Experiment, load_results, run, total_mismatches
from qutric.thresholds import (
    Estimate,
    Points,
    clopper_pearson,
    crossing_interval,
    estimate_threshold,
)

NOISE_LABELS = {
    "code_capacity": "perfect measurement",
    "phenomenological": "L noisy rounds, one perfect round, q = p",
}


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="qutric", description="Toric-code decoding experiments")
    commands = parser.add_subparsers(dest="command", required=True)
    run_parser = commands.add_parser("run", help="sample an experiment and store raw counts")
    run_parser.add_argument("config", type=Path, help="TOML file from experiments/configs")
    run_parser.add_argument("--output-dir", type=Path, default=Path("experiments/results"))
    run_parser.add_argument("--workers", type=int, default=os.cpu_count())
    analyze_parser = commands.add_parser("analyze", help="fit thresholds and draw the figure")
    analyze_parser.add_argument("results", type=Path, nargs="+", help="CSV files written by run")
    analyze_parser.add_argument("--figures-dir", type=Path, default=Path("experiments/figures"))
    arguments = parser.parse_args(argv)
    if arguments.command == "run":
        experiment = Experiment.load(arguments.config)
        report = lambda line: print(line, flush=True)  # noqa: E731
        path = run(experiment, arguments.output_dir, arguments.workers, report)
        print(path)
    else:
        for path in arguments.results:
            _analyze(path, arguments.figures_dir)


def _analyze(path: Path, figures_dir: Path) -> None:
    rows = load_results(path)
    experiment = json.loads(path.with_suffix(".json").read_text())["experiment"]
    expected = (
        len(experiment["distances"])
        * len(experiment["probabilities"])
        * len(experiment["decoders"])
    )
    if len(rows) != expected:
        raise SystemExit(f"{path} has {len(rows)} of {expected} rows; finish the run first")
    if total_mismatches(rows):
        raise SystemExit(f"{path} contains corrections that leave a syndrome: a decoder bug")
    summary = {}
    estimates = {}
    for decoder in experiment["decoders"]:
        points = Points.from_rows(rows, decoder)
        estimate = estimates[decoder] = estimate_threshold(points)
        crossings = {
            f"{small}-{large}": crossing_interval(points, small, large)
            for small, large in pairwise(sorted(experiment["distances"]))
        }
        summary[decoder] = {
            "p_th": estimate.fit.p_th,
            "statistical_95": estimate.interval,
            "analysis_range": estimate.systematic,
            "nu": estimate.fit.nu,
            "chi_squared": estimate.fit.chi_squared,
            "degrees_of_freedom": estimate.fit.degrees_of_freedom,
            "fit_p_value": estimate.fit.p_value,
            "alternatives": {label: asdict(fit) for label, fit in estimate.alternatives},
            "crossings_95": crossings,
            "min_failures_per_point": int(points.failures.min()),
        }
        low, high = estimate.interval
        print(
            f"{experiment['name']} {decoder}: p_th = {estimate.fit.p_th:.3%} "
            f"[{low:.3%}, {high:.3%}] statistical 95%, "
            f"{estimate.systematic[0]:.3%} to {estimate.systematic[1]:.3%} over fits, "
            f"chi2/dof = {estimate.fit.chi_squared:.1f}/{estimate.fit.degrees_of_freedom}"
        )
        for sizes, found in crossings.items():
            text = "not resolved" if found is None else "{:.3%} [{:.3%}, {:.3%}]".format(*found)
            print(f"  L = {sizes} cross at {text}")
    path.with_suffix(".thresholds.json").write_text(json.dumps(summary, indent=2) + "\n")
    _plot(experiment, rows, estimates, figures_dir)


def _plot(
    experiment: dict, rows: list[dict], estimates: dict[str, Estimate], figures_dir: Path
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # A fixed salt and no date make the SVG identical on every run.
    style = {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "svg.hashsalt": "qutric",
        "svg.fonttype": "none",
    }
    with plt.rc_context(style):
        figure, axes = plt.subplots(
            1,
            len(estimates),
            figsize=(4.2 * len(estimates), 3.4),
            sharey=True,
            squeeze=False,
            layout="constrained",
        )
        for axis, (decoder, estimate) in zip(axes[0], estimates.items(), strict=True):
            points = Points.from_rows(rows, decoder)
            colors = plt.get_cmap("viridis")(np.linspace(0, 0.85, len(experiment["distances"])))
            smooth = np.linspace(points.p.min(), points.p.max(), 200)
            for distance, color, marker in zip(
                experiment["distances"], colors, "osD^vPX*"[: len(colors)], strict=True
            ):
                one = points.select(points.distance == distance)
                rate = one.failures / one.shots
                low, high = clopper_pearson(one.failures, one.shots)
                axis.errorbar(
                    100 * one.p,
                    rate,
                    yerr=[rate - low, high - rate],
                    fmt=marker,
                    color=color,
                    markersize=3.5,
                    capsize=2,
                    linewidth=1,
                    label=f"L = {distance}",
                )
                axis.plot(
                    100 * smooth,
                    estimate.fit.predict(np.full_like(smooth, distance), smooth),
                    color=color,
                    linewidth=1,
                )
            low, high = estimate.interval
            axis.axvspan(100 * low, 100 * high, color="0.8", linewidth=0)
            axis.set_title(
                f"{decoder}\n$p_{{th}}$ = {estimate.fit.p_th:.2%} [{low:.2%}, {high:.2%}]",
                fontsize=9,
            )
            axis.set_xlabel("Physical Z error rate p (%)")
        axes[0][0].set_ylabel("Logical failure rate (either qubit)")
        axes[0][0].legend(frameon=False)
        figure.suptitle(f"Toric code, {NOISE_LABELS[experiment['noise']]}", fontsize=10)
        figures_dir.mkdir(parents=True, exist_ok=True)
        stem = figures_dir / experiment["name"]
        figure.savefig(stem.with_suffix(".svg"), metadata={"Date": None})
        figure.savefig(stem.with_suffix(".png"), dpi=200)
        plt.close(figure)
