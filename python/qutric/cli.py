"""`qutric run` samples an experiment; `qutric analyze` fits and plots stored results."""

import argparse
import functools
import json
import os
import tomllib
from dataclasses import asdict
from itertools import pairwise
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from qutric.experiments import Experiment, load_results, run, total_mismatches
from qutric.qutrit.baselines import native_module
from qutric.qutrit.experiments import QutritExperiment, run_chunk
from qutric.thresholds import (
    Estimate,
    Points,
    clopper_pearson,
    crossing_interval,
    estimate_threshold,
)

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.colors import Colormap

NOISE_LABELS = {
    "code_capacity": "perfect measurement",
    "phenomenological": "L noisy rounds, one perfect round, q = p",
    "phenomenological_periodic": "L noisy rounds, periodic time, q = p",
}
MARKERS = "osD^vPX*"
"""One per lattice size."""


def main(argv: list[str] | None = None) -> None:
    arguments = _parse(argv)
    if arguments.command == "run":
        report = functools.partial(print, flush=True)
        # Only the configurations of qudit experiments name a dimension.
        if "dimension" in tomllib.loads(arguments.config.read_text()):
            native_module()  # Build once, before the workers start.
            experiment, chunk_runner = QutritExperiment.load(arguments.config), run_chunk
        else:
            experiment, chunk_runner = Experiment.load(arguments.config), None
        path = run(experiment, arguments.output_dir, arguments.workers, report, chunk_runner)
        print(path)
    else:
        assert arguments.command == "analyze"
        for path in arguments.results:
            _analyze(path, arguments.figures_dir)


def _parse(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(prog="qutric", description="Toric-code decoding experiments")
    commands = parser.add_subparsers(dest="command", required=True)
    run_parser = commands.add_parser("run", help="sample an experiment and store raw counts")
    run_parser.add_argument("config", type=Path, help="TOML file from experiments/configs")
    run_parser.add_argument("--output-dir", type=Path, default=Path("experiments/results"))
    run_parser.add_argument("--workers", type=int, default=os.cpu_count())
    analyze_parser = commands.add_parser("analyze", help="fit thresholds and draw the figure")
    analyze_parser.add_argument("results", type=Path, nargs="+", help="CSV files written by run")
    analyze_parser.add_argument("--figures-dir", type=Path, default=Path("experiments/figures"))
    return parser.parse_args(argv)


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
        estimates[decoder] = estimate_threshold(points)
        summary[decoder] = _summarize(points, estimates[decoder])
        _print_summary(f"{experiment['name']} {decoder}", summary[decoder], estimates[decoder])
    path.with_suffix(".thresholds.json").write_text(json.dumps(summary, indent=2) + "\n")
    _plot(experiment, rows, estimates, figures_dir)


def _summarize(points: Points, estimate: Estimate) -> dict:
    crossings = {
        f"{small:.0f}-{large:.0f}": crossing_interval(points, small, large)
        for small, large in pairwise(np.unique(points.distance))
    }
    if not _is_resolved(points, estimate):
        # Fitting a crossing that was not sampled is extrapolation, however tight it looks.
        return {"p_th": None, "crossings_95": crossings}
    return {
        "p_th": estimate.main.fit.p_th,
        "statistical_95": estimate.main.interval,
        "full_range": estimate.range,
        "fit_p_value": estimate.main.fit.p_value,
        "variants": [asdict(variant) for variant in estimate.variants],
        "crossings_95": crossings,
        "min_failures_per_point": int(points.failures.min()),
    }


def _print_summary(name: str, summary: dict, estimate: Estimate) -> None:
    if summary["p_th"] is None:
        print(f"{name}: the curves do not cross in the sampled range")
        return
    fit, interval, full = estimate.main.fit, estimate.main.interval, estimate.range
    print(
        f"{name}: p_th = {fit.p_th:.3%} "
        f"[{interval[0]:.3%}, {interval[1]:.3%}] statistical 95%, "
        f"[{full[0]:.3%}, {full[1]:.3%}] with analysis choices, "
        f"chi2/dof = {fit.chi_squared:.1f}/{fit.degrees_of_freedom} (p = {fit.p_value:.2g})"
    )
    for sizes, found in summary["crossings_95"].items():
        text = "not resolved" if found is None else "{:.3%} [{:.3%}, {:.3%}]".format(*found)
        print(f"  L = {sizes} cross at {text}")


def _is_resolved(points: Points, estimate: Estimate) -> bool:
    low, high = estimate.range
    return points.p.min() <= low and high <= points.p.max()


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
            _plot_curves(axis, points, estimate, plt.get_cmap("viridis"))
            title = "no crossing in the sampled range"
            if _is_resolved(points, estimate):
                low, high = estimate.range
                axis.axvspan(100 * low, 100 * high, color="0.8", linewidth=0)
                title = f"$p_{{th}}$ = {estimate.main.fit.p_th:.2%} [{low:.2%}, {high:.2%}]"
            axis.set_title(f"{decoder}\n{title}", fontsize=9)
            axis.set_xlabel("Physical Z error rate p (%)")
        axes[0][0].legend(frameon=False)
        code, unit = "Toric code", "qubit"
        if experiment.get("dimension", 2) != 2:
            code, unit = f"Toric code of dimension {experiment['dimension']}", "qudit"
        axes[0][0].set_ylabel(f"Logical failure rate (either {unit})")
        figure.suptitle(f"{code}, {NOISE_LABELS[experiment['noise']]}", fontsize=10)
        figures_dir.mkdir(parents=True, exist_ok=True)
        stem = figures_dir / experiment["name"]
        figure.savefig(stem.with_suffix(".svg"), metadata={"Date": None})
        figure.savefig(stem.with_suffix(".png"), dpi=200)
        plt.close(figure)


def _plot_curves(axis: "Axes", points: Points, estimate: Estimate, colormap: "Colormap") -> None:
    """Measured rates with their 95% intervals, and the main fit through them."""
    distances = np.unique(points.distance)
    assert len(distances) <= len(MARKERS), "every size needs its own marker"
    colors = colormap(np.linspace(0, 0.85, len(distances)))
    smooth = np.linspace(points.p.min(), points.p.max(), 200)
    for distance, color, marker in zip(distances, colors, MARKERS, strict=False):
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
            label=f"L = {distance:.0f}",
        )
        axis.plot(
            100 * smooth,
            estimate.main.fit.predict(np.full_like(smooth, distance), smooth),
            color=color,
            linewidth=1,
        )
