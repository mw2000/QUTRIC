"""Compare stored results with the data points plotted in arXiv:1709.06218, point by point.

    uv run python experiments/compare_published.py

A threshold compares one number per curve set. This compares every logical failure rate at the
same (L, p), so it also shows differences that move all sizes together. Published points carry the
sampling error of 10,000 failures each, the minimum the paper states.

The published points also go through our threshold fit. The paper does not describe its own
estimate, so this separates a difference in the data from a difference in the analysis.
"""

import csv
import json
from collections import defaultdict
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
from scipy.stats import chi2

from qutric.experiments import load_results
from qutric.thresholds import Points, estimate_threshold

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.colors import Colormap

ROOT = Path(__file__).parent
PUBLISHED_FAILURES = 10_000
COMPARISONS = [  # (results, published lattice)
    ("uf-2d", "2d"),
    ("uf-3d", "2+1d"),
    ("uf-3d-periodic", "2+1d"),
    ("uniform-2d", "2d"),
    ("uniform-3d", "2+1d"),
    ("uniform-3d-periodic", "2+1d"),
    ("edges-2d", "2d"),
    ("edges-3d", "2+1d"),
    ("edges-3d-periodic", "2+1d"),
]
# Both ways to count a cluster's size are readings of the paper's weighted growth.
PUBLISHED_GROWTH = {"weighted": "weighted", "weighted_edges": "weighted", "uniform": "uniform"}


def main() -> None:
    summary = {
        "published 2d weighted, our fit": fit_published("2d", "weighted", (0.092, 0.105)),
        "published 2+1d weighted, our fit": fit_published("2+1d", "weighted", (0.024, 0.028)),
        "published 2d uniform, our fit": fit_published("2d", "uniform", (0.088, 0.098)),
        "published 2+1d uniform, our fit": fit_published("2+1d", "uniform", (0.022, 0.026)),
    }
    for name, lattice in COMPARISONS:
        rows = load_results(ROOT / f"results/{name}.csv")
        for growth, published_growth in PUBLISHED_GROWTH.items():
            decoder_rows = [row for row in rows if row["decoder"] == f"rust_{growth}"]
            published = published_rates(lattice, published_growth)
            comparison = compare_rates(f"{name} {growth}", decoder_rows, published)
            if comparison is not None:
                summary[f"{name} {growth}"] = comparison
    (ROOT / "results/published-comparison.json").write_text(json.dumps(summary, indent=2) + "\n")
    draw_overlay()


def compare_rates(
    label: str, rows: list[dict], published: dict[tuple[int, float], float]
) -> dict | None:
    """Our rates over the published ones at every shared (L, p), or None if they share none."""
    ratios, z_by_size = [], defaultdict(list)
    for row in rows:
        theirs = published.get((row["distance"], round(row["p"], 6)))
        if theirs is None:
            continue
        assert 0 < theirs < 1
        ours = row["failures"] / row["shots"]
        variance = ours * (1 - ours) / row["shots"]
        variance += theirs**2 * (1 - theirs) / PUBLISHED_FAILURES
        ratios.append(ours / theirs)
        z_by_size[row["distance"]].append(((ours - theirs) / variance**0.5, ours / theirs))
    if not ratios:
        return None
    chi_squared = sum(z**2 for values in z_by_size.values() for z, _ in values)
    by_size = {
        size: float(np.mean([ratio for _, ratio in values])) for size, values in z_by_size.items()
    }
    print(
        f"{label}: {len(ratios)} points, ours/published = {np.mean(ratios):.3f}, "
        f"chi2 = {chi_squared:.0f}; by size "
        + ", ".join(f"L={size}: {ratio:.3f}" for size, ratio in by_size.items())
    )
    return {
        "points": len(ratios),
        "mean_ratio_to_published": float(np.mean(ratios)),
        "mean_ratio_by_size": by_size,
        "chi_squared": chi_squared,
        "p_value": float(chi2.sf(chi_squared, len(ratios))),
    }


def published_rates(lattice: str, growth: str) -> dict[tuple[int, float], float]:
    with (ROOT.parent / "papers/1709.06218-thresholds.csv").open(newline="") as file:
        return {
            (int(row["L"]), round(float(row["p_z_percent"]) / 100, 6)): float(
                row["logical_error_percent"]
            )
            / 100
            for row in csv.DictReader(file)
            if row["lattice"] == lattice and row["growth"] == growth
        }


def fit_published(lattice: str, growth: str, window: tuple[float, float]) -> dict:
    """Our threshold fit applied to the paper's points with `window` as the range of p."""
    items = [
        (size, p, rate)
        for (size, p), rate in published_rates(lattice, growth).items()
        if window[0] <= p <= window[1]
    ]
    distance, p, rate = map(np.array, zip(*items, strict=True))
    shots = np.round(PUBLISHED_FAILURES / rate)
    points = Points(distance.astype(float), p, shots, np.round(rate * shots))
    estimate = estimate_threshold(points)
    fit = estimate.main.fit
    print(
        f"published {lattice} {growth}, our fit: {fit.p_th:.3%} "
        f"[{estimate.range[0]:.3%}, {estimate.range[1]:.3%}], "
        f"chi2/dof = {fit.chi_squared:.0f}/{fit.degrees_of_freedom}"
    )
    return {"p_th": fit.p_th, "full_range": estimate.range, "fit_p_value": fit.p_value}


def draw_overlay() -> None:
    """Our weighted-growth rates (filled, lines) over the paper's Fig. 6 points (open)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    panels = [
        ("uf-2d", "2d", "Perfect measurement"),
        ("uf-3d-periodic", "2+1d", "L noisy rounds, periodic time"),
    ]
    style = {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "svg.hashsalt": "qutric",
        "svg.fonttype": "none",
    }
    with plt.rc_context(style):
        figure, axes = plt.subplots(1, 2, figsize=(8.4, 3.6), layout="constrained")
        for axis, (name, lattice, title) in zip(axes, panels, strict=True):
            points = Points.from_rows(load_results(ROOT / f"results/{name}.csv"), "rust_weighted")
            _draw_sizes(axis, points, published_rates(lattice, "weighted"), plt.get_cmap("viridis"))
            axis.set_title(title, fontsize=9)
            axis.set_xlabel("Physical Z error rate p (%)")
            axis.legend(frameon=False)
        axes[0].set_ylabel("Logical failure rate, either qubit (%)")
        figure.suptitle(
            "Weighted growth: QUTRIC (filled) and Delfosse and Nickerson Fig. 6 (open)", fontsize=10
        )
        stem = ROOT / "figures/published-comparison"
        stem.parent.mkdir(exist_ok=True)
        figure.savefig(stem.with_suffix(".svg"), metadata={"Date": None})
        figure.savefig(stem.with_suffix(".png"), dpi=200)


def _draw_sizes(
    axis: "Axes",
    points: Points,
    published: dict[tuple[int, float], float],
    colormap: "Colormap",
) -> None:
    sizes = np.unique(points.distance)
    colors = colormap(np.linspace(0, 0.85, len(sizes)))
    for size, color, marker in zip(sizes, colors, "osD^", strict=True):
        one = points.select(points.distance == size)
        axis.plot(
            100 * one.p,
            100 * one.failures / one.shots,
            f"{marker}-",
            color=color,
            markersize=3.5,
            linewidth=1,
            label=f"L = {size:.0f}",
        )
        theirs = [published[int(size), round(p, 6)] for p in one.p]
        axis.plot(
            100 * one.p,
            100 * np.array(theirs),
            marker,
            color=color,
            markersize=5,
            mfc="none",
        )


if __name__ == "__main__":
    main()
