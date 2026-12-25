"""Where neighbouring sizes cross near the noisy threshold, and how stable the fits are there.

    uv run python experiments/qutrit/crossings.py

Joins threshold-3d (L = 8 to 20) with threshold-3d-large (L = 24 to 40) and keeps only error rates
near the crossing, because the scaling form fits the whole range badly. Also crosses the sizes of
runs that are too few or too small for a trustworthy fit. Writes results/crossings.json.
"""

import json
from collections.abc import Iterator
from itertools import pairwise
from pathlib import Path

import numpy as np

from qutric.experiments import load_results
from qutric.thresholds import Points, crossing_interval, estimate_threshold

RESULTS = Path(__file__).parent / "results"
JOIN_DISTANCE = 24  # Both files hold it, on overlapping errors, so only the larger run counts.
CENTRES = {"rust_weighted": 0.032, "rust_uniform": 0.0305}  # Near the crossings of large sizes.
HALF_WIDTHS = (0.0010, 0.0015, 0.0020)
SMALLEST = (12, 16, 20)
PAIRS_ONLY = {
    "check-clustering-d3-large": ("clustering", "clustering_neighbors"),
    "matching-2d": ("rust_weighted", "matching_clustering"),
    "matching-3d": ("rust_weighted", "matching_clustering"),
}


def main() -> None:
    small = load_results(RESULTS / "threshold-3d.csv")
    large = load_results(RESULTS / "threshold-3d-large.csv")
    rows = [row for row in small if row["distance"] < JOIN_DISTANCE] + large
    report = {}
    for decoder, centre in CENTRES.items():
        points = Points.from_rows(rows, decoder)
        near = points.select(np.abs(points.p - centre) < 0.0020 + 1e-9)
        report[decoder] = {"crossings_95": crossings(decoder, near), "fits": []}
        for fit in fits(points, centre):
            report[decoder]["fits"].append(fit)
            print(
                f"{decoder} L >= {fit['smallest_distance']}, p within {fit['half_width']:.2%}: "
                f"{fit['p_th']:.3%} [{fit['full_range'][0]:.3%}, {fit['full_range'][1]:.3%}], "
                f"chi2/dof = {fit['chi_squared']:.0f}/{fit['degrees_of_freedom']}"
            )
    for name, decoders in PAIRS_ONLY.items():
        rows = load_results(RESULTS / f"{name}.csv")
        report[name] = {
            decoder: {
                "crossings_95": crossings(f"{name} {decoder}", Points.from_rows(rows, decoder))
            }
            for decoder in decoders
        }
    (RESULTS / "crossings.json").write_text(json.dumps(report, indent=2) + "\n")


def crossings(decoder: str, points: Points) -> dict:
    """The crossing of each pair of neighbouring sizes, with its 95% interval."""
    found = {}
    for small, large in pairwise(np.unique(points.distance)):
        pair = f"{small:.0f}-{large:.0f}"
        found[pair] = crossing_interval(points, small, large)
        text = "not resolved" if found[pair] is None else "{:.3%} [{:.3%}, {:.3%}]"
        print(f"{decoder} L = {pair}: " + text.format(*(found[pair] or ())))
    return found


def fits(points: Points, centre: float) -> Iterator[dict]:
    """The usual threshold estimate, for each smallest size and range of error rates."""
    for smallest in SMALLEST:
        for half_width in HALF_WIDTHS:
            near = np.abs(points.p - centre) < half_width + 1e-9
            subset = points.select(near & (points.distance >= smallest))
            estimate = estimate_threshold(subset, bootstrap=200)
            yield {
                "smallest_distance": smallest,
                "half_width": half_width,
                "p_th": estimate.main.fit.p_th,
                "full_range": estimate.range,
                "chi_squared": estimate.main.fit.chi_squared,
                "degrees_of_freedom": estimate.main.fit.degrees_of_freedom,
            }


if __name__ == "__main__":
    main()
