"""Compare our clustering baseline with the qubit figure of arXiv:1311.4895, point by point.

    uv run python experiments/qutrit/compare_clustering.py

The paper leaves open how the charges of a cluster cancel. Its thresholds hardly tell the possible
rules apart, but its success rates on small lattices do.

`PUBLISHED` was read from the vector graphics of the paper's qubit figure (QubitPlot.pdf in the
arXiv source), as the middle of each error bar. The axis labels 75.5, 85.5 and 95.5 stand on evenly
spaced ticks, so they are taken as 75, 85 and 95. The paper drew 100,000 samples per point.
"""

import csv
from pathlib import Path

import numpy as np
from scipy.stats import chi2

RESULTS = Path(__file__).parent / "results" / "check-clustering-d2.csv"
PROBABILITIES = (0.082, 0.083, 0.084, 0.085, 0.086)
PUBLISHED_SHOTS = 100_000
PUBLISHED = {  # Success probability in percent at each of PROBABILITIES, by distance.
    16: (83.56, 82.36, 81.29, 80.11, 79.13),
    32: (86.33, 85.10, 83.88, 82.28, 80.89),
    64: (88.26, 86.46, 84.57, 82.13, 80.15),
    128: (90.20, 87.62, 84.74, 81.83, 78.33),
}


def main() -> None:
    with RESULTS.open() as file:
        rows = list(csv.DictReader(file))
    for decoder in ("clustering", "clustering_neighbors"):
        print(f"{decoder}, our success minus the published one in points:")
        total = 0.0
        for distance, published in PUBLISHED.items():
            differences, errors = compare(rows, decoder, distance, np.array(published) / 100)
            total += float(np.sum((differences / errors) ** 2))
            print(f"  L = {distance:3}: " + " ".join(f"{100 * x:+.2f}" for x in differences))
        count = len(PUBLISHED) * len(PROBABILITIES)
        print(f"  chi2 {total:.1f} on {count} points, p = {chi2.sf(total, count):.2g}")


def compare(
    rows: list[dict], decoder: str, distance: int, published: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """The differences in success rate at each error rate, and their standard errors."""
    found = {
        float(row["p"]): (int(row["shots"]), int(row["failures"]))
        for row in rows
        if row["decoder"] == decoder and int(row["distance"]) == distance
    }
    shots, failures = np.array([found[p] for p in PROBABILITIES], dtype=float).T
    success = 1 - failures / shots
    variance = published * (1 - published) * (1 / shots + 1 / PUBLISHED_SHOTS)
    return success - published, np.sqrt(variance)


if __name__ == "__main__":
    main()
