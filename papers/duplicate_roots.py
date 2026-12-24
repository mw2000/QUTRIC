# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "scipy"]
# ///
"""Would duplicate roots in the growth list explain the published curves of arXiv:1709.06218?

    uv run --script papers/duplicate_roots.py run      # simulate every point, about 45 minutes
    uv run --script papers/duplicate_roots.py report   # compare the counts with the paper

Step (iv) of the paper's Grow leaves a root in the list once for each cluster that fused into it.
The paper describes the fix, and Algorithm 2 includes it. This asks what happens without the fix.
Needs g++. `run` rewrites papers/duplicate_roots.csv; docs/research.md quotes `report`.
"""

import csv
import math
import sys

import numpy as np
from infer_choices import FIELDS, HERE, simulate_all
from read_thresholds import FAILURES_PER_POINT, FIGURES, scaling_form
from scipy.optimize import curve_fit
from scipy.stats import chi2 as chi2_distribution

SEED = 1_224_000_000
MAX_SHOTS = {"1": 1_000_000, "0": 100_000}  # Inside the plot's axes, and cut off by them.
# growth, boundary, and failures to aim for. The paper has about 10,000 failures per point.
READINGS = [
    ("uniform-duplicates", "-", 30_000),
    ("uniform", "-", 3_000),
    ("rounds-duplicates", "vertices", 30_000),
    ("rounds-duplicates", "edges", 30_000),
    ("rounds", "vertices", 3_000),
    ("rounds", "edges", 3_000),
]


def published() -> list[dict]:
    with (HERE / "1709.06218-thresholds.csv").open() as file:
        return list(csv.DictReader(file))


def rule(growth: str) -> str:
    """The growth rule in the paper that a reading stands for."""
    return "uniform" if growth.startswith("uniform") else "weighted"


def run() -> None:
    jobs = []
    for growth, boundary, failures in READINGS:
        for point in published():
            if point["growth"] != rule(growth):
                continue
            time = "none" if point["lattice"] == "2d" else "periodic"
            shots = round(100 * failures / float(point["logical_error_percent"]))
            shots = min(shots, MAX_SHOTS[point["inside_plotted_range"]])
            size, p = int(point["L"]), float(point["p_z_percent"])
            jobs.append((time, growth, boundary, "-", size, p, SEED + len(jobs), shots))
    simulate_all(jobs, HERE / "duplicate_roots.csv")


def threshold(points: np.ndarray, centre: float, half_width: float, smallest: int) -> str:
    """Fit rows of p, L, rate and sigma with the form and window of read_thresholds.py."""
    near = abs(points[:, 0] - centre) <= half_width + 1e-9
    p, size, rate, sigma = points[near & (points[:, 1] >= smallest)].T
    best, covariance = curve_fit(
        scaling_form, (p, size), rate, p0=[centre, 0.65, 0.2, 0.02, 0],
        sigma=sigma, absolute_sigma=True,
    )  # fmt: skip
    misfit = (((scaling_form((p, size), *best) - rate) / sigma) ** 2).sum()
    return f"{best[0]:.3f} +- {covariance[0, 0] ** 0.5:.3f} ({misfit:.0f}/{len(p) - 5})"


def scatter(points: np.ndarray) -> str:
    """Chi2 of one curve around its own best smooth curve, a cubic in log rate. Needs no model."""
    p, _, rate, sigma = points.T
    if len(p) < 7:
        return "too few points"
    x, weights = p - p.mean(), rate / sigma
    smooth = np.polyval(np.polyfit(x, np.log(rate), 3, w=weights), x)
    return f"{(((np.log(rate) - smooth) * weights) ** 2).sum():.0f}/{len(p) - 4}"


def report() -> None:
    paper = published()
    with (HERE / "duplicate_roots.csv").open() as file:
        rows = list(csv.DictReader(file))
    for _, _, lattice, figure_growth, sizes, _, _, centre, half_width in FIGURES:
        time = "none" if lattice == "2d" else "periodic"
        curve = {
            (int(r["L"]), float(r["p_z_percent"])): r
            for r in paper
            if (r["lattice"], r["growth"]) == (lattice, figure_growth)
        }
        rates = {key: float(r["logical_error_percent"]) / 100 for key, r in curve.items()}
        # Sampling error, and the rounding of the CSV to 0.01%, which matters at low rates.
        spread = {
            key: math.sqrt(v**2 * (1 - v) / FAILURES_PER_POINT + 1e-8 / 12)
            for key, v in rates.items()
        }
        points = np.array([(p, size, rates[size, p], spread[size, p]) for size, p in curve])
        fits = [threshold(points, centre, half_width, smallest) for smallest in sizes[:2]]
        print(
            f"{lattice} {figure_growth}: published points fit {fits[0]}, no L={sizes[0]} {fits[1]}"
        )
        own = [f"L={size} {scatter(points[points[:, 1] == size])}" for size in sizes]
        print(f"  scatter of its points around smooth curves: {', '.join(own)}")
        for growth, boundary, _ in READINGS:
            if rule(growth) != figure_growth:
                continue
            chosen = [
                r for r in rows if tuple(r[f] for f in FIELDS[:3]) == (time, growth, boundary)
            ]
            ours, terms = [], []  # terms: L, inside the axes, gap, squared deviation, ratio
            for r in chosen:
                size, p, shots = int(r["L"]), float(r["p_z_percent"]), int(r["shots"])
                rate = int(r["failures"]) / shots
                variance = rate * (1 - rate) / shots
                ours.append((p, size, rate, math.sqrt(variance)))
                gap = rate - rates[size, p]
                inside = curve[size, p]["inside_plotted_range"] == "1"
                deviation = gap**2 / (variance + spread[size, p] ** 2)
                terms.append((size, inside, gap, deviation, rate / rates[size, p]))
            fits = [threshold(np.array(ours), centre, half_width, s) for s in sizes[:2]]
            print(f"  {growth} {boundary}: fit {fits[0]}, no L={sizes[0]} {fits[1]}")
            for name, group in (
                ("inside the axes", [t for t in terms if t[1]]),
                ("cut off by them", [t for t in terms if not t[1]]),
                *((f"L={size}", [t for t in terms if t[0] == size and t[1]]) for size in sizes),
            ):
                total = sum(t[3] for t in group)
                print(
                    f"    {name:15s} {len(group):2d} points, chi2 {total:6.0f}, "
                    f"tail {chi2_distribution.sf(total, len(group)):.1g}, "
                    f"largest term {max(t[3] for t in group):.0f}, "
                    f"mean gap {100 * np.mean([t[2] for t in group]):+.2f} pp, "
                    f"mean ratio {np.mean([t[4] for t in group]):.3f}"
                )
            curves = np.array(ours)
            own = [f"L={n} {scatter(curves[curves[:, 1] == n])}" for n in sizes]
            print(f"    scatter of our points around smooth curves: {', '.join(own)}")


if __name__ == "__main__":
    {"run": run, "report": report}[sys.argv[1]]()
