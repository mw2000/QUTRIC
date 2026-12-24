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
from typing import NamedTuple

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
        points = np.array([paper_point(row) for row in curve.values()])
        fits = [threshold(points, centre, half_width, smallest) for smallest in sizes[:2]]
        print(
            f"{lattice} {figure_growth}: published points fit {fits[0]}, no L={sizes[0]} {fits[1]}"
        )
        print(f"  scatter of its points around smooth curves: {scatters(points, sizes)}")
        for growth, boundary, _ in READINGS:
            if rule(growth) != figure_growth:
                continue
            chosen = [
                r for r in rows if tuple(r[f] for f in FIELDS[:3]) == (time, growth, boundary)
            ]
            ours = np.array([our_point(row) for row in chosen])
            fits = [threshold(ours, centre, half_width, s) for s in sizes[:2]]
            print(f"  {growth} {boundary}: fit {fits[0]}, no L={sizes[0]} {fits[1]}")
            print_gaps([compare(point, curve) for point in ours], sizes)
            print(f"    scatter of our points around smooth curves: {scatters(ours, sizes)}")


def paper_point(row: dict) -> tuple[float, int, float, float]:
    """p, L, rate and sigma of a published point."""
    rate = float(row["logical_error_percent"]) / 100
    # Sampling error, and the rounding of the CSV to 0.01%, which matters at low rates.
    sigma = math.sqrt(rate**2 * (1 - rate) / FAILURES_PER_POINT + 1e-8 / 12)
    return float(row["p_z_percent"]), int(row["L"]), rate, sigma


def our_point(row: dict) -> tuple[float, int, float, float]:
    """p, L, rate and sigma of a simulated point."""
    shots = int(row["shots"])
    assert shots > 0
    rate = int(row["failures"]) / shots
    return float(row["p_z_percent"]), int(row["L"]), rate, math.sqrt(rate * (1 - rate) / shots)


class Gap(NamedTuple):
    """One simulated point against the published point at the same L and p."""

    size: int
    inside_axes: bool
    gap: float
    chi2: float
    ratio: float


def compare(point: np.ndarray, curve: dict[tuple[int, float], dict]) -> Gap:
    p, size, rate, sigma = point
    row = curve[int(size), float(p)]
    _, _, paper_rate, paper_sigma = paper_point(row)
    gap = rate - paper_rate
    return Gap(
        size=int(size),
        inside_axes=row["inside_plotted_range"] == "1",
        gap=gap,
        chi2=gap**2 / (sigma**2 + paper_sigma**2),
        ratio=rate / paper_rate,
    )


def print_gaps(gaps: list[Gap], sizes: list[int]) -> None:
    """Summarize inside the plot's axes, outside them, and per size inside them."""
    inside = [g for g in gaps if g.inside_axes]
    for name, group in (
        ("inside the axes", inside),
        ("cut off by them", [g for g in gaps if not g.inside_axes]),
        *((f"L={size}", [g for g in inside if g.size == size]) for size in sizes),
    ):
        total = sum(g.chi2 for g in group)
        print(
            f"    {name:15s} {len(group):2d} points, chi2 {total:6.0f}, "
            f"tail {chi2_distribution.sf(total, len(group)):.1g}, "
            f"largest term {max(g.chi2 for g in group):.0f}, "
            f"mean gap {100 * np.mean([g.gap for g in group]):+.2f} pp, "
            f"mean ratio {np.mean([g.ratio for g in group]):.3f}"
        )


def scatters(points: np.ndarray, sizes: list[int]) -> str:
    return ", ".join(f"L={size} {scatter(points[points[:, 1] == size])}" for size in sizes)


if __name__ == "__main__":
    {"run": run, "report": report}[sys.argv[1]]()
