# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "scipy"]
# ///
"""Read and fit the threshold curves in the vector figures of arXiv:1709.06218v3.

    mkdir /tmp/dn && curl -L https://arxiv.org/e-print/1709.06218v3 | tar xz -C /tmp/dn
    uv run --script papers/read_thresholds.py /tmp/dn papers/1709.06218-thresholds.csv

Needs pdftocairo (poppler-utils). Rewrites the CSV and prints the crossings and fits quoted in
docs/research.md.
"""

import csv
import itertools
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit

# file, figure, lattice, growth, sizes, axis limits (p, P), p step, fit centre, fit half-width
FIGURES = [
    ("threshold_2d_WG", "Fig. 6(a)", "2d", "weighted", [10, 18, 26, 34],
     (9.2, 10.5, 10, 40), 0.1, 9.9, 0.5),
    ("threshold_3d_WG", "Fig. 6(b)", "2+1d", "weighted", [6, 10, 14, 18],
     (2.4, 2.8, 0, 25), 0.05, 2.65, 0.2),
    ("threshold_2d", "source only", "2d", "uniform", [6, 10, 14, 18, 22],
     (8.8, 9.8, 16, 30), 0.2, 9.25, 0.5),
    ("threshold_3d", "source only", "2+1d", "uniform", [6, 10, 14, 18],
     (2.0, 2.8, 0, 25), 0.1, 2.4, 0.2),
]  # fmt: skip
FAILURES_PER_POINT = 10_000  # Appendix B gives this as a minimum; the fits assume equality.


def main(source: Path, output: Path) -> None:
    rows = []
    for name, figure, lattice, growth, sizes, limits, step, centre, half_width in FIGURES:
        curves = read_curves(source / f"{name}.pdf", limits, step)
        assert len(curves) == len(sizes), f"{name}: {len(curves)} curves for {len(sizes)} sizes"
        by_size = dict(zip(sizes, curves, strict=True))
        print(f"{name} ({lattice}, {growth})")
        for size, curve in by_size.items():
            for p, rate in curve.items():
                inside = limits[0] <= p <= limits[1] and limits[2] <= rate <= limits[3]
                rows.append([figure, f"{name}.pdf", lattice, growth, size, p, rate, int(inside)])
        print_crossings(by_size)
        for smallest in sizes[:2]:
            print_fit(by_size, smallest, centre, half_width)
    with output.open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            ["figure", "source_file", "lattice", "growth", "L", "p_z_percent",
             "logical_error_percent", "inside_plotted_range"]
        )  # fmt: skip
        writer.writerows(rows)


def print_crossings(by_size: dict[int, dict[float, float]]) -> None:
    """Interpolate linearly where the curves of two sizes change order."""
    for small, large in itertools.combinations(by_size, 2):
        shared = sorted(by_size[small].keys() & by_size[large].keys())
        gaps = [by_size[small][p] - by_size[large][p] for p in shared]
        crossings = [
            round(shared[i] + (shared[i + 1] - shared[i]) * gaps[i] / (gaps[i] - gaps[i + 1]), 2)
            for i in range(len(shared) - 1)
            if gaps[i] * gaps[i + 1] < 0
        ]
        print(f"  L={small} and L={large} cross at {crossings}")


def print_fit(
    by_size: dict[int, dict[float, float]], smallest: int, centre: float, half_width: float
) -> None:
    """Fit the scaling form near `centre` to every size from `smallest` up."""
    points = np.array(
        [
            (p, size, rate / 100)
            for size, curve in by_size.items()
            for p, rate in curve.items()
            if size >= smallest and abs(p - centre) <= half_width + 1e-9
        ]
    )
    assert len(points) > 5, "the fit has five parameters"
    p, size, rate = points.T
    sigma = rate * np.sqrt((1 - rate) / FAILURES_PER_POINT)
    best, covariance = curve_fit(
        scaling_form, (p, size), rate, p0=[centre, 0.65, 0.2, 0.02, 0],
        sigma=sigma, absolute_sigma=True,
    )  # fmt: skip
    chi2 = (((scaling_form((p, size), *best) - rate) / sigma) ** 2).sum()
    print(
        f"  fit L>={smallest}: threshold {best[0]:.3f} +- {covariance[0, 0] ** 0.5:.3f}, "
        f"exponent {best[1]:.2f}, rate at threshold {best[2]:.3f}, "
        f"chi2/dof {chi2:.0f}/{len(points) - 5}"
    )


def read_curves(pdf: Path, limits: tuple[float, ...], step: float) -> list[dict[float, float]]:
    """Return one {p_z: logical error rate} mapping per polyline, in percent."""
    paths = read_polylines(pdf)
    # The plot frame is the only pair of long axis-aligned segments.
    segments = [p for p in paths if len(p) == 2]
    xs = [p[0][0] for p in segments if p[0][0] == p[1][0] and abs(p[0][1] - p[1][1]) > 150]
    ys = [p[0][1] for p in segments if p[0][1] == p[1][1] and abs(p[0][0] - p[1][0]) > 200]
    left, right, top, bottom = min(xs), max(xs), min(ys), max(ys)
    assert left < right
    assert top < bottom
    p_min, p_max, rate_min, rate_max = limits
    curves = []
    for points in paths:
        if len(points) <= 4:
            continue
        curve = {}
        for x, y in points:
            p = p_min + (x - left) / (right - left) * (p_max - p_min)
            rate = rate_min + (bottom - y) / (bottom - top) * (rate_max - rate_min)
            # A line clipped at the top or bottom of the plot ends there, not at a data point.
            clipped = min(abs(rate - rate_min), abs(rate - rate_max)) < 0.005
            if not clipped and abs(p / step - round(p / step)) < 0.05:
                curve[round(round(p / step) * step, 2)] = round(rate, 2)
        curves.append(curve)
    return curves


def read_polylines(pdf: Path) -> list[list[tuple[float, float]]]:
    """The points of every stroked, unfilled path, in page coordinates."""
    svg = subprocess.run(
        ["pdftocairo", "-svg", str(pdf), "-"], capture_output=True, text=True, check=True
    ).stdout
    paths = []
    for element in re.findall(r"<path ([^>]*?)/>", svg):
        attributes = dict(re.findall(r'([\w-]+)="([^"]*)"', element))
        if attributes.get("stroke", "none") == "none":
            continue
        if attributes.get("fill") != "none":
            continue
        points = [
            (float(x), float(y))
            for x, y in re.findall(r"[ML] (-?[\d.]+) (-?[\d.]+)", attributes["d"])
        ]
        if "transform" in attributes:
            a, b, c, d, e, f = map(
                float, re.findall(r"-?[\d.]+(?:e-?\d+)?", attributes["transform"])
            )
            points = [(a * x + c * y + e, b * x + d * y + f) for x, y in points]
        paths.append(points)
    return paths


def scaling_form(
    data: tuple[np.ndarray, np.ndarray],
    threshold: float,
    exponent: float,
    a: float,
    b: float,
    c: float,
) -> np.ndarray:
    """P = a + bx + cx² with x = (p - threshold) L^exponent."""
    p, size = data
    x = (p - threshold) * size**exponent
    return a + b * x + c * x * x


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
