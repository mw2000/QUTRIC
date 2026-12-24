# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "scipy"]
# ///
"""Find which readings of arXiv:1709.06218 reproduce the logical error rates in its Fig. 6.

    uv run --script papers/infer_choices.py run      # simulate, about 7 minutes on 4 cores
    uv run --script papers/infer_choices.py report   # compare the stored counts with the paper

Needs g++. `run` rewrites papers/infer_choices.csv; docs/research.md quotes `report`.
"""

import csv
import math
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from read_thresholds import FAILURES_PER_POINT, scaling_form
from scipy.optimize import curve_fit

HERE = Path(__file__).parent
SEED = 170906218
FIELDS = ["time", "growth", "boundary", "ties", "L", "p_z_percent", "seed"]
COUNTS = ["shots", "failures", "flips_logical_1", "flips_logical_2"]
# Lattice sizes with their shots, and error rates in percent. All lie on the paper's own grid.
FLAT = ({10: 200_000, 18: 200_000, 26: 100_000, 34: 100_000}, [9.3, 9.5, 9.7, 9.9, 10.1, 10.3])
STACKED = ({6: 60_000, 10: 60_000, 14: 25_000, 18: 15_000}, [2.4, 2.5, 2.6, 2.65, 2.7, 2.8])
READINGS = [
    ("none", "weighted", "edges", "oldest"),
    ("none", "weighted", "vertices", "oldest"),
    ("none", "weighted", "edges", "random"),
    ("none", "weighted", "edges", "newest"),
    ("none", "uniform", "-", "-"),
    ("periodic", "weighted", "edges", "oldest"),
    ("periodic", "weighted", "vertices", "oldest"),
    ("periodic", "weighted", "edges", "random"),
    ("periodic", "uniform", "-", "-"),
    ("open", "weighted", "edges", "oldest"),
    ("open", "uniform", "-", "-"),
]


def run() -> None:
    jobs = []
    for reading in READINGS:
        sizes, rates = FLAT if reading[0] == "none" else STACKED
        for size, shots in sizes.items():
            jobs += [(*reading, size, p, SEED + len(jobs) + i, shots) for i, p in enumerate(rates)]
    simulate_all(jobs, HERE / "infer_choices.csv")


def simulate_all(jobs: list[tuple], output: Path) -> None:
    """Run jobs of FIELDS and a shot count in parallel, and write their failure counts."""
    with tempfile.TemporaryDirectory() as directory:
        binary = f"{directory}/infer_choices"
        source = str(HERE / "infer_choices.cpp")
        subprocess.run(["g++", "-std=c++20", "-O3", "-o", binary, source], check=True)

        def simulate(job: tuple) -> list:
            time, growth, boundary, ties, size, p, seed, shots = job
            arguments = [size, time, growth, boundary, ties, p / 100, shots, seed]
            counts = subprocess.run(
                [binary, *map(str, arguments)], capture_output=True, text=True, check=True
            ).stdout
            return [*job[:-1], *counts.strip().split(",")]

        # Threads suffice, because each one only waits for its own process.
        with ThreadPoolExecutor(os.cpu_count()) as pool:
            rows = list(pool.map(simulate, jobs))
    with output.open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(FIELDS + COUNTS)
        writer.writerows(rows)


def report() -> None:
    published = {}
    with (HERE / "1709.06218-thresholds.csv").open() as file:
        for row in csv.DictReader(file):
            key = (row["lattice"], row["growth"], int(row["L"]), float(row["p_z_percent"]))
            published[key] = float(row["logical_error_percent"]) / 100
    with (HERE / "infer_choices.csv").open() as file:
        rows = list(csv.DictReader(file))
    print("mean and chi2 compare each reading with the paper's curve for the same growth rule")
    for reading in READINGS:
        chosen = [r for r in rows if tuple(r[f] for f in FIELDS[:4]) == reading]
        lattice = "2d" if reading[0] == "none" else "2+1d"
        points, gaps, largest_gaps, single_gaps, chi2 = [], [], [], [], 0.0
        largest = max(int(r["L"]) for r in chosen)
        for r in chosen:
            size, p, shots = int(r["L"]), float(r["p_z_percent"]), int(r["shots"])
            rate = int(r["failures"]) / shots
            variance = rate * (1 - rate) / shots
            points.append((p, size, rate, math.sqrt(variance)))
            paper = published.get((lattice, reading[1], size, p))
            if paper is None:
                continue
            single = (int(r["flips_logical_1"]) + int(r["flips_logical_2"])) / (2 * shots)
            gaps.append(rate - paper)
            single_gaps.append(single - paper)
            if size == largest:
                largest_gaps.append(gaps[-1])
            chi2 += gaps[-1] ** 2 / (variance + paper**2 * (1 - paper) / FAILURES_PER_POINT)
        p, size, rate, sigma = np.array(points).T
        start = [9.8, 0.7, 0.25, 0.02, 0] if lattice == "2d" else [2.6, 1.0, 0.12, 0.02, 0]
        best, covariance = curve_fit(
            scaling_form, (p, size), rate, p0=start, sigma=sigma, absolute_sigma=True
        )
        fit_chi2 = (((scaling_form((p, size), *best) - rate) / sigma) ** 2).sum()
        comparison = "no shared points"
        if gaps:
            comparison = (
                f"{len(gaps)} points, mean {100 * np.mean(gaps):+.2f} pp, chi2 {chi2:.0f}; "
                + (f"L={largest}: {100 * np.mean(largest_gaps):+.2f} pp; " if largest_gaps else "")
                + f"one logical only: mean {100 * np.mean(single_gaps):+.2f} pp"
            )
        print(
            f"{' '.join(reading):33s} threshold {best[0]:.3f} +- {covariance[0, 0] ** 0.5:.3f} "
            f"(chi2/dof {fit_chi2:.0f}/{len(p) - 5}); {comparison}"
        )


if __name__ == "__main__":
    {"run": run, "report": report}[sys.argv[1]]()
