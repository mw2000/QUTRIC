"""How much the matching threshold depends on the assumed finite-size correction.

    uv run python experiments/finite_size.py

Joins mwpm-2d and mwpm-2d-sizes into one data set with L = 6 to 50, a wider range than
the threshold runs use, and repeats the fit over decay exponents and polynomial degrees.
"""

import json
from pathlib import Path

import numpy as np

from qutric.experiments import load_results
from qutric.thresholds import Points, fit_threshold

RESULTS = Path(__file__).parent / "results"


def main() -> None:
    rows = [
        r for name in ("mwpm-2d", "mwpm-2d-sizes") for r in load_results(RESULTS / f"{name}.csv")
    ]
    points = Points.from_rows(rows, "pymatching")
    fits = []
    for smallest in (6, 10):
        subset = points.select(points.distance >= smallest)
        for degree in (2, 3):
            for omega in (0.5, 1.0, 1.5, 2.0, 3.0, 4.0):
                fit = fit_threshold(subset, degree, omega)
                fits.append(
                    {
                        "smallest_distance": smallest,
                        "degree": degree,
                        "omega": omega,
                        "p_th": fit.p_th,
                        "chi_squared": fit.chi_squared,
                        "degrees_of_freedom": fit.degrees_of_freedom,
                    }
                )
                print(
                    f"L >= {smallest}, degree {degree}, omega {omega}: {fit.p_th:.3%}, "
                    f"chi2/dof = {fit.chi_squared:.0f}/{fit.degrees_of_freedom}"
                )
    values = np.array([fit["p_th"] for fit in fits])
    print(f"range: {values.min():.3%} to {values.max():.3%}")
    (RESULTS / "finite-size.json").write_text(json.dumps(fits, indent=2) + "\n")


if __name__ == "__main__":
    main()
