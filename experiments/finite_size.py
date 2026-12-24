"""How much the thresholds depend on the assumed finite-size correction and on the range of p.

    uv run python experiments/finite_size.py

Joins mwpm-2d and mwpm-2d-sizes into one data set with L = 6 to 50, a wider range than
the threshold runs use, and repeats the fit over decay exponents and polynomial degrees.

For repeated measurement with L up to 26, the quadratic fits the whole range of p badly, because
large lattices stretch x = (p - p_th) L^(1/nu). So those fits are repeated on narrower ranges.
"""

import json
from pathlib import Path

import numpy as np

from qutric.experiments import load_results
from qutric.thresholds import Points, fit_threshold

RESULTS = Path(__file__).parent / "results"
CENTRE = 0.0265  # Middle of the narrower ranges, near every crossing of the repeated runs.


def repeated_measurement(name: str) -> list[dict]:
    rows = load_results(RESULTS / f"{name}.csv")
    fits = []
    for decoder in ("rust_weighted", "rust_weighted_edges"):
        points = Points.from_rows(rows, decoder)
        for half_width in (0.0025, 0.0015, 0.001):
            subset = points.select(np.abs(points.p - CENTRE) < half_width + 1e-9)
            for degree in (2, 3):
                for omega in (1.0, 2.0, 3.0):
                    fit = fit_threshold(subset, degree, omega)
                    fits.append(
                        {
                            "results": name,
                            "decoder": decoder,
                            "half_width": half_width,
                            "degree": degree,
                            "omega": omega,
                            "p_th": fit.p_th,
                            "chi_squared": fit.chi_squared,
                            "degrees_of_freedom": fit.degrees_of_freedom,
                        }
                    )
        narrow = [f for f in fits if f["decoder"] == decoder and f["half_width"] < 0.0025]
        values = [f["p_th"] for f in narrow]
        ratios = [f["chi_squared"] / f["degrees_of_freedom"] for f in narrow]
        print(
            f"{name} {decoder}, p within 0.15% of the centre or closer: "
            f"{min(values):.3%} to {max(values):.3%}, "
            f"chi2/dof = {min(ratios):.1f} to {max(ratios):.1f}"
        )
    return fits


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
    for name in ("edges-3d-periodic", "edges-3d"):
        fits += repeated_measurement(name)
    (RESULTS / "finite-size.json").write_text(json.dumps(fits, indent=2) + "\n")


if __name__ == "__main__":
    main()
