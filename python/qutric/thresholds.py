"""Threshold estimates from logical error counts, with uncertainty.

The model is the finite-size scaling form of Wang, Harrington and Preskill (quant-ph/0207088):

    P(p, L) = a0 + a1 x + ... + ad x^d,   x = (p - p_th) L^(1/nu)

fitted by binomial maximum likelihood. It drops corrections that vanish as L grows, so on small
lattices the fit can be precise and still wrong. Two numbers expose that: the goodness of fit, and
the spread of the estimate over other reasonable choices of window, sizes and degree.
"""

from collections.abc import Iterator, Sequence
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import beta, chi2


@dataclass(frozen=True)
class Points:
    """Failure counts at each (L, p) for one decoder and noise model."""

    distance: np.ndarray
    p: np.ndarray
    shots: np.ndarray
    failures: np.ndarray

    @classmethod
    def from_rows(cls, rows: Sequence[dict], decoder: str) -> "Points":
        rows = [row for row in rows if row["decoder"] == decoder]
        if not rows:
            raise ValueError(f"no results for decoder {decoder!r}")
        columns = ("distance", "p", "shots", "failures")
        return cls(*(np.array([row[c] for row in rows], dtype=float) for c in columns))

    def select(self, mask: np.ndarray) -> "Points":
        return Points(self.distance[mask], self.p[mask], self.shots[mask], self.failures[mask])

    def resample(self, rng: np.random.Generator) -> "Points":
        failures = rng.binomial(self.shots.astype(int), self.failures / self.shots)
        return Points(self.distance, self.p, self.shots, failures.astype(float))


@dataclass(frozen=True)
class Fit:
    p_th: float
    nu: float
    coefficients: tuple[float, ...]
    chi_squared: float
    degrees_of_freedom: int

    @property
    def p_value(self) -> float:
        return float(chi2.sf(self.chi_squared, self.degrees_of_freedom))

    def predict(self, distance: np.ndarray, p: np.ndarray) -> np.ndarray:
        x = (np.asarray(p) - self.p_th) * np.asarray(distance, dtype=float) ** (1 / self.nu)
        return np.polynomial.polynomial.polyval(x, self.coefficients)


@dataclass(frozen=True)
class Estimate:
    """A threshold with its statistical interval and its sensitivity to analysis choices."""

    fit: Fit
    # 95% parametric bootstrap interval: sampling error only.
    interval: tuple[float, float]
    # Lowest and highest estimate over the alternative fits, including the main one.
    systematic: tuple[float, float]
    alternatives: tuple[tuple[str, Fit], ...]


def clopper_pearson(
    failures: np.ndarray, shots: np.ndarray, confidence: float = 0.95
) -> tuple[np.ndarray, np.ndarray]:
    """Exact binomial interval for a logical error rate."""
    k, n = np.asarray(failures, dtype=float), np.asarray(shots, dtype=float)
    tail = (1 - confidence) / 2
    low = np.where(k > 0, beta.ppf(tail, np.maximum(k, 1), n - k + 1), 0.0)
    high = np.where(k < n, beta.ppf(1 - tail, k + 1, np.maximum(n - k, 1)), 1.0)
    return low, high


def _deviance_residuals(points: Points, probability: np.ndarray) -> np.ndarray:
    """Signed square roots whose squares sum to the binomial deviance."""
    q = np.clip(probability, 1e-12, 1 - 1e-12)
    n, k = points.shots, points.failures
    observed = np.clip(k / n, 1e-300, None)
    missed = np.clip(1 - k / n, 1e-300, None)
    deviance = 2 * (k * np.log(observed / q) + (n - k) * np.log(missed / (1 - q)))
    return np.sign(k / n - q) * np.sqrt(np.maximum(deviance, 0))


def fit_threshold(points: Points, degree: int = 2, start: Fit | None = None) -> Fit:
    parameters = degree + 3
    if len(np.unique(points.distance)) < 2 or len(points.p) <= parameters:
        raise ValueError(f"a degree {degree} fit needs two sizes and over {parameters} points")
    # Fit the offset from the window centre in units of the window, so every parameter is O(1).
    centre, width = points.p.mean(), np.ptp(points.p)

    def unpack(theta: np.ndarray) -> Fit:
        return Fit(centre + width * theta[0], np.exp(theta[1]), tuple(theta[2:]), 0.0, 0)

    def residuals(theta: np.ndarray) -> np.ndarray:
        return _deviance_residuals(points, unpack(theta).predict(points.distance, points.p))

    def solve(theta: np.ndarray):
        return least_squares(residuals, theta, x_scale="jac", method="trf")

    if start is None:
        # The likelihood can have local optima in p_th, so scan it and solve the rest linearly.
        starts = []
        for offset in np.linspace(-0.5, 0.5, 21):
            nu = 1.5
            x = (points.p - centre - width * offset) * points.distance ** (1 / nu)
            design = np.vander(x, degree + 1, increasing=True)
            rate = points.failures / points.shots
            coefficients = np.linalg.lstsq(design, rate, rcond=None)[0]
            theta = np.array([offset, np.log(nu), *coefficients])
            starts.append((np.sum(residuals(theta) ** 2), tuple(theta)))
        result = min((solve(np.array(t)) for _, t in sorted(starts)[:3]), key=lambda r: r.cost)
    else:
        result = solve(
            np.array([(start.p_th - centre) / width, np.log(start.nu), *start.coefficients])
        )
    fit = unpack(result.x)
    return Fit(
        float(fit.p_th),
        float(fit.nu),
        tuple(map(float, fit.coefficients)),
        float(2 * result.cost),
        len(points.p) - parameters,
    )


def _alternatives(points: Points, main: Fit, degree: int) -> Iterator[tuple[str, Points, int]]:
    yield f"degree {degree + 1}", points, degree + 1
    sizes = np.unique(points.distance)
    if len(sizes) > 2:
        yield f"without L={sizes[0]:.0f}", points.select(points.distance > sizes[0]), degree
        yield f"without L={sizes[-1]:.0f}", points.select(points.distance < sizes[-1]), degree
    half = np.ptp(points.p) / 4
    yield "half window", points.select(np.abs(points.p - main.p_th) <= half * 1.0001), degree


def estimate_threshold(
    points: Points, degree: int = 2, bootstrap: int = 1000, seed: int = 0
) -> Estimate:
    main = fit_threshold(points, degree)
    alternatives = []
    for label, subset, alternative_degree in _alternatives(points, main, degree):
        if len(subset.p) > alternative_degree + 3 and len(np.unique(subset.distance)) > 1:
            alternatives.append((label, fit_threshold(subset, alternative_degree)))
    rng = np.random.default_rng(seed)
    samples = [
        fit_threshold(points.resample(rng), degree, start=main).p_th for _ in range(bootstrap)
    ]
    low, high = np.quantile(samples, [0.025, 0.975])
    everything = [main.p_th, *(fit.p_th for _, fit in alternatives)]
    return Estimate(
        main,
        (float(low), float(high)),
        (min(everything), max(everything)),
        tuple(alternatives),
    )


def crossing(points: Points, small: int, large: int, degree: int = 2) -> float | None:
    """Where the curves of two sizes cross, from a polynomial in p for each size alone.

    Returns None unless they cross exactly once inside the sampled range. A drift of the crossing
    with size measures the finite-size effect that the scaling form ignores.
    """
    centre = points.p.mean()
    curves = []
    for size in (small, large):
        one = points.select(points.distance == size)
        rate = one.failures / one.shots
        sigma = np.sqrt(np.maximum(rate * (1 - rate), 1 / one.shots) / one.shots)
        curves.append(np.polynomial.Polynomial.fit(one.p - centre, rate, degree, w=1 / sigma))
    roots = (curves[1].convert() - curves[0].convert()).roots()
    real = roots[np.isreal(roots)].real + centre
    inside = real[(real >= points.p.min()) & (real <= points.p.max())]
    return float(inside[0]) if len(inside) == 1 else None


def crossing_interval(
    points: Points, small: int, large: int, bootstrap: int = 1000, seed: int = 0
) -> tuple[float, float, float] | None:
    """The crossing with a 95% bootstrap interval, or None if it is not resolved."""
    value = crossing(points, small, large)
    rng = np.random.default_rng(seed)
    samples = [crossing(points.resample(rng), small, large) for _ in range(bootstrap)]
    found = [s for s in samples if s is not None]
    # Dropping resamples without a crossing would narrow the interval, so refuse instead.
    if value is None or len(found) < 0.99 * bootstrap:
        return None
    low, high = np.quantile(found, [0.025, 0.975])
    return value, float(low), float(high)
