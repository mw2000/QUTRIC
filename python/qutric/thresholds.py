"""Threshold estimates from logical error counts, with uncertainty.

The model is the finite-size scaling form of Wang, Harrington and Preskill (quant-ph/0207088):

    P(p, L) = a0 + a1 x + ... + ad x^d + b L^(-omega),   x = (p - p_th) L^(1/nu)

fitted by binomial maximum likelihood. The last term is the leading correction for small lattices.
Without it, a fit to L = 10 to 34 puts the matching threshold too high by several times its
statistical error. A size range that narrow cannot determine omega, so it is fixed, and the
estimate is repeated for every value in `OMEGAS`. The quoted range covers all of them.
"""

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from scipy.optimize import OptimizeResult, least_squares
from scipy.stats import beta, chi2

# Decay exponents of the finite-size correction, chosen on matching data before any union-find run.
OMEGA = 2.0
OMEGAS = (1.0, 2.0, 3.0)

STARTS_SCANNED = 21
"""Trial thresholds across the sampled window before a fit."""
STARTS_SOLVED = 3
"""How many of the best trials are refined, in case the likelihood has several optima."""


@dataclass(frozen=True)
class Points:
    """Failure counts at each (L, p) for one decoder and noise model."""

    distance: np.ndarray
    p: np.ndarray
    shots: np.ndarray
    failures: np.ndarray

    def __post_init__(self) -> None:
        shapes = {np.shape(column) for column in (self.distance, self.p, self.shots, self.failures)}
        if len(shapes) != 1:
            raise ValueError(f"every column must have the same shape, got {sorted(shapes)}")
        if np.any(self.failures < 0) or np.any(self.failures > self.shots):
            raise ValueError("failures must lie between 0 and shots")

    @classmethod
    def from_rows(cls, rows: Sequence[dict], decoder: str) -> "Points":
        rows = [row for row in rows if row["decoder"] == decoder]
        if not rows:
            raise ValueError(f"no results for decoder {decoder!r}")
        columns = ("distance", "p", "shots", "failures")
        return cls(*(np.array([row[column] for row in rows], dtype=float) for column in columns))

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
    # The correction term is `correction * (L / 10)^-omega`.
    correction: float
    omega: float
    chi_squared: float
    degrees_of_freedom: int

    @property
    def p_value(self) -> float:
        return float(chi2.sf(self.chi_squared, self.degrees_of_freedom))

    def predict(self, distance: np.ndarray, p: np.ndarray) -> np.ndarray:
        x = (np.asarray(p) - self.p_th) * np.asarray(distance, dtype=float) ** (1 / self.nu)
        scaling = np.polynomial.polynomial.polyval(x, self.coefficients)
        return scaling + self.correction * _decay(distance, self.omega)


@dataclass(frozen=True)
class Variant:
    """One way to analyse the data, with its 95% parametric bootstrap interval."""

    label: str
    fit: Fit
    interval: tuple[float, float]


@dataclass(frozen=True)
class Estimate:
    """The main fit first, then the same data analysed in other defensible ways."""

    variants: tuple[Variant, ...]

    @property
    def main(self) -> Variant:
        return self.variants[0]

    @property
    def range(self) -> tuple[float, float]:
        """Covers the 95% interval of every variant: sampling error and analysis choices."""
        return (
            min(variant.interval[0] for variant in self.variants),
            max(variant.interval[1] for variant in self.variants),
        )


def _decay(distance: np.ndarray, omega: float) -> np.ndarray:
    return (np.asarray(distance, dtype=float) / 10) ** -omega


def clopper_pearson(
    failures: np.ndarray, shots: np.ndarray, confidence: float = 0.95
) -> tuple[np.ndarray, np.ndarray]:
    """Exact binomial interval for a logical error rate."""
    if not 0 < confidence < 1:
        raise ValueError(f"confidence must lie strictly between 0 and 1, got {confidence}")
    k, n = np.asarray(failures, dtype=float), np.asarray(shots, dtype=float)
    tail = (1 - confidence) / 2
    low = np.where(k > 0, beta.ppf(tail, np.maximum(k, 1), n - k + 1), 0.0)
    high = np.where(k < n, beta.ppf(1 - tail, k + 1, np.maximum(n - k, 1)), 1.0)
    return low, high


def _deviance_residuals(points: Points, probability: np.ndarray) -> np.ndarray:
    """Signed square roots whose squares sum to the binomial deviance."""
    assert probability.shape == points.failures.shape
    q = np.clip(probability, 1e-12, 1 - 1e-12)
    n, k = points.shots, points.failures
    observed = np.clip(k / n, 1e-300, None)
    missed = np.clip(1 - k / n, 1e-300, None)
    deviance = 2 * (k * np.log(observed / q) + (n - k) * np.log(missed / (1 - q)))
    return np.sign(k / n - q) * np.sqrt(np.maximum(deviance, 0))


def fit_threshold(
    points: Points, degree: int = 2, omega: float = OMEGA, start: Fit | None = None
) -> Fit:
    parameters = degree + 4
    if len(np.unique(points.distance)) < 3 or len(points.p) <= parameters:
        raise ValueError(f"a degree {degree} fit needs three sizes and over {parameters} points")
    # Fit the offset from the window centre in units of the window, so every parameter is O(1).
    centre, width = points.p.mean(), np.ptp(points.p)
    if width == 0:
        raise ValueError("a fit needs more than one error rate")

    def unpack(theta: np.ndarray) -> Fit:
        p_th = centre + width * theta[0]
        return Fit(p_th, np.exp(theta[1]), tuple(theta[2:-1]), theta[-1], omega, 0.0, 0)

    def residuals(theta: np.ndarray) -> np.ndarray:
        return _deviance_residuals(points, unpack(theta).predict(points.distance, points.p))

    def solve(theta: np.ndarray) -> OptimizeResult:
        assert len(theta) == parameters
        return least_squares(residuals, theta, x_scale="jac", method="trf")

    if start is None:
        # The likelihood can have local optima in p_th, so scan it and solve the rest linearly.
        starts = []
        nu = 1.5
        for offset in np.linspace(-0.5, 0.5, STARTS_SCANNED):
            x = (points.p - centre - width * offset) * points.distance ** (1 / nu)
            powers = np.vander(x, degree + 1, increasing=True)
            design = np.column_stack([powers, _decay(points.distance, omega)])
            rate = points.failures / points.shots
            coefficients = np.linalg.lstsq(design, rate, rcond=None)[0]
            theta = np.array([offset, np.log(nu), *coefficients])
            starts.append((np.sum(residuals(theta) ** 2), tuple(theta)))
        best = sorted(starts)[:STARTS_SOLVED]
        result = min((solve(np.array(theta)) for _, theta in best), key=lambda found: found.cost)
    else:
        offset = (start.p_th - centre) / width
        result = solve(np.array([offset, np.log(start.nu), *start.coefficients, start.correction]))
    fit = unpack(result.x)
    return Fit(
        float(fit.p_th),
        float(fit.nu),
        tuple(map(float, fit.coefficients)),
        float(fit.correction),
        omega,
        float(2 * result.cost),
        len(points.p) - parameters,
    )


def _variant(
    label: str, points: Points, *, degree: int, omega: float, bootstrap: int, seed: int
) -> Variant:
    assert bootstrap >= 1
    fit = fit_threshold(points, degree, omega)
    rng = np.random.default_rng(seed)
    samples = [
        fit_threshold(points.resample(rng), degree, omega, start=fit).p_th for _ in range(bootstrap)
    ]
    low, high = np.quantile(samples, [0.025, 0.975])
    assert low <= high
    return Variant(label, fit, (float(low), float(high)))


def estimate_threshold(points: Points, bootstrap: int = 1000, seed: int = 0) -> Estimate:
    """Fit the points in every way the module docstring lists, the main fit first."""
    choices = [("main", 2, OMEGA)]
    choices += [(f"omega {omega:g}", 2, omega) for omega in OMEGAS if omega != OMEGA]
    choices += [("cubic", 3, OMEGA)]
    return Estimate(
        tuple(
            _variant(label, points, degree=degree, omega=omega, bootstrap=bootstrap, seed=seed)
            for label, degree, omega in choices
        )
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
    found = [sample for sample in samples if sample is not None]
    # Dropping resamples without a crossing would narrow the interval, so refuse instead.
    if value is None or len(found) < 0.99 * bootstrap:
        return None
    low, high = np.quantile(found, [0.025, 0.975])
    return value, float(low), float(high)
