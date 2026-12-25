"""Seeded sampling of qutrit errors and syndromes. `docs/qutrit-conventions.md` defines each rate.

Stim only handles qubits, so the errors are drawn with NumPy and pushed through the lattice.
"""

from dataclasses import dataclass, fields

import numpy as np

from qutric.lattice import Bits
from qutric.qutrit.lattice import QutritToricCode, Trits

SHIFTS = 2
"""Nonzero powers of one operator: 1 and 2."""

PAULIS = 9
"""Pairs of powers of X and Z on one qutrit, identity included."""


@dataclass(frozen=True, kw_only=True)
class QutritDataNoise:
    """Independent errors on every data qutrit before every round of measurement.

    Channels combine: their powers add modulo 3. Independent noise of rate p is
    `QutritDataNoise(x_error=p, z_error=p)`.
    """

    x_error: float = 0.0
    """Total probability of X or X², half each."""
    z_error: float = 0.0
    """Total probability of Z or Z², half each."""
    depolarizing: float = 0.0
    """Total probability of the 8 non-identity errors, an eighth each."""
    erasure: float = 0.0
    """Probability that a qutrit is replaced by a maximally mixed one at a known location."""

    def __post_init__(self) -> None:
        for field in fields(self):
            _check_probability(field.name, getattr(self, field.name))


@dataclass(frozen=True, eq=False)
class QutritSamples:
    """A batch of shots, all uint8. A decoder may see only `syndromes` and `erasures`."""

    syndromes: Trits
    """Shape (shots, layers, 2L²): star detectors, then plaquette detectors, in each layer."""
    logical_shifts: Trits
    """Shape (shots, 4): the true shifts of Z₁, Z₂, X₁ and X₂ over the whole experiment."""
    erasures: Bits | None
    """Shape (shots, layers, 2L²): qutrits erased just before each layer. None without erasure."""
    data_errors: Trits
    """Shape (shots, layers, 4L²): the X, then Z powers that struck just before each layer."""
    measurement_errors: Trits
    """Shape (shots, layers - 1, 2L²): how far each noisy round's charges were reported too high."""


def sample_memory(
    code: QutritToricCode,
    noise: QutritDataNoise,
    *,
    shots: int,
    seed: int,
    measurement: float = 0.0,
    noisy_rounds: int = 0,
) -> QutritSamples:
    """Data errors before each of `noisy_rounds + 1` rounds, the last of which is perfect.

    In the other rounds each check outcome shifts by 1 or 2 with total probability `measurement`.
    With `noisy_rounds=0` this is the code-capacity model. The same arguments and NumPy version
    replay the same samples. Changing `shots` changes every shot.
    """
    _check_probability("measurement", measurement)
    _check_integer("shots", shots, minimum=1)
    _check_integer("seed", seed, minimum=0)
    _check_integer("noisy_rounds", noisy_rounds, minimum=0)
    rng = np.random.default_rng(seed)
    layers, checks = noisy_rounds + 1, 2 * code.num_vertices
    syndromes = np.empty((shots, layers, checks), dtype=np.uint8)
    data_errors = np.empty((shots, layers, 2 * code.num_qutrits), dtype=np.uint8)
    measurement_errors = np.empty((shots, noisy_rounds, checks), dtype=np.uint8)
    erasures = np.empty((shots, layers, code.num_qutrits), dtype=np.uint8)

    accumulated = np.zeros((shots, 2 * code.num_qutrits), dtype=np.uint8)
    previous = np.zeros((shots, checks), dtype=np.uint8)
    # One layer at a time, because the random numbers take eight times the memory of the samples.
    for layer in range(layers):
        data_errors[:, layer], erasures[:, layer] = _data_errors(rng, noise, shots, code)
        accumulated = (accumulated + data_errors[:, layer]) % 3
        outcomes = code.syndrome(accumulated)
        if layer < noisy_rounds:
            shift = _nonzero_choice(rng, measurement, (shots, checks), SHIFTS)
            measurement_errors[:, layer] = shift
            outcomes = (outcomes + shift) % 3
        syndromes[:, layer] = (outcomes + 3 - previous) % 3  # +3 keeps uint8 from wrapping.
        previous = outcomes
    return QutritSamples(
        syndromes=syndromes,
        logical_shifts=code.logical_shifts(accumulated),
        erasures=erasures if noise.erasure > 0 else None,
        data_errors=data_errors,
        measurement_errors=measurement_errors,
    )


def _data_errors(
    rng: np.random.Generator, noise: QutritDataNoise, shots: int, code: QutritToricCode
) -> tuple[Trits, Bits]:
    """One round of errors `(shots, 4L²)`, and the qutrits erased in it `(shots, 2L²)`."""
    shape = (shots, code.num_qutrits)
    x_powers = _nonzero_choice(rng, noise.x_error, shape, SHIFTS)
    z_powers = _nonzero_choice(rng, noise.z_error, shape, SHIFTS)
    pauli = _nonzero_choice(rng, noise.depolarizing, shape, PAULIS - 1)
    # A uniform error on top of any other leaves the qutrit maximally mixed. The choices 1 to 9
    # stand for the pairs 1 to 8 and then 0, the identity, so 0 can mean "not erased".
    erased = _nonzero_choice(rng, noise.erasure, shape, PAULIS)
    mixed = erased % PAULIS
    x_powers = (x_powers + pauli // 3 + mixed // 3) % 3
    z_powers = (z_powers + pauli % 3 + mixed % 3) % 3
    return np.concatenate([x_powers, z_powers], axis=-1), (erased > 0).astype(np.uint8)


def _nonzero_choice(
    rng: np.random.Generator, probability: float, shape: tuple[int, ...], choices: int
) -> np.ndarray:
    """0, or with total chance `probability` one of 1 to `choices`, all equally likely."""
    assert choices >= 1
    if probability == 0:
        return np.zeros(shape, dtype=np.uint8)
    occurs = rng.random(shape) < probability
    return occurs * rng.integers(1, choices + 1, shape, dtype=np.uint8)


def _check_probability(name: str, value: float) -> None:
    if not 0 <= value <= 1:  # NaN fails this too.
        raise ValueError(f"{name} must be a probability, got {value}")


def _check_integer(name: str, value: int, *, minimum: int) -> None:
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{name} must be an int, got {type(value).__name__}")
    if value < minimum:
        raise ValueError(f"{name} must be at least {minimum}, got {value}")
