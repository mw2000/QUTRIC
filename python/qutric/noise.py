"""Noise models. `docs/noise.md` states the assumptions and limits of each one."""

from dataclasses import dataclass, fields


class _Probabilities:
    """Rejects any field outside [0, 1], including NaN."""

    def __post_init__(self) -> None:
        for field in fields(self):
            value = getattr(self, field.name)
            if not 0 <= value <= 1:
                raise ValueError(f"{field.name} must be a probability, got {value}")


@dataclass(frozen=True, kw_only=True)
class DataNoise(_Probabilities):
    """Independent errors on every data qubit before every round of stabilizer measurement.

    The channels are applied one after another, in field order.
    """

    bit_flip: float = 0.0
    """Probability of X."""
    phase_flip: float = 0.0
    """Probability of Z."""
    depolarizing: float = 0.0
    """Total probability of X, Y or Z, each a third. Each sector sees two thirds of it."""
    erasure: float = 0.0
    """Probability that a qubit is replaced by a maximally mixed one at a known location."""


@dataclass(frozen=True, kw_only=True)
class CircuitNoise(_Probabilities):
    """Errors on the operations of the ancilla-based extraction circuit."""

    single_qubit_gate: float = 0.0
    """Depolarizing strength after each Hadamard."""
    two_qubit_gate: float = 0.0
    """Probability of one of the 15 non-identity Pauli pairs after each CNOT, all equal."""
    measurement: float = 0.0
    """Probability that an ancilla outcome is reported wrongly."""
    reset: float = 0.0
    """Probability that an ancilla is prepared in the orthogonal state."""
    idle: float = 0.0
    """Depolarizing strength on each data qubit, once during reset and once during measurement."""
