# QUTRIC

QUTRIC is a research library for union-find decoding of the toric code. Python builds the circuits, runs the experiments and holds a readable reference decoder. Rust holds the fast decoder.

## Status

| Part | State |
| --- | --- |
| Toric lattice, stabilizers, logical operators, space-time graph | Done, checked over GF(2) |
| Stim circuits for code-capacity, phenomenological and circuit-level noise | Done, every single fault checked against the lattice in the first two |
| Python reference decoder, with uniform and weighted growth | Done, checked by the [simulator](simulations/), [fuzzer](fuzz/) and [end-to-end tests](tests/e2e/) |
| Rust decoder and Python bindings | In progress |
| Threshold study against minimum-weight perfect matching | In progress. No threshold is claimed yet |
| Benchmarks | Suite in [benchmarks/](benchmarks/README.md). No union-find result yet |

## Install

You need [uv](https://docs.astral.sh/uv/) and a C linker. The setup script installs the pinned Rust toolchain through rustup if it is missing, then builds the package.

```sh
git clone https://github.com/mw2000/QUTRIC && cd QUTRIC
.agents/setup
uv run pytest
```

## Use

Sample a circuit-level memory experiment and decode it with matching:

```python
import pymatching
from qutric import ToricCode
from qutric.circuits import circuit_level
from qutric.noise import CircuitNoise

code = ToricCode(distance=6)
noise = CircuitNoise(two_qubit_gate=0.004, measurement=0.004, reset=0.004)
experiment = circuit_level(code, noise, noisy_rounds=6)
samples = experiment.sample(shots=2000, seed=1)

model = experiment.circuit.detector_error_model(decompose_errors=True)
matching = pymatching.Matching.from_detector_error_model(model)
predicted = matching.decode_batch(samples.syndromes.reshape(2000, -1))
failures = (predicted != samples.logical_flips).any(axis=1).sum()
print(f"{failures} logical failures in 2000 shots")
```

## Documentation

- [Conventions](docs/conventions.md): numbering, signs and array layouts
- [Noise models](docs/noise.md): assumptions and limits of each model
- [Research foundations](docs/research.md): what the published thresholds assume
- [Plan](docs/plan.md): order of work, and the audit of the 2023 prototype
- [AGENTS.md](AGENTS.md): engineering rules and commands

## Limitations

- Only the square toric code with periodic boundaries is supported, for distances 2 to 1024.
- The sectors are decoded separately, which ignores the correlation that Y errors create.
- Crosstalk, leakage and coherent errors are not modeled.

## Contributors

Mihir Wadekar, Mohammad Alam, Isaac Kim.
