# QUTRIC

QUTRIC is a research library for decoding the qutrit [toric code](https://arxiv.org/abs/quant-ph/9707021) with [union-find](https://arxiv.org/abs/1709.06218), written in Rust with a Python interface. A qutrit has three levels where a qubit has two, so its errors add modulo 3 and carry a sign. The goal is a decoder that is fast and accurate next to the existing qutrit decoders.

**The qutrit decoder is in progress.** The qutrit lattice and noise sampling work today, with erasures and repeated noisy measurements, and nothing decodes them yet. **Every published result here is for qubits**, from the finished qubit version that the qutrit one is built beside. This picture is one of them:

![Decoding time of each qubit decoder by distance and error rate](benchmarks/results/2026-12-24-4bda5c5/scaling.png)

On qubits, the Rust decoders are 1.5x to 3.0x faster than [PyMatching](https://github.com/oscarhiggott/PyMatching) at returning a full correction, but PyMatching is more accurate: at L = 17 and p = 5%, it failed on 11 of 10,000 shots and union-find on 29. The [benchmarks](benchmarks/README.md) have every timing, and the [experiments](experiments/README.md) have the thresholds. None of these numbers carry over to qutrits.

You can [report bugs and suggest ideas](https://github.com/mw2000/QUTRIC/issues) here on GitHub.

#### Building

QUTRIC needs [uv](https://docs.astral.sh/uv/) and a C linker. The setup script installs the pinned Rust toolchain if it is missing:

```bash
git clone https://github.com/mw2000/QUTRIC.git
cd QUTRIC
.agents/setup
```

Then sample qutrit syndromes with `uv run python`:

```python
from qutric.qutrit import QutritDataNoise, QutritToricCode, sample_memory

code = QutritToricCode(distance=5)
noise = QutritDataNoise(depolarizing=0.05)
samples = sample_memory(code, noise, measurement=0.01, noisy_rounds=5, shots=1000, seed=1)
print(samples.syndromes.shape)  # (1000, 6, 50): shots, detector layers, checks
```

[docs/qutrit-conventions.md](docs/qutrit-conventions.md) defines the signs, array layouts and noise models. For qubits, [docs/usage.md](docs/usage.md) shows how to decode, and [docs/conventions.md](docs/conventions.md) defines the layouts.

#### Testing

The tests check the qutrit code with GF(3) matrices and state vectors. For the qubit decoders, a seeded simulator, a fuzzer and an end-to-end suite check that every correction explains its syndrome, and that Rust and Python agree bit for bit:

```bash
uv run pytest
uv run python -m simulations --target rust-vs-reference --seed 100000 --seconds 240
uv run python -m fuzz --target rust-vs-reference --seed 100000 --seconds 240
```

#### Contributors

Mihir Wadekar, Mohammad Alam and Isaac Kim.

#### License

None yet.
