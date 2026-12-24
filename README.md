# QUTRIC

QUTRIC is a research library for decoding the [toric code](https://arxiv.org/abs/quant-ph/9707021) with [union-find](https://arxiv.org/abs/1709.06218), written in Rust with a Python interface.

It builds noisy circuits with [Stim](https://github.com/quantumlib/Stim), and checks its Rust decoders against a readable Python reference. The Rust decoders are 1.5x to 3.0x faster than [PyMatching](https://github.com/oscarhiggott/PyMatching) at returning a full correction, but PyMatching is still more accurate: at L = 17 and p = 5%, it failed on 11 of 10,000 shots and union-find on 29. The goal now is to close that gap and stay faster.

![Decoding time of each decoder by distance and error rate](benchmarks/results/2026-12-24-4bda5c5/scaling.png)

The [benchmarks](benchmarks/README.md) have every timing, and one of the speedups is within noise. Our union-find [thresholds](experiments/README.md) are not a reproduction of the paper's: all of ours are higher. The published runs [probably grew some clusters twice per round](docs/research.md#duplicate-roots-would-explain-most-of-the-gap), which is an inference, because we cannot see their code.

You can [report bugs and suggest ideas](https://github.com/mw2000/QUTRIC/issues) here on GitHub.

#### Building

QUTRIC needs [uv](https://docs.astral.sh/uv/) and a C linker. The setup script installs the pinned Rust toolchain if it is missing:

```bash
git clone https://github.com/mw2000/QUTRIC.git
cd QUTRIC
.agents/setup
```

Then decode a batch of samples with `uv run python`:

```python
from qutric import ToricCode, UnionFindDecoder
from qutric.circuits import code_capacity
from qutric.noise import DataNoise

code = ToricCode(distance=5)
samples = code_capacity(code, DataNoise(depolarizing=0.05)).sample(shots=1000, seed=1)
syndromes = samples.syndromes[:, 0]

corrections = UnionFindDecoder(distance=5, growth="weighted").decode_batch(syndromes)
assert (code.syndrome(corrections) == syndromes).all()
failures = (code.logical_flips(corrections) != samples.logical_flips).any(axis=1).sum()
print(f"{failures} logical failures in 1000 shots")
```

[docs/usage.md](docs/usage.md) covers the other decoders, circuit-level noise and the limits. [docs/conventions.md](docs/conventions.md) defines the array layouts.

#### Testing

A seeded simulator, a fuzzer and an end-to-end suite check that every correction explains its syndrome, and that Rust and Python agree bit for bit:

```bash
uv run pytest
uv run python -m simulations --target rust-vs-reference --seed 100000 --seconds 240
uv run python -m fuzz --target rust-vs-reference --seed 100000 --seconds 240
```

#### Contributors

Mihir Wadekar, Mohammad Alam and Isaac Kim.

#### License

None yet.
