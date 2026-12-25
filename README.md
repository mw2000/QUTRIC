# QUTRIC

QUTRIC is a research library for decoding the qutrit [toric code](https://arxiv.org/abs/quant-ph/9707021) with [union-find](https://arxiv.org/abs/1709.06218), written in Rust with a Python interface. A qutrit has three levels where a qubit has two, so its errors add modulo 3 and carry a sign. The goal is a decoder that is fast and accurate next to the [existing qutrit decoders](docs/qutrit-research.md). Slower union-find decoders for qutrits exist, but we found no fast one, and no published threshold for one on the toric code.

**The qutrit decoder is about as fast as the fastest decoder we compared it with, and not faster.** It runs in Rust, handles erasures and repeated noisy measurements, and returns the same corrections as a readable Python [reference](docs/qutrit-decoder.md). How often it fails next to the others is [still being measured](experiments/qutrit/README.md), so these times are only half of the comparison:

![Decoding time of each qutrit decoder by distance](benchmarks/results/qutrit-full/qutrit-times.png)

`qutrit-rust` is our union-find decoder, and `qutrit-rust-logicals` is the same decoder returning only the logical outcome. The other two are published decoders that had no public code, so we [wrote them from their papers](benchmarks/baselines/README.md). The clustering decoder takes 0.74x to 1.29x as long as `qutrit-rust` and is faster in 11 of 15 workloads. The matching-based one takes at least 3.5x as long, but we did not optimize it. The [benchmarks](benchmarks/README.md#qutrit-decoders) have every timing, including two slower decoders.

**Every threshold we have published for our own decoders is for qubits**, from the finished qubit version that the qutrit one is built beside. The [benchmarks](benchmarks/README.md#results) and [experiments](experiments/README.md) pages hold the qubit results, and none of those numbers carry over to qutrits.

You can [report bugs and suggest ideas](https://github.com/mw2000/QUTRIC/issues) here on GitHub.

#### Building

QUTRIC needs [uv](https://docs.astral.sh/uv/) and a C linker. The setup script installs the pinned Rust toolchain if it is missing:

```bash
git clone https://github.com/mw2000/QUTRIC.git
cd QUTRIC
.agents/setup
```

Then sample and decode qutrit errors with `uv run python`:

```python
from qutric.qutrit import QutritDataNoise, QutritToricCode, sample_memory
from qutric.qutrit.decoders import QutritUnionFindDecoder

code = QutritToricCode(distance=5)
samples = sample_memory(code, QutritDataNoise(depolarizing=0.05), shots=1000, seed=1)
syndromes = samples.syndromes[:, 0]

corrections = QutritUnionFindDecoder(distance=5).decode_batch(syndromes)
assert (code.syndrome(corrections) == syndromes).all()
failures = (code.logical_shifts(corrections) != samples.logical_shifts).any(axis=1).sum()
print(f"{failures} logical failures in 1000 shots")
```

[docs/qutrit-conventions.md](docs/qutrit-conventions.md) defines the signs, array layouts and noise models, and [docs/qutrit-decoder.md](docs/qutrit-decoder.md) covers noisy measurements and the decoder's rules. For qubits, [docs/usage.md](docs/usage.md) shows how to decode, and [docs/conventions.md](docs/conventions.md) defines the layouts.

#### Testing

The tests check the qutrit code with GF(3) matrices and state vectors, the reference decoder against a slow model that applies the same rules from scratch, and the Rust decoder against the reference. For the qubit decoders, a seeded simulator, a fuzzer and an end-to-end suite check that every correction explains its syndrome, and that Rust and Python agree bit for bit:

```bash
uv run pytest
uv run python -m simulations --target rust-vs-reference --seed 100000 --seconds 240
uv run python -m fuzz --target rust-vs-reference --seed 100000 --seconds 240
```

#### Contributors

Mihir Wadekar, Mohammad Alam and Isaac Kim.

#### License

None yet.
