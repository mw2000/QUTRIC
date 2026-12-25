# QUTRIC

QUTRIC is a research library for decoding the qutrit [toric code](https://arxiv.org/abs/quant-ph/9707021) with [union-find](https://arxiv.org/abs/1709.06218), written in Rust with a Python interface. A qutrit has three levels where a qubit has two, so its errors add modulo 3 and carry a sign. The goal is a decoder that is fast and accurate next to the [existing qutrit decoders](docs/qutrit-research.md). Slower union-find decoders for qutrits exist, but we found no fast one, and no threshold that others have published for one on the toric code.

**The qutrit decoder is the fastest one we timed, by a small margin.** It runs in Rust, handles erasures and repeated noisy measurements, and returns the same corrections as a readable Python [reference](docs/qutrit-decoder.md).

![Decoding time of each qutrit decoder by distance](benchmarks/results/qutrit-full/qutrit-times.png)

`qutrit-rust` is our union-find decoder, and `qutrit-rust-logicals` is the same decoder returning only the logical outcome. The next fastest, a published clustering decoder, takes 1.15x to 1.74x as long. **We [wrote both of the other decoders in the picture](benchmarks/baselines/README.md) from their papers**, so this compares our programs and not the authors' code. Other authors' public decoders, one of them compiled, are not in these timings, except for qLDPC's. The slowest 1% of single calls do not separate union-find from clustering.

Union-find also failed less often than clustering in the two hardest workloads, out of the same 10,000 shots: 901 times against 1,186 at L = 17 and p = 10%, and 611 against 833 at L = 9 and p = 3% with noisy measurements. On the smallest lattice the much slower matching-based decoder was more accurate: it failed 78 times and union-find 157 at L = 3 and p = 1% with noisy measurements. The [benchmarks](benchmarks/README.md#qutrit-decoders) have every timing, including two slower decoders.

**With perfect measurement, the threshold of our union-find decoder is 12.12%**: below that error rate, larger codes fail less often. The range over our fits is 12.10% to 12.13%. Our version of the clustering decoder reaches 11.12%, but its paper's plot shows about 11.86%, so the lead over the published decoder is about 0.26 points and not a full point. Other methods do better: published thresholds go [up to 15.3%](docs/qutrit-research.md#perfect-measurement), for minimum weight, which is far slower. All of these are for independent noise in one sector, where p is the total chance of an error on an edge. The threshold with noisy measurement is not settled, and the [experiments](experiments/qutrit/README.md) are still running.

The repository also holds the finished qubit version that the qutrit one is built beside. Its [benchmarks](benchmarks/README.md#results) and [thresholds](experiments/README.md) do not carry over to qutrits.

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
