# QUTRIC

QUTRIC is a research library for decoding the qutrit [toric code](https://arxiv.org/abs/quant-ph/9707021) with [union-find](https://arxiv.org/abs/1709.06218), written in Rust with a Python interface. A qutrit has three levels where a qubit has two, so its errors add modulo 3 and carry a sign. The goal is a decoder that is fast and accurate next to the [existing qutrit decoders](docs/qutrit-research.md). Slower union-find decoders for qutrits exist, but we found no fast one, and no threshold that others have published for one on the toric code.

**The qutrit decoder is faster than every other author's decoder we timed, and three slower methods are more accurate:**

- **BP+OSD**, in the Rust code of [qutrit-depth5-qldpc](https://github.com/Andyi955/qutrit-depth5-qldpc), takes 98 to 1,410 times as long. With perfect measurement at p = 5%, it failed 408 times in 400,000 shots at L = 9 and ours 1,870 times, and the gap widens with size.
- **Matching-based clustering**, which we [wrote from its paper](benchmarks/baselines/README.md) and did not optimize, takes 5 to 835 times as long. Near the thresholds it fails 9% to 25% less often with perfect measurement and 19% to 32% less often with noisy measurement.
- **Exact minimum weight**, the dashed line below, takes 25,000 to 180,000 times as long, so we ran it only on small lattices.

![Failure rate against decoding time of each qutrit decoder](experiments/qutrit/authors/results/tradeoff.png)

We also ran other public decoders in [their authors' own code](experiments/qutrit/authors/README.md). From L = 5 up, ours fails less often than the union-find, clustering and fusion ones. With perfect measurement at L = 3 and 4, qLDPC's union-find fails 3% to 21% less often than ours at p = 1% to 13%, because it returns the lightest of several corrections and ours computes only one. With noisy measurement ours fails less often from L = 3. Those decoders are written in Python or TypeScript, which explains much of their time: our Python version is only 1.2 to 3.2 times as fast as qLDPC's union-find.

Our own version of the plain clustering decoder, also written from its papers, is close in speed. It takes 1.04x to 2.04x as long in our [benchmarks](benchmarks/README.md#qutrit-decoders), where ours has the lower median time in all 21 workloads. In four of them the repeats overlap, so those are not clear wins. It fails about as often as ours on small lattices, and more often on large ones.

**The threshold of our union-find decoder is 12.12% with perfect measurement and 3.21% with noisy measurement.** Below that error rate, larger codes fail less often. The [experiments](experiments/qutrit/README.md) have every run.

| Decoder | Perfect measurement | Noisy measurement |
| --- | --- | --- |
| Union-find | 12.12%, fits from 12.10% to 12.13% | 3.21%, fits from 3.13% to 3.23% |
| Clustering, our version | about 11.2% on the largest lattices | 2.81%, fits from 2.63% to 2.86% |

The clustering paper's plot shows about 11.86% with perfect measurement, and we cannot explain the difference. Other methods do better: published thresholds go [up to 15.3%](docs/qutrit-research.md#perfect-measurement), for minimum weight. Noisy runs have measurement errors at the same p, L noisy rounds and then a perfect one.

All of these results are for independent noise in one sector, where p is the total chance of an error on an edge. The decoder also handles erasures and repeated noisy measurements, and returns the same corrections as a readable Python [reference](docs/qutrit-decoder.md).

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
