# QUTRIC

QUTRIC is a research library for union-find decoding of the toric code. Python builds the circuits, runs the experiments and holds a readable reference decoder. Rust holds the fast decoder.

## Status

| Part | State |
| --- | --- |
| Toric lattice, stabilizers, logical operators, space-time graph | Done, checked over GF(2) |
| Stim circuits for code-capacity, phenomenological and circuit-level noise | Done, every single fault checked against the lattice in the first two |
| [Python reference decoder](docs/reference-decoder.md), with uniform and weighted growth | Done, checked by the [simulator](simulations/), [fuzzer](fuzz/) and [end-to-end tests](tests/e2e/) |
| [Rust decoder](crates/qutric-decoder/README.md) and Python bindings | Done, checked by the same suite. Its corrections match the reference decoder's bit for bit |
| [Threshold study](experiments/README.md) against minimum-weight perfect matching | Done. The published union-find thresholds [do not reproduce exactly](#thresholds) |
| [Benchmarks](benchmarks/README.md) | Done. The Rust decoder is [faster but less accurate](#speed) than PyMatching |

## Thresholds

**All our union-find thresholds are higher than the published ones.** This is not a reproduction of [Delfosse and Nickerson](https://arxiv.org/abs/1709.06218). Our fit recovers their thresholds from their own plotted points, so the gap comes from the decoders or simulations, not from the fit.

**The published runs probably kept duplicate roots in the list of growing clusters**, which makes some clusters grow too fast. The paper's printed algorithm removes the duplicates, and so do our decoders. This is an inference, because we cannot see the authors' code. A simulated decoder that keeps the duplicates [comes close to the published curves](docs/research.md#duplicate-roots-would-explain-most-of-the-gap) for both growth rules. It does not explain everything: uniform growth with noisy rounds still differs by more than sampling error.

| Decoder and noise | Threshold | Full range | Published |
| --- | --- | --- | --- |
| Weighted growth, perfect measurement | 10.00% | 9.96% to 10.02% | 9.9% |
| Weighted growth counting edges, perfect measurement | 9.99% | 9.96% to 10.02% | 9.9% |
| Uniform growth, perfect measurement | 9.73% | 9.70% to 9.77% | 9.2% |
| Matching, perfect measurement | 10.31% | 10.24% to 10.35% | 10.3% |
| Weighted growth, L noisy rounds, periodic time | 2.66% | 2.65% to 2.66% | 2.6% |
| Weighted growth counting edges, L noisy rounds, periodic time | 2.64% | 2.63% to 2.64% | 2.6% |
| Weighted growth, L noisy rounds, perfect final round | 2.67% | 2.63% to 2.68% | not stated |
| Weighted growth counting edges, L noisy rounds, perfect final round | 2.65% | 2.61% to 2.67% | not stated |
| Uniform growth, L noisy rounds, periodic time | 2.51% | 2.51% to 2.52% | 2.4% |
| Uniform growth, L noisy rounds, perfect final round | 2.53% | 2.48% to 2.55% | not stated |
| Matching, L noisy rounds, perfect final round | 2.95% | 2.87% to 2.99% | 2.9% |

The full range covers sampling error and the choice of fit. With noisy rounds, the weighted rows use lattices up to L = 26 and the others up to L = 18.

**Treat every threshold with a perfect final round as an upper estimate**, because the curves still cross at lower error rates as the lattices grow. The weighted estimates with periodic time have settled: their crossings barely move beyond L = 14. All weighted fits with noisy rounds are poor over the full range of p, but narrower ranges give the same periodic thresholds.

"Counting edges" measures a cluster's boundary in edges instead of vertices. The paper does not say which it uses. Counting edges fits its points better but [closes only part of the gap](experiments/README.md#counting-boundary-edges-closes-only-part-of-the-weighted-gap). Our default counts vertices, which fails slightly less often.

![Failure rates of weighted growth in QUTRIC and in the paper](experiments/figures/published-comparison.svg)

These choices define the numbers:

- Z errors are independent with probability p, and only that sector is decoded. These are not depolarizing thresholds.
- In noisy rounds, each measurement outcome flips with probability q = p.
- With a perfect final round, data errors also occur just before that round.
- A shot fails when either logical qubit flips.
- Weighted growth breaks ties by [our own rule](docs/reference-decoder.md#ties-decide-whether-weighted-growth-helps), because the paper gives none.

The method, raw data and seeds are in [experiments/](experiments/README.md).

## Speed

**With weighted growth, the Rust decoders are faster than PyMatching on all 16 workloads, but they fail more often.** They are 1.5x to 3.0x faster when both return the full correction, and 1.8x to 2.9x faster when both return only the logical flips. One full-correction gain, at L = 17 and p = 0.1%, is within noise.

This is the L = 17, p = 5% workload with perfect measurement, decoding both sectors:

| Decoder | Returns | Time per shot | Logical failures in the same 10,000 shots |
| --- | --- | --- | --- |
| Rust union-find, weighted growth | Full correction | 15.75 µs | 29 |
| Rust union-find, uniform growth | Full correction | 15.65 µs | 33 |
| PyMatching | Full correction | 32.41 µs | 11 |
| Rust union-find, weighted growth | Logical flips only | 11.07 µs | 29 |
| PyMatching | Logical flips only | 26.68 µs | 11 |

`LogicalUnionFindDecoder` returns only the logical flips. It [gives the same flips as the full decoder](docs/research.md#idea-3-measured-logical-flips-without-peeling), so it fails on exactly the same shots. On this workload the weighted Python reference takes 1.60 ms per shot.

![Decoding time by distance and error rate](benchmarks/results/2026-12-24-4bda5c5/scaling.png)

Times are medians per shot in large batches, on one CPU of a shared virtual machine (Intel Xeon, 2.60 GHz), all from one run at commit `4bda5c5`. The machine has no hardware counters, so cache misses were not measured. The [full tables](benchmarks/results/2026-12-24-4bda5c5/summary.md) include every workload, latency percentiles, memory and Fusion Blossom.

An earlier change, growing all defects in one first pass, made the Rust decoder [1.2x to 1.6x faster on most workloads](docs/research.md#result-the-first-round-in-one-pass) without changing its corrections.

## Install

You need [uv](https://docs.astral.sh/uv/) and a C linker. The setup script installs the pinned Rust toolchain through rustup if it is missing, then builds the package.

```sh
git clone https://github.com/mw2000/QUTRIC && cd QUTRIC
.agents/setup
uv run pytest
```

## Use

Decode a batch with the Rust union-find decoder:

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

`growth` is `"weighted"`, `"uniform"` or `"weighted-edges"`, which measures a cluster's boundary in [edges instead of nodes](docs/reference-decoder.md#how-weighted-edges-counts-edges). `decode` takes one syndrome, and both methods accept erased qubits. `qutric.reference.ReferenceDecoder` is the Python counterpart. For any other graph, such as one sector of `space_time_edges`, use `GraphUnionFindDecoder(node_count, edges)`. `LogicalUnionFindDecoder(node_count, edges, logicals)` also works on any graph. The full interface is in [_native.pyi](python/qutric/_native.pyi).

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

## Check the decoders

The simulator and the fuzzer decode random cases with both decoders. They require identical corrections that explain the syndrome. Cases include erasures and repeated noisy measurement.

```sh
uv run python -m simulations --target rust-vs-reference --seed 100000 --seconds 240
uv run python -m fuzz --target rust-vs-reference --seed 100000 --seconds 240
```

## Documentation

- [Conventions](docs/conventions.md): numbering, signs and array layouts
- [Reference decoder](docs/reference-decoder.md): the algorithm, its open choices and its evidence
- [Noise models](docs/noise.md): assumptions and limits of each model
- [Research foundations](docs/research.md): what the published thresholds assume, which paper each part follows, the first optimization's result, and candidates for the next
- [Threshold experiments](experiments/README.md): method, caveats and how to rerun them
- [Plan](docs/plan.md): order of work, and the audit of the 2023 prototype
- [AGENTS.md](AGENTS.md): engineering rules and commands

## Limitations

- Only the square toric code with periodic boundaries is supported, for distances 2 to 1024.
- The sectors are decoded separately, which ignores the correlation that Y errors create.
- The reference decoder is written to be read, not to be fast.
- Both union-find decoders give every edge the same weight. They accept circuit-level graphs, but treat every fault as equally likely. "Weighted growth" means that the cluster with the smallest boundary grows first, as in section 5 of [arXiv:1709.06218](https://arxiv.org/abs/1709.06218).
- Open boundaries are not supported: every edge joins two nodes, and a space-time graph must end with a perfect measurement round or be periodic in time.
- Each Rust decoder uses one thread. General graphs may have up to 2²⁴ nodes and 2²⁶ edges.
- Crosstalk, leakage and coherent errors are not modeled.

## Contributors

Mihir Wadekar, Mohammad Alam, Isaac Kim.
