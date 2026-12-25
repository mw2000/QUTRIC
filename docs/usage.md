# Using the qubit decoders

This page covers qubits only. The qutrit decoder is in progress, and its lattice and sampling are in [qutrit-conventions.md](qutrit-conventions.md).

It covers the decoders, circuit-level sampling and what QUTRIC does not support. Array layouts are in [conventions.md](conventions.md), and the full interface of the Rust decoders is in [_native.pyi](../python/qutric/_native.pyi).

## Choose a decoder

| Decoder | Decodes | Returns |
| --- | --- | --- |
| `UnionFindDecoder(distance)` | The toric code, both sectors | The full correction |
| `GraphUnionFindDecoder(node_count, edges)` | Any graph, such as one sector of `space_time_edges` | One bit per edge |
| `LogicalUnionFindDecoder(node_count, edges, logicals)` | Any graph | Only the logical flips, in less time |
| `qutric.reference.ReferenceDecoder(distance)` | The toric code, both sectors | The full correction, from readable Python |

The first three run in Rust. `decode` takes one syndrome and `decode_batch` takes one per row. Both accept erasures.

`growth` sets which clusters grow first:

- `"weighted"`, the default, grows the cluster with the smallest boundary, counted in nodes.
- `"weighted-edges"` [counts the boundary in edges](reference-decoder.md#how-weighted-edges-counts-edges) instead.
- `"uniform"` grows all odd clusters together.

`forest` sets which edges of the grown clusters form the correction:

- `"search"`, the default, searches breadth-first through all grown edges.
- `"joining"` keeps only [the edges that joined two clusters](reference-decoder.md#two-forests).

## Sample circuit-level noise

This samples a memory experiment and decodes it with matching. [noise.md](noise.md) describes every noise model.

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

## Limits

- Only the square toric code with periodic boundaries is supported, for distances 2 to 1024.
- The sectors are decoded separately, which ignores the correlation that Y errors create.
- The reference decoder is written to be read, not to be fast.
- Both union-find decoders give every edge the same weight. They accept circuit-level graphs, but treat every fault as equally likely. "Weighted growth" is a growth order, from section 5 of [arXiv:1709.06218](https://arxiv.org/abs/1709.06218), and not a use of edge weights.
- Open boundaries are not supported: every edge joins two nodes, and a space-time graph must end with a perfect measurement round or be periodic in time.
- Each Rust decoder uses one thread. General graphs may have up to 2²⁴ nodes and 2²⁶ edges.
- Crosstalk, leakage and coherent errors are not modeled.
