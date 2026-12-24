# Noise models

`python/qutric/noise.py` holds the parameters and `python/qutric/circuits.py` builds the Stim circuits. **A threshold belongs to one noise model and one decoder.** Never compare thresholds across the three phases below as if they measured the same thing.

## Every experiment has the same frame

1. A noiseless measurement of all stabilizers prepares a code state.
2. Noisy rounds follow, `noisy_rounds` of them.
3. One perfect round ends the experiment, so there are `noisy_rounds + 1` detector layers.

Two noiseless reference qubits let one shot report flips of all four logical operators, although Z_i and X_i anticommute: the circuit measures Z_i Z_ref,i and X_i X_ref,i, which commute. A real device could not do this. It is a simulation device that avoids running separate X and Z experiments.

`MemoryExperiment.sample(shots, seed)` returns `syndromes` of shape `(shots, layers, 2L²)` with stars first in each layer, `logical_flips` of shape `(shots, 4)`, and `erasures` of shape `(shots, layers, 2L²)` or `None`. For one sector, `syndromes[:, :, :L²]` or `syndromes[:, :, L²:]` flattened over its last two axes follows the space-time node numbering in [conventions.md](conventions.md).

A decoder's correction succeeds when `code.logical_flips(correction)` equals the sampled `logical_flips`. First check that its syndrome equals the XOR of `syndromes` over the layers.

## Phase 1: code capacity

`code_capacity(code, DataNoise(...))` applies data noise once and measures perfectly.

| Parameter | Channel | Marginal rate in each sector |
| --- | --- | --- |
| `bit_flip` = p | X with probability p | p for X errors |
| `phase_flip` = p | Z with probability p | p for Z errors |
| `depolarizing` = p | X, Y or Z, each with probability p/3 | 2p/3 for X errors and for Z errors |
| `erasure` = p | The qubit is replaced by a maximally mixed one, and its location is reported | 1/2 on erased qubits |

Parameters combine: the channels act one after another. Setting `bit_flip` and `phase_flip` together gives independent X and Z errors, so Y appears with the product probability.

This model leaves out measurement errors, so its thresholds are the highest of the three.

## Phase 2: phenomenological

`phenomenological(code, DataNoise(...), measurement=q, noisy_rounds=T)` applies data noise before each of the T + 1 rounds and reports each stabilizer outcome wrongly with probability q in the first T. Its single faults are exactly the edges of the space-time graph. With `noisy_rounds=0` it is the code-capacity model.

The data errors before the final perfect round count, because Delfosse and Nickerson place them between consecutive rounds. Leaving them out would change logical error rates at finite size, so state this choice with any result.

This model leaves out correlations that a real extraction circuit creates between data and measurement errors.

## Phase 3: circuit level

`circuit_level(code, CircuitNoise(...), noisy_rounds=T)` measures each stabilizer with its own ancilla: reset, Hadamard on star ancillas, four CNOT steps in the order north, west, east, south, Hadamard, measurement.

| Parameter | Where it acts |
| --- | --- |
| `reset` | X after each ancilla reset |
| `single_qubit_gate` | Depolarizing after each Hadamard |
| `two_qubit_gate` | One of 15 Pauli pairs after each CNOT |
| `measurement` | The reported outcome only. The next reset discards the ancilla state |
| `idle` | Depolarizing on each data qubit during reset and during measurement |

Data qubits are busy in all four CNOT steps, so they idle only at the ends of a round. The two Hadamard steps carry no idle noise. Crosstalk, leakage, and coherent errors are not modeled.

To use the model of Huang, Newman and Brown ([arXiv:2004.04693](https://arxiv.org/abs/2004.04693)), which prepares and measures star ancillas directly in the X basis, set `two_qubit_gate = idle = p`, `reset = measurement = 2p/3`, and `single_qubit_gate = 0`.

One fault can cause up to two defects in each sector, including diagonal pairs that join different qubits and layers. The plain space-time graph has no such diagonal edges. Take the edges and weights from `circuit.detector_error_model(decompose_errors=True)`.

## What the first decoders ignore

- **Y errors.** Decoding the sectors separately throws away the correlation between X and Z parts. This costs accuracy under depolarizing and circuit-level noise. It costs nothing when X and Z errors are independent.
- **Erasure in a detector error model.** Stim reports erasures as extra detectors, which a matching decoder built directly from the model cannot use as locations. Pass `erasures` to the decoder instead.

## Replaying samples

A Stim seed gives the same samples only for the same Stim version, SIMD width and shot count. Record all of them. Store the samples when a failure must replay on another machine.
