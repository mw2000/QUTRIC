# Implementation plan for the qubit version

This plan is finished and covers qubits only. QUTRIC's goal is now a [qutrit](qutrit-conventions.md) decoder, built beside this version.

The qubit version decodes the toric code with union-find. Python builds circuits, holds the readable reference decoder and runs experiments. Rust holds the fast decoder. Each milestone must show correctness before the next relies on it.

**Steps 1 to 8 are done.** PyMatching is still more accurate. Judge a change on both: compare logical failures on the same shots, and time both decoders in the same benchmark run.

## Order of work

| Step | Result | Evidence that it is correct |
| --- | --- | --- |
| 1. Skeleton | uv, maturin and Cargo build one package | A clean checkout builds with `.agents/setup` |
| 2. Lattice | Stabilizers, logicals, sector graphs, space-time graph | GF(2) rank, commutation and pairing; exhaustive homology for L = 2 and 3 |
| 3. Circuits and noise | Stim circuits for code-capacity, phenomenological and circuit-level noise | Every Stim error mechanism matches the lattice's own syndrome and logical flips |
| 4. Reference decoder | Delfosse–Nickerson growth, merging and peeling in Python | Zero residual syndrome on seeded and exhaustive inputs; comparison with matching |
| 5. Threshold study | Logical error curves and thresholds beside MWPM | Confidence intervals and the paper's exact noise model |
| 6. Rust decoder | The same algorithm without hot-path allocation | Differential runs against the reference |
| 7. Benchmarks and verification | Repeatable timings, simulation, fuzzing | Committed scripts, seeds and raw results |
| 8. One new optimization | A measured improvement | Hypothesis, baseline and result |

## What the 2023 files got wrong

These findings come from running the files at commit `b39d74f`. The files are removed; Git history keeps them.

| File | Finding | Replacement |
| --- | --- | --- |
| `QECWrapper.py` | The logical observable was the support of plaquette 0 or vertex 0. That is a stabilizer, so the plotted "logical error rate" never measured a logical error | Noncontractible Z₁, Z₂, X₁ and X₂ |
| `QECWrapper.py` | It measured only one stabilizer type per circuit, and had no measurement or reset errors | Both types in every round, with explicit noise parameters |
| `QECWrappernew.py` | Coordinates at -1 were clamped to 0 instead of wrapping. On a 3×3 torus every vertex had at most two qubits, and 16 pairs of stabilizers anticommuted | Modular arithmetic in `lattice.py` |
| `QECWrappernew.py` | Distances ignored the periodic boundary: opposite corners of a 5×5 torus were 18 apart, not 2 | Decoders use graph adjacency, which wraps |
| `QECWrappernew.py` | It matched errored qubits, which a decoder cannot see, instead of defects | Defects from measured syndromes |
| `QECWrappernew.py` | Bipartite assignment stood in for perfect matching. It can return a 3-cycle, which pairs nothing | PyMatching as the MWPM baseline |
| `example_circuit.py` | It called a 2×2 toric code four qubits with weight-3 checks. That code needs 8 qubits and weight-4 checks, and X and Z checks sharing three qubits anticommute | `circuits.py` |
| `requirements.txt` | It pinned Stim and SciPy but missed five imported packages | `pyproject.toml` and `uv.lock` |

The two wrappers were near copies of each other. The stabilizers in `QECWrapper.py` did commute, so its lattice was sound; only its observable and noise were wrong.
