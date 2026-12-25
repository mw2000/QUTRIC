# Qubit conventions

The qutrit code has its own [conventions](qutrit-conventions.md), with signs and directed edges.

This file is the source of truth for numbering, signs and array layouts. `python/qutric/lattice.py` implements it, and `tests/test_lattice.py` checks it against GF(2) parity-check matrices for L = 2, 3, 4, 5 and 8, exhaustively for L = 2 and 3.

## The lattice has 2L² edges, numbered by row and column

2 ≤ L ≤ 1024, and all row and column arithmetic is modulo L. At L = 2 some node pairs share two distinct edges, so identify edges by ID, never by endpoints. The upper limit bounds memory, and `ToricCode` rejects anything outside the range.

| Object | ID | Meaning |
| --- | --- | --- |
| Vertex (r, c) | `r*L + c` | X-type star stabilizer |
| Plaquette (r, c) | `r*L + c` | Z-type stabilizer whose top-left corner is vertex (r, c) |
| Horizontal edge h(r, c) | `r*L + c` | Joins vertices (r, c) and (r, c+1) |
| Vertical edge v(r, c) | `L*L + r*L + c` | Joins vertices (r, c) and (r+1, c) |

Rows increase southward and columns eastward. Data qubits sit on edges.

| Support | North | West | East | South |
| --- | --- | --- | --- | --- |
| Star (r, c) | v(r-1, c) | h(r, c-1) | h(r, c) | v(r, c) |
| Plaquette (r, c) | h(r, c) | v(r, c) | v(r, c+1) | h(r+1, c) |

In the dual graph, h(r, c) joins plaquettes (r, c) and (r-1, c), and v(r, c) joins plaquettes (r, c) and (r, c-1).

## Stars detect Z errors and plaquettes detect X errors

A Y error is an X and a Z error on the same qubit. Global phases are ignored. The first decoders treat the two sectors separately: Z errors on the primal graph, X errors on the dual graph.

Let H_X (`star_matrix`) and H_Z (`plaquette_matrix`) hold the supports as rows. For an error with X part `x` and Z part `z`:

- star syndrome = H_X z, and plaquette syndrome = H_Z x, modulo 2;
- H_X H_Zᵀ = 0, so all stabilizers commute;
- each column of H_X and H_Z has exactly two ones, so the stars multiply to the identity, as do the plaquettes, and each sector always has an even number of defects;
- each matrix has rank L² - 1, which leaves 2L² - 2(L² - 1) = 2 logical qubits.

## Logical failure is a homology question

| Logical | Support |
| --- | --- |
| Z₁ | h(0, c) for all c |
| Z₂ | v(r, 0) for all r |
| X₁ | h(r, 0) for all r |
| X₂ | v(0, c) for all c |

X₁ anticommutes only with Z₁, and X₂ only with Z₂. The code distance is L.

The residual is the error XOR the correction. Judge it in two steps:

1. **Syndrome consistency.** The residual must have zero syndrome. If it does not, the decoder has a bug.
2. **Logical success.** A zero-syndrome residual is a set of closed loops. It is a product of stabilizers, and therefore harmless, exactly when it flips no logical operator.

`logical_flips` reports the flips in the order **Z₁, Z₂, X₁, X₂**. The first two come from the X part of the error and the last two from the Z part. For an error with a nonzero syndrome, a flip depends on which representative of the logical is used. Compare flips only between errors that share a syndrome.

## Arrays are uint8 at the Python boundary

| Array | Shape | Order |
| --- | --- | --- |
| Syndrome | `(2*L*L,)` | L² star outcomes, then L² plaquette outcomes |
| Error or correction | `(4*L*L,)` | 2L² X bits, then 2L² Z bits |
| Logical flips | `(4,)` | Z₁, Z₂, X₁, X₂ |
| Batch | `(shots, …)` | One row per shot |

Values are 0 or 1, and anything else is an error. Bool arrays are accepted as well. Edge and node IDs are `int64`.

The star block of a syndrome pairs with the **Z** block of a correction, and the plaquette block with the **X** block. The two blocks are therefore in opposite orders.

## The space-time graph stacks one sector

Repeated measurement gives T detector layers. A detector is the XOR of a stabilizer's outcomes in two consecutive rounds. For a sector with N = L² nodes and M = 2L² edges:

| Object | ID | Joins |
| --- | --- | --- |
| Node (t, n) | `t*N + n` | |
| Space edge (t, e), t < T | `t*M + e` | The ends of e, both in layer t. A data error just before round t |
| Time edge (t, n), t < T-1 | `T*M + t*N + n` | (t, n) and (t+1, n). A wrong outcome in round t |

Time is not periodic. `project_space_time` XORs a correction's space edges over the layers, which gives the data correction. Its syndrome equals the XOR of the detectors over the layers.
