# Qutrit conventions

This file is the source of truth for numbering, signs and array layouts in the qutrit code. `python/qutric/qutrit/lattice.py` implements it. `tests/test_qutrit_lattice.py` checks it with GF(3) matrices for L = 2, 3, 4, 5 and 8, and with state vectors of all eight qutrits at L = 2. The qubit code has its own [conventions](conventions.md).

## Errors are powers of X and Z, added modulo 3

X|j⟩ = |j+1 mod 3⟩ and Z|j⟩ = ω^j|j⟩ with ω = e^(2πi/3), so ZX = ωXZ. An error is two vectors over {0, 1, 2}: one power of X and one power of Z per edge. Global phases are ignored. A coefficient of -1 is stored as 2.

## Edges keep the qubit numbering and gain a direction

2 ≤ L ≤ 1024, and all row and column arithmetic is modulo L. At L = 2 some node pairs share two distinct edges, so identify edges by ID, never by endpoints. Rows increase southward and columns eastward.

| Object | ID | Direction |
| --- | --- | --- |
| Vertex (r, c), plaquette (r, c) | `r*L + c` | none |
| Horizontal edge h(r, c) | `r*L + c` | From vertex (r, c) to (r, c+1) |
| Vertical edge v(r, c) | `L*L + r*L + c` | From vertex (r, c) to (r+1, c) |

| Check | North | West | East | South |
| --- | --- | --- | --- | --- |
| Star (r, c), powers of X | v(r-1, c): -1 | h(r, c-1): -1 | h(r, c): +1 | v(r, c): +1 |
| Plaquette (r, c), powers of Z | h(r, c): +1 | v(r, c): -1 | v(r, c+1): +1 | h(r+1, c): -1 |

A star and a plaquette commute when the products of their coefficients on shared edges sum to 0 modulo 3. They do for every pair, wrapped edges included.

## Each sector is a directed graph

An edge array holds one `[tail, head]` row per edge. **Power k on an edge adds k to the charge of its tail and -k to the charge of its head.** The order of the two ends therefore matters, unlike in the qubit code.

| Graph | Errors | h(r, c) | v(r, c) |
| --- | --- | --- | --- |
| `primal_edges`, on vertices | Z | (r, c) → (r, c+1) | (r, c) → (r+1, c) |
| `dual_edges`, on plaquettes | X | (r, c) → (r-1, c) | (r, c-1) → (r, c) |

The qubit `dual_edges` lists the ends of v(r, c) the other way round. Do not use it for qutrits.

## Syndromes are charges that sum to zero

For an error with X powers `x` and Z powers `z`:

- star syndrome = `star_matrix` · z, and plaquette syndrome = `plaquette_matrix` · x, modulo 3;
- the charges of each sector sum to 0 modulo 3, because each column holds one +1 and one -1;
- each matrix has rank L² - 1, which leaves 2L² - 2(L² - 1) = 2 logical qutrits;
- a cluster is neutral, and stops growing, when its charges sum to 0 modulo 3.

**A star charge s means that the star operator has eigenvalue ω^(-s).** A plaquette charge s means eigenvalue ω^s. The minus sign comes from ZX = ωXZ. It matters only when comparing with measured outcomes, such as those of a quantum simulator: negate the star outcomes first. Everything in QUTRIC uses charges.

## Logical failure is a homology question

| Logical | Power 1 on |
| --- | --- |
| Z₁ | h(0, c) for all c |
| Z₂ | v(r, 0) for all r |
| X₁ | h(r, 0) for all r |
| X₂ | v(0, c) for all c |

X₁ fails to commute only with Z₁, and X₂ only with Z₂. The code distance is L.

The residual is the error minus the correction, modulo 3. Judge it in two steps:

1. **Syndrome consistency.** The residual must have zero syndrome. If it does not, the decoder has a bug.
2. **Logical success.** A zero-syndrome residual is harmless exactly when it shifts no logical operator.

`logical_shifts` returns the dot products of the X powers with Z₁ and Z₂, then of the Z powers with X₁ and X₂, modulo 3. When error and correction share a syndrome, the shot succeeds exactly when their shifts are equal. For different syndromes the shifts are not comparable.

## Arrays are uint8 at the Python boundary

| Array | Shape | Order |
| --- | --- | --- |
| Syndrome | `(2*L*L,)` | L² star charges, then L² plaquette charges |
| Error or correction | `(4*L*L,)` | 2L² X powers, then 2L² Z powers |
| Logical shifts | `(4,)` | Z₁, Z₂, X₁, X₂ |
| Batch | `(shots, …)` | One row per shot |

Values are 0, 1 or 2, and anything else is an error. Edge and node IDs are `int64`. The star block of a syndrome pairs with the **Z** block of a correction, and the plaquette block with the **X** block, so the two blocks are in opposite orders.

Convert to a wider type before multiplying matrices or summing long rows, because uint8 arithmetic wraps at 256.

## The space-time graph stacks one sector

Repeated measurement gives T detector layers. The detector of a check in round t is its charge in round t minus its charge in round t-1, modulo 3. For a sector with N = L² nodes and M = 2L² edges:

| Object | ID | Tail → head |
| --- | --- | --- |
| Node (t, n) | `t*N + n` | |
| Space edge (t, e), t < T | `t*M + e` | As e, with both ends in layer t. A data error just before round t |
| Time edge (t, n), t < T-1 | `T*M + t*N + n` | (t, n) → (t+1, n). Power k is a charge reported k too high in round t |

`space_time_edges` builds this graph, and keeps the direction of the edges it is given. Time is not periodic, and the last round is perfect. `project_space_time` adds up a correction's space edges over the layers, modulo 3, which gives the data correction. Its syndrome equals the sum of the detectors over the layers.

## Error rate p is the total chance of any error

| Noise | Meaning of p |
| --- | --- |
| Independent | In each sector, an edge has power 1 with probability p/2 and power 2 with probability p/2 |
| Depolarizing | Each of the 8 non-identity errors has probability p/8, so each sector sees an error with probability 3p/4 |
| Erasure | The qutrit is replaced by a maximally mixed one at a known location, so each power is 0, 1 or 2 with probability 1/3 |
| Measurement | A check outcome shifts by 1 or 2, each with probability q/2 |

Papers define p differently, so convert before comparing.

Channels combine: their powers add modulo 3.

## Samples hold what the decoder sees and what really happened

`python/qutric/qutrit/noise.py` draws errors with seeded NumPy, because Stim only handles qubits. `sample_memory(code, noise, shots=…, seed=…, measurement=q, noisy_rounds=T)` applies data noise before each of T + 1 rounds. The first T rounds report wrong charges with rate q, and the last is perfect, so there are T + 1 detector layers. The data errors before the perfect round count. With T = 0 this is the code-capacity model.

| Field | Shape | Meaning |
| --- | --- | --- |
| `syndromes` | `(shots, T+1, 2*L*L)` | Detectors, stars first in each layer |
| `erasures` | `(shots, T+1, 2*L*L)` or `None` | 1 where a qutrit was erased just before the layer |
| `logical_shifts` | `(shots, 4)` | True shifts of Z₁, Z₂, X₁, X₂ |
| `data_errors` | `(shots, T+1, 4*L*L)` | X powers, then Z powers, that struck just before each layer |
| `measurement_errors` | `(shots, T, 2*L*L)` | How far each noisy round reported a charge too high |

A decoder may use only `syndromes` and `erasures`. For the star sector, `syndromes[:, :, :L*L]` flattened over its last two axes follows the space-time node numbering, and `erasures` flattened the same way follows the space edges. Time edges are never erased.

The same arguments replay the same samples for the same NumPy version. Changing the number of shots changes every shot, so record it with the seed.
