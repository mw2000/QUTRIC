# Qutrit union-find decoder

`python/qutric/qutrit/reference.py` decodes the qutrit toric code, and any other directed graph, with union-find. It follows Delfosse and Nickerson ([arXiv:1709.06218](https://arxiv.org/abs/1709.06218)) and the peeling decoder of Delfosse and Zémor ([arXiv:1703.01517](https://arxiv.org/abs/1703.01517)), with charges modulo 3 in place of parities. It exists to be read and to check faster decoders. Numbering, signs and array layouts follow [qutrit-conventions.md](qutrit-conventions.md).

## Use

```python
import numpy as np
from qutric.qutrit import project_space_time, space_time_edges
from qutric.qutrit.reference import DirectedGraph, ReferenceDecoder, decode_graph

# Toric code: both sectors at once.
decoder = ReferenceDecoder(distance=5)
code = decoder.code
rng = np.random.default_rng(1)
error = (rng.integers(1, 3, 4 * 5**2) * (rng.random(4 * 5**2) < 0.05)).astype(np.uint8)
correction = decoder.decode(code.syndrome(error), erasure=None)
assert np.array_equal(code.syndrome(correction), code.syndrome(error))  # Never fails.
success = np.array_equal(code.logical_shifts(correction), code.logical_shifts(error))

# Any directed graph. Here: Z errors with 6 detector layers.
layers, nodes = 6, code.num_vertices
graph = DirectedGraph(layers * nodes, space_time_edges(code.primal_edges, nodes, layers))
error = np.zeros(graph.edge_count, dtype=np.uint8)
error[[3, 40]] = 1, 2
result = decode_graph(graph, graph.syndrome_of(error))
z_powers = project_space_time(result.correction, code.num_qutrits, layers)
```

`decode_batch` takes one shot per row. An erasure is a 0/1 array over data qutrits for `ReferenceDecoder` and over edges for `decode_graph`, where an erased time edge is a lost measurement. `result.grown` holds the fully grown edges, including the erasure.

Bad shapes, values and options raise `ValueError` or `TypeError`. Charges that no error can produce raise `UnsatisfiableSyndromeError`.

## Three qubit choices change

| Choice | Qubits | Qutrits |
| --- | --- | --- |
| When a cluster stops | Even number of defects | Charges sum to 0 modulo 3. Charges 1 and 2 cancel, and so do three equal charges. Two equal charges do not |
| What a tree edge carries | One bit | The charge of the subtree below it, with the sign set by the edge's direction |
| Default forest | `"search"` | `"joining"`, because it [fails less often](#the-qubit-tie-break-still-holds-but-the-default-forest-does-not) |

Growth by half-edges, boundary sizes and tie-breaks stay the same. A charge of 2 grows no faster than a charge of 1, because one error causes either with equal probability. The direction of an edge never affects growth.

## Exact rules

Another decoder that follows these rules returns the same trits.

1. **Graph.** Edge e has a tail and a head, which must differ. Power k on it adds k to the tail's charge and -k to the head's, modulo 3. Parallel and opposite edges are allowed and told apart by ID.
2. **Start.** Each node is a cluster with its own charge. Erased edges are complete from the start. Take them in increasing ID and merge the clusters at their ends.
3. **Merging.** The charge of a merged cluster is the sum modulo 3. An edge whose ends are in different clusters at that moment is a *joining edge*. An edge whose ends are already in one cluster is not.
4. **Growth step.** An edge holds 0, 1 or 2 half-edges and is complete at 2. A boundary node has at least one incomplete edge. A growing cluster adds one half-edge to every incomplete edge at each of its boundary nodes, and an edge never exceeds 2. An edge with both ends on growing boundaries gains one from each end. Merging waits until every cluster of the step has grown. Then take the edges that the step completed in increasing ID, across all clusters, and merge.
5. **Which clusters grow.** Only clusters with a nonzero charge grow, until none is left.
   - `growth="weighted"`, the default, grows one cluster per step: the one with the fewest boundary nodes, then the one that last grew longest ago, then the one with the lowest node ID.
   - `"weighted-edges"` does the same but counts incomplete edges, once per end inside the cluster.
   - `"uniform"` grows every charged cluster in each step.
6. **Last growth.** Steps count from 1. A cluster that never grew has 0. The result of a step's merges counts as grown in that step, even if one part of it was neutral. Merging erased edges is not a step.
7. **Forest.** `forest="joining"`, the default, keeps the joining edges, which form one tree per cluster. `"search"` keeps the edges that a breadth-first search through the complete edges uses to reach a new node. It starts from the lowest node of each component and takes the edges of each node in increasing ID.
8. **Peeling.** Take the tree edges from the leaves inwards. If the child holds charge q, the edge gets power q when the child is its tail and -q modulo 3 when it is its head. Then add q to the parent's charge.

A tree allows only one correction, so the root and the peeling order do not matter. The code peels in reverse order of the same breadth-first search.

## The qubit tie-break still holds, but the default forest does not

The exact failure rates of the L = 3 code, for Z errors with powers 1 and 2 equally likely, show the effect of the forest. The rates of the best possible decoder are in the first row.

| Growth | Forest | Lightest failures | p = 1% | p = 5% | p = 10% |
| --- | --- | --- | --- | --- | --- |
| Optimal | | | 1.598e-03 | 4.495e-02 | 1.751e-01 |
| `weighted` | `joining` | 108 of weight 2 | 2.728e-03 | 6.573e-02 | 2.259e-01 |
| `weighted` | `search` | 132 of weight 2 | 3.238e-03 | 7.220e-02 | 2.361e-01 |
| `uniform` | `joining` | 108 of weight 2 | 2.730e-03 | 6.584e-02 | 2.264e-01 |
| `uniform` | `search` | 132 of weight 2 | 3.238e-03 | 7.220e-02 | 2.361e-01 |

`uv run python -m simulations.qutrit_exact_rates` counts all 3^18 errors, decodes all 3^8 syndromes, and prints both sectors and every option.

Larger lattices show the same order. Every rule decoded the same Z errors, and intervals are 95%. In 3D there are eight noisy rounds with q = p, and a perfect last round.

| Growth | Forest | 2D, L = 24, p = 12% | 3D, L = 8, p = q = 3% |
| --- | --- | --- | --- |
| `weighted` (default) | `joining` (default) | 28.62% ± 0.89% | 7.60% ± 0.73% |
| `weighted` | `search` | 32.61% ± 0.92% | 9.22% ± 0.80% |
| `weighted-edges` | `joining` | 28.40% ± 0.88% | 7.30% ± 0.72% |
| `weighted-edges` | `search` | 32.39% ± 0.92% | 9.52% ± 0.81% |
| `uniform` | `joining` | 31.18% ± 0.91% | 8.40% ± 0.77% |
| `uniform` | `search` | 40.14% ± 0.96% | 12.10% ± 0.90% |
| Weighted, lowest node first | `joining` | 61.37% ± 0.95% | 29.58% ± 1.27% |
| Weighted, lowest node first | `search` | 66.57% ± 0.92% | 36.02% ± 1.33% |

- **Taking turns still matters.** Preferring the lowest node, instead of the least recently grown cluster, more than doubles the failures. No option offers it.
- **Joining edges beat the search under every growth rule.** With weighted growth, joining fails 3.99 ± 0.73 points less often in 2D and 1.62 ± 0.67 points less often in 3D, compared shot by shot. At L = 12 and p = 6%, where only 0.5% of shots fail, 20,000 shots are too few to tell the two forests apart.
- **Counting edges instead of nodes makes no measurable difference**, so the default keeps the simpler count.

```sh
uv run python -m simulations.qutrit_rules --dimension 2 --distance 24 --rate 0.12 --shots 10000
uv run python -m simulations.qutrit_rules --dimension 2 --distance 12 --rate 0.06 --shots 20000
uv run python -m simulations.qutrit_rules --dimension 3 --distance 8 --rate 0.03 --shots 5000
```

These runs choose between the rules. They do not locate a threshold.

## Evidence that it is correct

None of these checks takes an expected value from the decoder. `simulations/qutrit_oracle.py` derives the lattice, its signs and the logical operators from geometry, without importing QUTRIC.

- **Syndrome.** Every decode checks that the correction reproduces the syndrome and stays inside the grown edges. The tests repeat the first check with GF(3) matrices.
- **The rules above, trit by trit.** The tests compare growth and corrections with a slow model that has no union-find and recomputes every cluster at each step. They cover every growth rule and forest on the torus, the space-time graph and random disconnected multigraphs, with unrelated erasures.
- **Guaranteed corrections.** s errors and t erasures must always be corrected when t + 2s < L. The tests enumerate every position and every power for (L, s, t) = (3, 1, 0), (3, 0, 2), (4, 1, 1) and (5, 2, 0), in both sectors and with every option. With the default options, `simulations.qutrit_distance` extends this to (5, 1, 2), (6, 2, 1) and (7, 3, 0). All 8,844,416 errors are corrected.
- **Erasure.** For all 256 erasures of the L = 2 code and every error inside them, the success rate equals the optimum: one over the number of equally likely logical classes.
- **Space-time.** Every single fault of the L = 3, four-layer graph is corrected, with either power.
- **Exact failure rates.** At L = 2 and 3 no option beats the optimal decoder, and none fails below weight L/2.

[qutrit-research.md](qutrit-research.md#the-guarantee-carries-over-t-erasures-and-s-errors-when-t--2s--l) argues why the guarantee carries over from qubits when one cluster grows at a time, for either forest. For uniform growth, the enumeration up to L = 5 is the only evidence here.

## Limits

- The two sectors are decoded separately. A depolarizing error can trigger both, and the decoder ignores that correlation.
- All edges count the same, and powers 1 and 2 are taken as equally likely. The decoder has no weights for unequal rates.
- The graph has no open boundaries, so the charges of every component must sum to 0 modulo 3. A space-time graph must end with a perfect round.
- A graph has at most 2^24 nodes and 2^26 edges.
