# Reference union-find decoder

`python/qutric/reference.py` implements the union-find decoder of Delfosse and Nickerson ([arXiv:1709.06218](https://arxiv.org/abs/1709.06218)) with the peeling step of Delfosse and Zémor ([arXiv:1703.01517](https://arxiv.org/abs/1703.01517)). It exists to be read and to check faster decoders, so it favours clarity over speed. Numbering and array layouts follow [conventions.md](conventions.md).

## Use

```python
import numpy as np
from qutric.lattice import space_time_edges
from qutric.reference import (
    DecodeMetrics,
    DecodingGraph,
    ReferenceDecoder,
    decode_graph,
    evaluate_correction,
    evaluate_toric_correction,
)

# Toric code: both sectors at once.
decoder = ReferenceDecoder(distance=5, growth="weighted")  # or "weighted-edges", "uniform"
code = decoder.code
error = (np.random.default_rng(1).random(4 * 5**2) < 0.05).astype(np.uint8)
metrics = DecodeMetrics()
correction = decoder.decode(code.syndrome(error), erasure=None, metrics=metrics)
outcome = evaluate_toric_correction(code, error, correction)
metrics.record_outcome(outcome)

# Any graph. Here: one sector of the space-time graph with 6 detector layers.
layers, nodes = 6, code.num_vertices
graph = DecodingGraph(layers * nodes, space_time_edges(code.primal_edges, nodes, layers))
time_edges = np.zeros((2, (layers - 1) * nodes), dtype=np.uint8)
logicals = np.hstack([np.tile(code.logical_x, layers), time_edges])
error = np.zeros(graph.edge_count, dtype=np.uint8)
result = decode_graph(graph, graph.syndrome_of(error), growth="weighted")
outcome = evaluate_correction(graph, logicals, error, result.correction)
```

`decode_batch` takes one shot per row. An erasure is a 0/1 array over data qubits for `ReferenceDecoder` and over edges for `decode_graph`, where an erased time edge is a lost measurement. `result.grown` holds the fully grown edges, including the erasure.

An outcome keeps two kinds of error apart. `syndrome_consistent` is false only if the decoder has a bug. `logical_failure` means that the syndrome was explained but the residual flips a logical operator.

Bad shapes, values other than 0 and 1, and syndromes that no error can produce raise `ValueError` or `TypeError`. The last case has its own type, `UnsatisfiableSyndromeError`.

## How it decodes

| Step | Where | Paper |
| --- | --- | --- |
| Defects start as odd clusters; the ends of each erased edge are merged | `_SyndromeValidation.__init__` | 1709.06218, Algorithm 2, line 1 |
| Growing clusters add one half-edge around each boundary node | `grow` | Section 4.2, step (i) |
| Completed edges merge clusters: union by size, path compression, parity XOR | `_Clusters.union`, `find` | Section 4.2, steps (ii) to (iv) |
| Nodes whose edges are all complete leave the boundary | `grow` | Section 4.2, step (v) |
| Growth stops when no cluster is odd | `run_uniform`, `run_weighted` | Algorithm 2; Section 5 |
| A [spanning forest](#two-forests) of the grown edges is peeled from its leaves | `_peel` | 1703.01517, Algorithm 1 |

The published 9.9% and 2.6% thresholds belong to weighted growth, which is the default. The paper gives 9.2% and 2.4% for uniform growth.

## Rules the paper leaves open

Another decoder that follows these rules returns the same bits.

1. An edge holds 0, 1 or 2 half-edges. A growing cluster adds one to every incomplete edge at each of its boundary nodes, so an edge with both ends on the growing boundary gains two. Merging waits until every growing cluster has grown.
2. Boundary size depends on the growth rule. A boundary node is a node of the cluster with at least one incomplete edge, that is, an edge holding 0 or 1 half-edges.
   - `"weighted"`, the default, counts boundary nodes, because Section 4.2 of the paper stores boundary vertices.
   - `"weighted-edges"` counts [boundary edges](#how-weighted-edges-counts-edges).
3. Uniform growth grows every odd cluster in each round.
4. Both weighted rules grow one odd cluster per step: the smallest by boundary size, then by the step in which it last grew (0 if never), then by lowest node ID. A merged cluster counts as grown in the step that merged it.
5. `forest` chooses the spanning forest that is peeled. `"search"`, the default, is breadth-first from the lowest node of each component and takes edges in increasing ID. `"joining"` keeps [the edges that joined two clusters](#two-forests). Peeling runs in reverse order of discovery.

### Two forests

Every spanning forest of the grown edges gives a valid correction. `forest="joining"` builds one during growth and works with every growth rule:

1. Before any growth, take the erased edges in increasing ID.
2. After each growth step, take the edges that the step completed in increasing ID. A uniform round is one step, so its edges are taken together, across clusters.
3. If the ends of an edge are in different clusters at that moment, merge them and keep the edge. Otherwise drop it from the forest.

The kept edges form exactly one tree per cluster, so they allow only one correction, whatever the peeling order. Growth and final clusters are the same for both forests, and `result.grown` still holds all the grown edges. The two corrections can differ by a logical operator only if a cluster wraps around the torus.

[qsurface](https://qsurface.readthedocs.io/en/latest/decoders/unionfind.html) also builds its forest during growth, as its `dynamic_forest` option. [experiments/joining_edges.py](../experiments/joining_edges.py) compares the failure rates of the two forests for weighted growth without erasures. Other combinations have not been measured.

### How `weighted-edges` counts edges

For each boundary node of the cluster, count its incident incomplete edges, and add up the counts.

| Edge | Adds to the cluster's size |
| --- | --- |
| Untouched or half-grown, with one end in the cluster | 1. Which cluster grew the half does not matter |
| Untouched or half-grown, with both ends in the cluster | 2, once from each end |
| Complete, whether grown or erased | 0 |
| Parallel edges | Each counts separately, by edge ID |

The size is taken after a step's growth and merges are finished. An edge that completes merges its two ends, so a cluster's size changes only in a step that grows or merges it. Sizes already in a priority queue therefore stay correct. This would fail if half-grown edges counted for less than untouched ones.

Only the choice of the next cluster changes. Growth steps, ties, merging and peeling follow the rules above. The definition is the one in [papers/infer_choices.cpp](../papers/infer_choices.cpp), whose results [fit the paper's Fig. 6 more closely](research.md#which-unstated-choices-fit-fig-6) than counting nodes does.

### Ties decide whether weighted growth helps

Most clusters start with equal boundaries, so rule 4 breaks ties constantly. Preferring the lowest node lets one cluster grow repeatedly while its equals wait, and that does worse than uniform growth. Every rule decoded the same errors; intervals are 95%.

| Logical error rate | 2D, L = 24, p = 9.5% | 3D, L = 10, p = 2.5% |
| --- | --- | --- |
| Uniform | 23.0% ± 0.8% | 7.2% ± 0.7% |
| Weighted, lowest node first | 33.0% ± 0.9% | 18.8% ± 1.1% |
| Weighted, least recently grown first (used here) | 19.8% ± 0.8% | 5.1% ± 0.6% |

```sh
uv run python -m simulations.tie_breaks --dimension 2 --distance 24 --rate 0.095 --shots 10000
uv run python -m simulations.tie_breaks --dimension 3 --distance 10 --rate 0.025 --shots 5000
```

## Evidence that it is correct

- **Syndrome.** Every decode checks that the correction reproduces the syndrome and stays inside the grown edges. These checks cannot be turned off.
- **Cluster bookkeeping.** With `check_invariants=True`, each growth step recomputes components, sizes, parities and boundaries from the grown edges. The tests also compare the final growth and the joining edges with a model that has no union-find, on 2D, 3D and random disconnected multigraphs.
- **Guaranteed corrections.** Theorem 1 promises success for t erasures and s other errors when t + 2s < L. The tests enumerate (L, s, t) = (3, 1, 0), (3, 0, 2), (4, 1, 1) and (5, 2, 0) in both sectors.
- **Erasure.** For all 256 erasures of the L = 2 code and every error inside them, the success rate equals the optimum: one over the number of equally likely logical classes.
- **Space-time.** Every single fault of the L = 3, four-layer graph is corrected.
- **Exact failure rates.** The table counts all 2^18 (L = 3) and 2^32 (L = 4) Z errors and decodes every syndrome. No decoder beats the optimum, and none fails below weight L/2.

| L | Decoder | Lightest failures | p = 1% | p = 5% | p = 10% |
| --- | --- | --- | --- | --- | --- |
| 3 | Optimal | | 2.044e-03 | 6.125e-02 | 2.259e-01 |
| 3 | Matching | 18 of weight 2 | 2.044e-03 | 6.125e-02 | 2.261e-01 |
| 3 | Union-find, weighted | 36 of weight 2 | 3.566e-03 | 8.007e-02 | 2.551e-01 |
| 3 | Union-find, uniform | 36 of weight 2 | 3.566e-03 | 8.007e-02 | 2.551e-01 |
| 4 | Optimal | | 2.510e-03 | 6.918e-02 | 2.553e-01 |
| 4 | Matching | 24 of weight 2 | 2.617e-03 | 7.738e-02 | 2.837e-01 |
| 4 | Union-find, weighted | 24 of weight 2 | 2.628e-03 | 7.737e-02 | 2.827e-01 |
| 4 | Union-find, uniform | 24 of weight 2 | 2.629e-03 | 7.763e-02 | 2.836e-01 |

`uv run python -m simulations.exact_rates` prints this table and the X sector. Matching and union-find pick arbitrarily between equally light corrections, so small differences between them at L = 4 say nothing about larger codes.

## Metrics

Pass a `DecodeMetrics` to count defects, clusters before and after growth, growth iterations, half-edges, merges, peeled edges, the largest cluster, decoding time and workspace size. Counters add up over sectors and shots. Without the object nothing is timed or recorded, although the decoder still keeps three integer counters. Decoding time leaves out input validation and the final syndrome check. Workspace size covers Python list storage only, so do not compare it with the Rust decoder.

## Limits

- The two sectors are decoded separately. A Y error triggers both, and the decoder ignores that correlation, so it is not the best use of a depolarizing syndrome.
- All edges count the same. Unequal error rates need the weighted edges of [arXiv:2004.04693](https://arxiv.org/abs/2004.04693), which is a different meaning of "weighted".
- A graph has at most 2^24 nodes and 2^26 edges, the same limits as the Rust decoder.
- The graph has no open boundaries, so every component needs an even number of defects. A space-time graph must end with a perfect round.
- **Uniform growth fails less often here than the paper's 9.2% threshold implies.** At p = 9.5% the logical error rate still falls from L = 16 (24.1% ± 0.8%) to L = 32 (22.7% ± 0.8%). A separately written decoder [shows the same gap](research.md#which-unstated-choices-fit-fig-6). The likely cause is that the paper's runs [kept duplicate roots in the growth list](research.md#duplicate-roots-would-explain-most-of-the-gap), so some clusters grew twice in a round. That is an inference from the published curves. The printed Algorithm 2 removes duplicates, and so does this decoder.
