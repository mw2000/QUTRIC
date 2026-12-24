# qutric-decoder

Union-find decoder for toric codes, after Delfosse and Nickerson,
[arXiv:1709.06218](https://arxiv.org/abs/1709.06218). It has no Python dependency and allocates nothing
after setup.

```rust
use qutric_core::ToricLattice;
use qutric_decoder::{Growth, ToricDecoder};

let decoder = ToricDecoder::new(ToricLattice::new(5)?, Growth::Weighted);
let mut workspace = decoder.workspace();
let mut correction = vec![0; decoder.correction_len()];

let mut syndrome = vec![0; decoder.syndrome_len()];
syndrome[0] = 1; // Stars 0 and 1 share horizontal edge 0,
syndrome[1] = 1; // so a Z error on qubit 0 explains both.
decoder.decode(&mut workspace, &syndrome, None, &mut correction)?;
assert_eq!(correction.iter().position(|&bit| bit == 1), Some(2 * 5 * 5));
# Ok::<(), Box<dyn std::error::Error>>(())
```

`ToricDecoder` decodes both sectors under perfect measurement. `UnionFindDecoder` decodes one sector on any
`DecodingGraph`, which covers the space-time graph for repeated measurements.

## The algorithm follows the paper, with its open choices fixed

1. Erased edges start fully grown, and their ends are merged.
2. While a cluster holds an odd number of defects, clusters grow by half-edges. A cluster grows from its
   boundary nodes, which are the nodes with an incident edge that is not fully grown. Clusters joined by a
   newly completed edge merge after the growth step.
3. A spanning forest of the grown edges is peeled from its leaves (arXiv:1703.01517), which gives the
   correction.

`Growth::Uniform` is Algorithm 2: each round grows every odd cluster. `Growth::Weighted` is section 5: each
step grows the odd cluster with the fewest boundary nodes. The paper does not say how to break ties. Here
the cluster that has waited longest goes first, then the one with the lowest node ID. The forest is a
breadth-first search from each cluster's lowest node, taking edges in increasing ID.

`Growth::WeightedEdges` differs from `Weighted` only in what it counts as a cluster's size: incident edges
that are not fully grown, summed over the cluster's nodes, instead of boundary nodes. Such an edge with both
ends in the cluster counts twice. The paper's text does not rule this reading out.

Without erasures, `Weighted` always starts by growing every defect once. The decoder does that in one
pass, without the queue, and gets the same clusters. `WeightedEdges` cannot use this pass: where node degrees
differ, as in a space-time graph, one cluster can grow twice before another grows once. [docs/research.md](../../docs/research.md) has the
argument and the measurements.

None of these rules depends on the order of unions, so the decoder returns the same bits as
`python/qutric/reference.py`. `tests/test_rust_decoder.py` checks that on seeded shots.

## `LogicalDecoder` returns logical flips without a correction

Experiments that count logical failures need only the logical operators that the correction flips.
`LogicalDecoder` predicts those, and its prediction always equals the logical flips of the full correction.

- Each node stores which logical operators the path to its parent crosses. When an odd cluster
  is absorbed by another, the crossings on the path between their old roots are added to the prediction.
- If a fully grown edge closes a loop that crosses a logical operator an odd number of times, the cluster
  wraps around the torus, and the result would depend on the forest. The decoder then peels that shot.

It supports up to 8 logical operators. Masks share a word with the parent, which limits both decoders to
graphs of 2^24 nodes. Use `UnionFindDecoder` when you need the correction itself.

## Working memory is allocated once

A `Workspace` holds flat arrays indexed by `u32` node and edge IDs.

- Each cluster keeps its boundary as a linked list threaded through one `next` array, so merging two
  boundaries takes constant time. An exact boundary count sits beside the list, and nodes that have left the
  boundary are unlinked the next time the cluster grows.
- Edge growth is an integer count of half-edges, 0 to 2.
- Every list has a fixed bound: at most one entry per node or per edge. The queue of odd clusters never
  exceeds the number it starts with.
- A decode undoes only the entries it touched, so a sparse shot does not pay to clear the whole lattice.
  Reading the syndrome and clearing the correction still take time linear in the lattice size.

`tests/allocation.rs` counts allocations and expects none.

## Metrics are compiled out unless requested

`decode_with_metrics` returns `DecodeMetrics`. The counters are behind a constant generic parameter, so
`decode` and `decode_batch` contain no counting or timing code. With the `tracing` feature, each measured
decode also emits a `TRACE` event with the same fields, and each batch runs in a `DEBUG` span.

## Limits

- Every edge is equally likely. There are no edge weights, so a circuit-level graph loses its probabilities.
- There are no open boundaries. A component with an odd number of defects is an error.
- The two sectors are decoded separately, which ignores the X-Z correlation of Y errors.
- Decoding uses one thread. Give each thread its own workspace to run several.
