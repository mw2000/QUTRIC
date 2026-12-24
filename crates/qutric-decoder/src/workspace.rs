use std::{cmp::Reverse, collections::BinaryHeap};

use qutric_core::DecodingGraph;

use crate::{DecodeError, DecodeMetrics, DisjointSet, Growth};

/// Marks the end of a boundary list.
const NONE: u32 = u32::MAX;

/// Support of an edge that belongs to a cluster. Below this, support counts the half-edges grown so far.
const FULLY_GROWN: u8 = 2;

/// Metadata of one cluster, stored at the index of its disjoint-set root.
#[derive(Clone, Copy, Debug)]
struct Cluster {
    /// First and last node of the boundary list, or `NONE` when the list is empty. The list may still
    /// hold nodes that have left the boundary; growth unlinks them when it next walks the list.
    head: u32,
    tail: u32,
    /// Exact number of boundary nodes: nodes with an incident edge that is not fully grown.
    boundary_len: u32,
    /// Lowest node ID in the cluster. It identifies the cluster independently of the union order.
    min_node: u32,
    /// Weighted growth step that last changed the cluster, counting from 1. Zero if it never grew.
    last_step: u32,
    /// Whether the cluster holds an odd number of defects.
    odd: bool,
    /// Whether `retain_odd_roots` has already kept this cluster in the current pass.
    listed: bool,
}

impl Cluster {
    /// The cluster of a single untouched node.
    const fn singleton(node: u32) -> Self {
        Self {
            head: node,
            tail: node,
            boundary_len: 1,
            min_node: node,
            last_step: 0,
            odd: false,
            listed: false,
        }
    }
}

/// An odd cluster waiting to grow. The field order is the growth order: smallest boundary first, then the
/// cluster that has waited longest, then the lowest node. The middle rule matters for accuracy: without
/// it, one cluster can keep growing while equal ones never start.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct QueueEntry {
    /// Boundary nodes, or boundary edges under `Growth::WeightedEdges`.
    boundary_size: u32,
    last_step: u32,
    min_node: u32,
}

/// A node of the spanning forest and the edge that leads to its parent.
#[derive(Clone, Copy, Debug)]
struct TreeEntry {
    node: u32,
    parent: u32,
    /// `NONE` for the root of a tree.
    edge: u32,
}

/// All memory one decode needs, allocated once and reused across shots.
///
/// Between decodes every array is in its clean state. A decode records which edges it touched, so
/// restoring that state costs time proportional to the grown region and not to the graph. Nothing here
/// depends on a particular graph, so one workspace serves any graph that fits its capacity.
#[derive(Clone, Debug)]
pub struct Workspace {
    sets: DisjointSet,
    /// Indexed by node; meaningful only at disjoint-set roots.
    clusters: Vec<Cluster>,
    /// Next node in the boundary list that holds this node.
    next: Vec<u32>,
    /// Number of fully grown edges at each node.
    grown_degree: Vec<u32>,
    /// Defect parity still to be removed at each node by peeling.
    charge: Vec<bool>,
    /// Whether the spanning forest holds this node.
    visited: Vec<bool>,
    /// Half-edges grown on each edge: 0, 1 or `FULLY_GROWN`.
    support: Vec<u8>,

    /// Nodes with a defect, in increasing order.
    defects: Vec<u32>,
    /// Edges with nonzero support.
    touched: Vec<u32>,
    /// Edges that became fully grown and are not merged yet.
    fused: Vec<u32>,
    /// Roots of the odd clusters. Weighted growth moves them to `queue`; uniform growth updates them.
    active: Vec<u32>,
    /// Odd clusters waiting to grow, for weighted growth.
    queue: BinaryHeap<Reverse<QueueEntry>>,
    /// Spanning forest in breadth-first order.
    forest: Vec<TreeEntry>,

    /// Logical flips of the correction that peeling would find, if no cluster wraps.
    flips: u8,
    /// Whether some cluster holds a closed loop that flips a logical operator.
    wraps: bool,

    metrics: DecodeMetrics,
}

impl Workspace {
    /// Allocates memory for graphs of up to `node_count` nodes and `edge_count` edges.
    pub fn new(node_count: usize, edge_count: usize) -> Self {
        Self {
            sets: DisjointSet::new(node_count),
            clusters: (0..node_count as u32).map(Cluster::singleton).collect(),
            next: vec![NONE; node_count],
            grown_degree: vec![0; node_count],
            charge: vec![false; node_count],
            visited: vec![false; node_count],
            support: vec![0; edge_count],
            defects: Vec::with_capacity(node_count),
            touched: Vec::with_capacity(edge_count),
            fused: Vec::with_capacity(edge_count),
            active: Vec::with_capacity(node_count),
            queue: BinaryHeap::with_capacity(node_count),
            forest: Vec::with_capacity(node_count),
            flips: 0,
            wraps: false,
            metrics: DecodeMetrics::default(),
        }
    }

    /// Heap memory held, in bytes. It does not change after construction.
    pub fn heap_bytes(&self) -> usize {
        self.sets.heap_bytes()
            + self.clusters.capacity() * size_of::<Cluster>()
            + (self.next.capacity() + self.grown_degree.capacity()) * size_of::<u32>()
            + self.charge.capacity()
            + self.visited.capacity()
            + self.support.capacity()
            + (self.defects.capacity()
                + self.touched.capacity()
                + self.fused.capacity()
                + self.active.capacity())
                * size_of::<u32>()
            + self.queue.capacity() * size_of::<Reverse<QueueEntry>>()
            + self.forest.capacity() * size_of::<TreeEntry>()
    }

    /// Decodes one shot whose inputs hold only 0 and 1. `correction` must be all zeros, and stays so when
    /// this fails. With `METRICS` false, the counters compile to nothing.
    pub(crate) fn decode<const METRICS: bool>(
        &mut self,
        graph: &DecodingGraph,
        growth: Growth,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        correction: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        self.metrics = DecodeMetrics::default();
        let result = self.grow::<METRICS, false>(graph, growth, syndrome, erasure, &[]);
        if result.is_ok() {
            self.peel::<METRICS>(graph, |edge| correction[edge as usize] = 1);
        }
        self.reset(graph);
        result.map(|()| self.metrics)
    }

    /// Returns the logical flips of the correction that [`decode`](Self::decode) would write.
    ///
    /// `crossings` holds one mask per edge: bit i is set if the edge flips logical i. Give each node of a
    /// cluster the mask of a path from the root to it. As long as the ends of every grown edge differ by
    /// exactly that edge's mask, the masks of any correction inside the cluster add up to the masks of its
    /// defects, whichever correction it is. So the flips follow from the unions and nothing needs peeling.
    /// An edge that breaks the rule closes a loop around a logical operator. Then corrections inside the
    /// cluster disagree, and only peeling tells which one `decode` picks.
    pub(crate) fn decode_flips<const METRICS: bool>(
        &mut self,
        graph: &DecodingGraph,
        growth: Growth,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        crossings: &[u8],
    ) -> Result<(u8, DecodeMetrics), DecodeError> {
        assert_eq!(crossings.len(), graph.edge_count());
        self.metrics = DecodeMetrics::default();
        self.flips = 0;
        self.wraps = false;
        let result = self.grow::<METRICS, true>(graph, growth, syndrome, erasure, crossings);
        if result.is_ok() && self.wraps {
            let mut flips = 0;
            self.peel::<METRICS>(graph, |edge| flips ^= crossings[edge as usize]);
            self.flips = flips;
        }
        self.reset(graph);
        result.map(|()| (self.flips, self.metrics))
    }

    /// Grows clusters until none is odd. With `FLIPS`, also tracks `flips` and `wraps`.
    fn grow<const METRICS: bool, const FLIPS: bool>(
        &mut self,
        graph: &DecodingGraph,
        growth: Growth,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        crossings: &[u8],
    ) -> Result<(), DecodeError> {
        assert!(
            graph.node_count() <= self.clusters.len() && graph.edge_count() <= self.support.len(),
            "the workspace is smaller than the decoding graph"
        );
        self.initialize::<METRICS, FLIPS>(graph, syndrome, erasure, crossings);
        match growth {
            Growth::Weighted => self.grow_weighted::<METRICS, FLIPS, false>(graph, crossings),
            Growth::WeightedEdges => self.grow_weighted::<METRICS, FLIPS, true>(graph, crossings),
            Growth::Uniform => self.grow_uniform::<METRICS, FLIPS>(graph, crossings),
        }
    }

    /// Loads the defects, merges the ends of erased edges, and lists the odd clusters.
    fn initialize<const METRICS: bool, const FLIPS: bool>(
        &mut self,
        graph: &DecodingGraph,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        crossings: &[u8],
    ) {
        debug_assert!(self.touched.is_empty() && self.fused.is_empty());
        // Most checks are 0, so skip them eight at a time. Entries are 0 or 1, so each set bit of a word is
        // one defect, and the lowest bit belongs to the first byte.
        // Whole words are read in place, because a copy of variable length calls `memcpy` for each word.
        let (words, rest) = syndrome.as_chunks::<8>();
        let mut last = [0; 8];
        last[..rest.len()].copy_from_slice(rest);
        for (i, &bytes) in words.iter().chain([&last]).enumerate() {
            let mut word = u64::from_le_bytes(bytes);
            while word != 0 {
                let node = 8 * i + word.trailing_zeros() as usize / 8;
                word &= word - 1;
                self.defects.push(node as u32);
                self.charge[node] = true;
                self.clusters[node].odd = true;
            }
        }
        if METRICS {
            self.metrics.defects = self.defects.len() as u64;
            self.metrics.max_cluster_size = u64::from(!self.defects.is_empty());
        }
        if let Some(erasure) = erasure {
            for (edge, _) in erasure.iter().enumerate().filter(|&(_, &bit)| bit != 0) {
                self.support[edge] = FULLY_GROWN;
                self.touched.push(edge as u32);
                self.fused.push(edge as u32);
            }
            self.merge_fused::<METRICS, FLIPS>(graph, crossings);
        }
        self.active.extend_from_slice(&self.defects);
        self.retain_odd_roots::<FLIPS>();
        if METRICS {
            self.metrics.odd_clusters = self.active.len() as u64;
        }
    }

    /// Grows one odd cluster by one half-edge per step, in `QueueEntry` order, until none is odd.
    /// `EDGES` selects boundary edges as the size of a cluster.
    fn grow_weighted<const METRICS: bool, const FLIPS: bool, const EDGES: bool>(
        &mut self,
        graph: &DecodingGraph,
        crossings: &[u8],
    ) -> Result<(), DecodeError> {
        let mut step = 0;
        if !EDGES && self.touched.is_empty() {
            step = self.grow_first_round::<METRICS, FLIPS>(graph, crossings)?;
        }
        for i in 0..self.active.len() {
            self.enqueue::<EDGES>(graph, self.active[i]);
        }
        while let Some(Reverse(entry)) = self.queue.pop() {
            // Merging a waiting cluster into the growing one leaves its entry behind and advances its
            // step. Each step pops one entry and pushes at most one, so the queue never outgrows the
            // initial number of odd clusters.
            let root = find::<FLIPS>(&mut self.sets, entry.min_node);
            let cluster = self.clusters[root as usize];
            if cluster.last_step != entry.last_step {
                continue;
            }
            debug_assert!(cluster.odd);
            debug_assert_eq!(
                self.boundary_size::<EDGES>(graph, root),
                entry.boundary_size
            );
            debug_assert_eq!(cluster.min_node, entry.min_node);

            step += 1;
            self.grow_half_edge::<METRICS>(graph, root)?;
            self.merge_fused::<METRICS, FLIPS>(graph, crossings);
            // Every merge in this step involved the grown cluster, so all of them ended in one cluster.
            let root = find::<FLIPS>(&mut self.sets, entry.min_node);
            self.clusters[root as usize].last_step = step;
            if self.clusters[root as usize].odd {
                self.enqueue::<EDGES>(graph, root);
            }
        }
        if METRICS {
            self.metrics.growth_iterations = u64::from(step);
        }
        Ok(())
    }

    /// Grows every defect once, all together, and returns the number of steps this stands for.
    ///
    /// Without erasures this is exactly how weighted growth begins. A lone defect that has not grown has the
    /// smallest key there is, one boundary node and step zero, so all defects grow once, in node order,
    /// before any cluster grows twice. Each adds a half-edge to its own edges, so the order changes nothing
    /// but the steps recorded in the clusters. (A cluster without a boundary would go sooner, but it has
    /// used up its component, so the syndrome is unsatisfiable either way.)
    ///
    /// This does not hold when boundary edges are counted. A lone defect then has the size of its degree, so
    /// where degrees differ, as in a space-time graph, one cluster can grow twice before another grows once.
    fn grow_first_round<const METRICS: bool, const FLIPS: bool>(
        &mut self,
        graph: &DecodingGraph,
        crossings: &[u8],
    ) -> Result<u32, DecodeError> {
        for &defect in &self.defects {
            let incidences = graph.incidences(defect);
            if incidences.is_empty() {
                return Err(DecodeError::Unsatisfiable {
                    check: defect as usize,
                });
            }
            for incidence in incidences {
                let support = &mut self.support[incidence.edge as usize];
                *support += 1;
                if *support == FULLY_GROWN {
                    self.fused.push(incidence.edge);
                } else {
                    self.touched.push(incidence.edge);
                }
            }
            if METRICS {
                self.metrics.half_edges_grown += incidences.len() as u64;
            }
        }
        self.merge_fused::<METRICS, FLIPS>(graph, crossings);
        // A cluster's step is that of its last defect to grow, so later defects overwrite earlier ones.
        for (i, &defect) in self.defects.iter().enumerate() {
            let root = find::<FLIPS>(&mut self.sets, defect);
            self.clusters[root as usize].last_step = i as u32 + 1;
        }
        self.retain_odd_roots::<FLIPS>();
        Ok(self.defects.len() as u32)
    }

    fn enqueue<const EDGES: bool>(&mut self, graph: &DecodingGraph, root: u32) {
        let cluster = self.clusters[root as usize];
        self.queue.push(Reverse(QueueEntry {
            boundary_size: self.boundary_size::<EDGES>(graph, root),
            last_step: cluster.last_step,
            min_node: cluster.min_node,
        }));
    }

    /// The size that orders growth. Counting edges walks the boundary list, as growing the cluster does.
    fn boundary_size<const EDGES: bool>(&self, graph: &DecodingGraph, root: u32) -> u32 {
        let cluster = self.clusters[root as usize];
        if !EDGES {
            return cluster.boundary_len;
        }
        // Nodes that have left the boundary may still be listed, and add zero.
        let mut size = 0;
        let mut node = cluster.head;
        while node != NONE {
            size += graph.degree(node) - self.grown_degree[node as usize];
            node = self.next[node as usize];
        }
        size
    }

    /// Grows every odd cluster by one half-edge per round, until none is odd.
    fn grow_uniform<const METRICS: bool, const FLIPS: bool>(
        &mut self,
        graph: &DecodingGraph,
        crossings: &[u8],
    ) -> Result<(), DecodeError> {
        while !self.active.is_empty() {
            for i in 0..self.active.len() {
                self.grow_half_edge::<METRICS>(graph, self.active[i])?;
            }
            self.merge_fused::<METRICS, FLIPS>(graph, crossings);
            if METRICS {
                self.metrics.growth_iterations += 1;
            }
            self.retain_odd_roots::<FLIPS>();
        }
        Ok(())
    }

    /// Replaces each active node by its cluster's root, keeping each odd cluster once. Every odd cluster
    /// contains an active node, because a union of even clusters is even.
    fn retain_odd_roots<const FLIPS: bool>(&mut self) {
        for &node in &self.active {
            let root = find::<FLIPS>(&mut self.sets, node);
            self.clusters[root as usize].listed = false;
        }
        let (sets, clusters) = (&mut self.sets, &mut self.clusters);
        self.active.retain_mut(|node| {
            *node = find::<FLIPS>(sets, *node);
            let cluster = &mut clusters[*node as usize];
            let keep = cluster.odd && !cluster.listed;
            cluster.listed |= keep;
            keep
        });
    }

    /// Adds a half-edge at every incident edge of every boundary node of one cluster. Edges that become
    /// fully grown go to `fused`, and no cluster changes until they are merged.
    fn grow_half_edge<const METRICS: bool>(
        &mut self,
        graph: &DecodingGraph,
        root: u32,
    ) -> Result<(), DecodeError> {
        let cluster = self.clusters[root as usize];
        debug_assert!(cluster.odd);
        if cluster.boundary_len == 0 || graph.degree(cluster.min_node) == 0 {
            return Err(DecodeError::Unsatisfiable {
                check: cluster.min_node as usize,
            });
        }
        let mut previous = NONE;
        let mut node = cluster.head;
        let mut boundary_len = 0;
        while node != NONE {
            let next = self.next[node as usize];
            if self.grown_degree[node as usize] == graph.degree(node) {
                self.unlink(root, previous, node, next);
            } else {
                boundary_len += 1;
                for incidence in graph.incidences(node) {
                    let support = &mut self.support[incidence.edge as usize];
                    if *support == FULLY_GROWN {
                        continue;
                    }
                    *support += 1;
                    if *support == FULLY_GROWN {
                        self.fused.push(incidence.edge);
                    } else {
                        self.touched.push(incidence.edge);
                    }
                    if METRICS {
                        self.metrics.half_edges_grown += 1;
                    }
                }
                previous = node;
            }
            node = next;
        }
        // This also bounds the decode: a boundary node always has an edge to grow, so every growth step adds
        // a half-edge, and a graph has at most two per edge.
        assert_eq!(
            boundary_len, cluster.boundary_len,
            "the stored boundary length is stale"
        );
        Ok(())
    }

    /// Removes `node` from the boundary list of `root`.
    fn unlink(&mut self, root: u32, previous: u32, node: u32, next: u32) {
        let cluster = &mut self.clusters[root as usize];
        if previous == NONE {
            cluster.head = next;
        } else {
            self.next[previous as usize] = next;
        }
        if cluster.tail == node {
            cluster.tail = previous;
        }
        self.next[node as usize] = NONE;
    }

    /// Merges the clusters at the ends of every newly grown edge.
    fn merge_fused<const METRICS: bool, const FLIPS: bool>(
        &mut self,
        graph: &DecodingGraph,
        crossings: &[u8],
    ) {
        for i in 0..self.fused.len() {
            let edge = self.fused[i];
            let [a, b] = graph.endpoints(edge);
            let (root_a, root_b, crossing) = if FLIPS {
                let (root_a, crossing_a) = self.sets.find_crossing(a);
                let (root_b, crossing_b) = self.sets.find_crossing(b);
                let crossing = crossing_a ^ crossing_b ^ crossings[edge as usize];
                (root_a, root_b, crossing)
            } else {
                (self.sets.find(a), self.sets.find(b), 0)
            };
            let root = if root_a == root_b {
                self.wraps |= FLIPS && crossing != 0;
                root_a
            } else {
                self.merge_clusters::<METRICS, FLIPS>(root_a, root_b, crossing)
            };
            for node in [a, b] {
                let grown = &mut self.grown_degree[node as usize];
                *grown += 1;
                if *grown == graph.degree(node) {
                    self.clusters[root as usize].boundary_len -= 1;
                }
            }
        }
        self.fused.clear();
    }

    /// Merges two distinct clusters and returns the new root. `crossing` belongs to the path between the old
    /// roots.
    fn merge_clusters<const METRICS: bool, const FLIPS: bool>(
        &mut self,
        a: u32,
        b: u32,
        crossing: u8,
    ) -> u32 {
        let (root, absorbed) = if FLIPS {
            self.sets.union_roots_crossing(a, b, crossing)
        } else {
            self.sets.union_roots(a, b)
        };
        let from = self.clusters[absorbed as usize];
        if FLIPS && from.odd {
            // An odd number of defects now reach their root by a path that is longer by `crossing`.
            self.flips ^= crossing;
        }
        let into = &mut self.clusters[root as usize];
        if into.head == NONE {
            into.head = from.head;
            into.tail = from.tail;
        } else if from.head != NONE {
            self.next[into.tail as usize] = from.head;
            into.tail = from.tail;
        }
        into.boundary_len += from.boundary_len;
        into.min_node = into.min_node.min(from.min_node);
        into.odd ^= from.odd;
        if METRICS {
            self.metrics.merges += 1;
            let nodes = u64::from(self.sets.size(root));
            self.metrics.max_cluster_size = self.metrics.max_cluster_size.max(nodes);
        }
        root
    }

    /// Builds a spanning tree of each cluster that holds a defect, then removes leaves. A leaf that
    /// carries a defect passes its edge to `correct` and passes the defect to its parent.
    ///
    /// The tree is a breadth-first search from the cluster's lowest node in edge order, so the correction
    /// depends only on which edges are fully grown, never on the order of unions.
    fn peel<const METRICS: bool>(&mut self, graph: &DecodingGraph, mut correct: impl FnMut(u32)) {
        for i in 0..self.defects.len() {
            let root = self.sets.find_crossing(self.defects[i]).0;
            debug_assert!(!self.clusters[root as usize].odd);
            let start = self.clusters[root as usize].min_node;
            if self.visited[start as usize] {
                continue;
            }
            self.visited[start as usize] = true;
            let mut cursor = self.forest.len();
            self.forest.push(TreeEntry {
                node: start,
                parent: NONE,
                edge: NONE,
            });
            while cursor < self.forest.len() {
                let node = self.forest[cursor].node;
                cursor += 1;
                for incidence in graph.incidences(node) {
                    let neighbor = incidence.neighbor;
                    if self.support[incidence.edge as usize] == FULLY_GROWN
                        && !self.visited[neighbor as usize]
                    {
                        self.visited[neighbor as usize] = true;
                        self.forest.push(TreeEntry {
                            node: neighbor,
                            parent: node,
                            edge: incidence.edge,
                        });
                    }
                }
            }
            if METRICS {
                self.metrics.final_clusters += 1;
            }
        }
        for entry in self.forest.iter().rev() {
            let charged = self.charge[entry.node as usize];
            if entry.edge == NONE {
                // Every defect has now moved to a root and cancelled there, so the correction reproduces
                // the syndrome.
                assert!(
                    !charged,
                    "peeling an even cluster left a defect at its root"
                );
                continue;
            }
            if charged {
                correct(entry.edge);
                self.charge[entry.parent as usize] ^= true;
            }
            if METRICS {
                self.metrics.peeled_edges += 1;
            }
        }
    }

    /// Restores the clean state. A node differs from it only if it has a defect or a fully grown edge.
    fn reset(&mut self, graph: &DecodingGraph) {
        for i in 0..self.defects.len() {
            self.reset_node(self.defects[i]);
        }
        for i in 0..self.touched.len() {
            let edge = self.touched[i];
            if self.support[edge as usize] == FULLY_GROWN {
                let [a, b] = graph.endpoints(edge);
                self.reset_node(a);
                self.reset_node(b);
            }
            self.support[edge as usize] = 0;
        }
        self.defects.clear();
        self.touched.clear();
        self.fused.clear();
        self.active.clear();
        self.queue.clear();
        self.forest.clear();
    }

    fn reset_node(&mut self, node: u32) {
        self.sets.reset(node);
        let node_index = node as usize;
        self.clusters[node_index] = Cluster::singleton(node);
        self.next[node_index] = NONE;
        self.grown_degree[node_index] = 0;
        self.charge[node_index] = false;
        self.visited[node_index] = false;
    }
}

/// The root of a node's cluster. Crossing masks are only maintained, and only allowed for, with `FLIPS`.
#[inline]
fn find<const FLIPS: bool>(sets: &mut DisjointSet, node: u32) -> u32 {
    if FLIPS {
        sets.find_crossing(node).0
    } else {
        sets.find(node)
    }
}
