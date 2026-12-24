//! The union-find algorithm, and all the memory that it needs.
//!
//! The algorithm is that of Delfosse and Nickerson, arXiv:1709.06218:
//!
//! 1. Erased edges start fully grown, and their ends are merged.
//! 2. While a cluster holds an odd number of defects, clusters grow by half-edges from their
//!    boundary nodes, which are the nodes with an incident edge that is not fully grown. Clusters
//!    joined by a newly completed edge merge after the growth step.
//! 3. A spanning forest of the grown edges is peeled from its leaves (arXiv:1703.01517), which
//!    gives the correction.
//!
//! The paper leaves some choices open. [`QueueEntry`] fixes which cluster grows next, and
//! [`Forest`] fixes the forest. Neither depends on the order of unions, so the corrections
//! equal those of `python/qutric/reference.py` bit for bit.
//!
//! # Memory
//!
//! Every array is flat, indexed by `u32` node or edge ID, and allocated once. Every list holds at
//! most one entry per node or per edge, so no decode allocates. A cluster keeps its boundary as a
//! linked list threaded through one array, so two boundaries merge in constant time.
//!
//! Between decodes every array is in its clean state. A decode records which edges it touched, so
//! restoring that state costs time proportional to the grown region and not to the graph.

use core::cmp::Reverse;
use std::collections::BinaryHeap;

use qutric_core::{DecodingGraph, EDGES_MAX, Incidence, NODES_MAX};

use crate::{DecodeError, DecodeMetrics, DisjointSet, Forest, Growth};

/// Marks the end of a boundary list, and the missing parent of a tree root.
const NONE: u32 = u32::MAX;

/// Support of an edge that belongs to a cluster. Below this, support counts the half-edges grown.
const FULLY_GROWN: u8 = 2;

/// Support of a fully grown edge that `Forest::Joining` leaves out, because its ends were already in
/// one cluster.
const CLOSES_LOOP: u8 = 3;

const _: () = assert!(CLOSES_LOOP > FULLY_GROWN);

const _: () = assert!(NODES_MAX < NONE as usize);
const _: () = assert!(EDGES_MAX < NONE as usize);

/// The largest graph that a [`Workspace`] serves.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Capacity {
    /// Nodes, at most [`NODES_MAX`].
    pub nodes: usize,
    /// Edges, at most [`EDGES_MAX`].
    pub edges: usize,
}

/// One shot to decode. The caller has checked that the arrays fit the graph and hold only 0 and 1.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Shot<'a> {
    pub(crate) graph: &'a DecodingGraph,
    pub(crate) growth: Growth,
    pub(crate) forest: Forest,
    pub(crate) syndrome: &'a [u8],
    pub(crate) erasure: Option<&'a [u8]>,
}

/// Metadata of one cluster, stored at the index of its disjoint-set root.
#[derive(Clone, Copy, Debug)]
struct Cluster {
    /// First and last node of the boundary list, or `NONE` when the list is empty. The list may
    /// still hold nodes that have left the boundary; growth unlinks them when it next walks it.
    head: u32,
    tail: u32,
    /// Exact number of boundary nodes.
    boundary_len: u32,
    /// Lowest node ID in the cluster. It identifies the cluster independently of the union order.
    min_node: u32,
    /// Weighted growth step that last changed the cluster, from 1. Zero if it never grew.
    last_step: u32,
    /// Whether the cluster holds an odd number of defects.
    odd: bool,
    /// Whether `retain_odd_roots` has already kept this cluster in the current pass.
    listed: bool,
}

/// An odd cluster waiting to grow. The field order is the growth order: smallest boundary first,
/// then the cluster that has waited longest, then the lowest node.
///
/// The middle rule matters for accuracy: without it, one cluster can keep growing while equal ones
/// never start.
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
    /// `NONE` for the root of a tree.
    parent: u32,
    /// `NONE` for the root of a tree.
    edge: u32,
}

/// All memory one decode needs, allocated once and reused across shots.
///
/// Nothing here depends on a particular graph, so one workspace serves any graph that fits its
/// [`Capacity`].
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
    /// Half-edges grown on each edge: 0, 1, `FULLY_GROWN` or `CLOSES_LOOP`.
    support: Vec<u8>,

    /// Nodes with a defect, in increasing order.
    defects: Vec<u32>,
    /// Edges with nonzero support.
    touched: Vec<u32>,
    /// Edges that became fully grown and are not merged yet.
    fused: Vec<u32>,
    /// Roots of the odd clusters. Weighted growth moves them to `queue`; uniform growth updates
    /// them.
    active: Vec<u32>,
    /// Odd clusters waiting to grow, for weighted growth.
    queue: BinaryHeap<Reverse<QueueEntry>>,
    /// Spanning forest in breadth-first order.
    forest: Vec<TreeEntry>,

    /// Whether the shot uses `Forest::Joining`.
    joining: bool,
    /// Logical flips of the correction that peeling would find, if no cluster wraps.
    flips: u8,
    /// Whether some cluster holds a closed loop that flips a logical operator.
    wraps: bool,

    metrics: DecodeMetrics,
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

impl Workspace {
    /// Allocates memory for any graph within `capacity`.
    #[must_use]
    pub fn new(capacity: Capacity) -> Self {
        let Capacity { nodes, edges } = capacity;
        assert!(nodes <= NODES_MAX, "{nodes} nodes");
        assert!(edges <= EDGES_MAX, "{edges} edges");
        let nodes_u32 = u32::try_from(nodes).expect("bounded by NODES_MAX");
        Self {
            sets: DisjointSet::new(nodes),
            clusters: (0..nodes_u32).map(Cluster::singleton).collect(),
            next: vec![NONE; nodes],
            grown_degree: vec![0; nodes],
            charge: vec![false; nodes],
            visited: vec![false; nodes],
            support: vec![0; edges],
            defects: Vec::with_capacity(nodes),
            touched: Vec::with_capacity(edges),
            fused: Vec::with_capacity(edges),
            active: Vec::with_capacity(nodes),
            queue: BinaryHeap::with_capacity(nodes),
            forest: Vec::with_capacity(nodes),
            joining: false,
            flips: 0,
            wraps: false,
            metrics: DecodeMetrics::default(),
        }
    }

    /// Heap memory held, in bytes. It does not change after construction.
    #[must_use]
    pub fn heap_bytes(&self) -> usize {
        let words = self.next.capacity()
            + self.grown_degree.capacity()
            + self.defects.capacity()
            + self.touched.capacity()
            + self.fused.capacity()
            + self.active.capacity();
        let bytes = self.charge.capacity() + self.visited.capacity() + self.support.capacity();
        self.sets.heap_bytes()
            + self.clusters.capacity() * size_of::<Cluster>()
            + words * size_of::<u32>()
            + bytes
            + self.queue.capacity() * size_of::<Reverse<QueueEntry>>()
            + self.forest.capacity() * size_of::<TreeEntry>()
    }

    /// Decodes one shot. `correction` must be all zeros, and stays so when this fails. With
    /// `METRICS` false, the counters compile to nothing.
    pub(crate) fn decode<const METRICS: bool>(
        &mut self,
        shot: &Shot<'_>,
        correction: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        assert_eq!(correction.len(), shot.graph.edge_count());
        let result = self.grow::<METRICS, false>(shot, &[]);
        if result.is_ok() {
            self.peel::<METRICS>(shot.graph, |edge| correction[edge as usize] = 1);
        }
        self.reset(shot.graph);
        result.map(|()| self.metrics)
    }

    /// Returns the logical flips of the correction that [`decode`](Self::decode) would write.
    ///
    /// `crossings` holds one mask per edge: bit i is set if the edge flips logical i. Give each
    /// node of a cluster the mask of a path from the root to it. As long as the ends of every grown
    /// edge differ by exactly that edge's mask, the masks of any correction inside the cluster add
    /// up to the masks of its defects, whichever correction it is. So the flips follow from the
    /// unions and nothing needs peeling. An edge that breaks the rule closes a loop around a
    /// logical operator. Then corrections inside the cluster disagree, and only peeling tells which
    /// one `decode` picks.
    ///
    /// `Forest::Joining` leaves such an edge out. Its trees are the paths that the masks describe,
    /// so the masks give the flips even when a cluster wraps.
    pub(crate) fn decode_flips<const METRICS: bool>(
        &mut self,
        shot: &Shot<'_>,
        crossings: &[u8],
    ) -> Result<(u8, DecodeMetrics), DecodeError> {
        assert_eq!(crossings.len(), shot.graph.edge_count());
        self.flips = 0;
        self.wraps = false;
        let result = self.grow::<METRICS, true>(shot, crossings);
        if result.is_ok() && self.wraps {
            let mut flips = 0;
            self.peel::<METRICS>(shot.graph, |edge| flips ^= crossings[edge as usize]);
            self.flips = flips;
        }
        self.reset(shot.graph);
        result.map(|()| (self.flips, self.metrics))
    }

    /// Grows clusters until none is odd. With `FLIPS`, also tracks `flips` and `wraps`.
    fn grow<const METRICS: bool, const FLIPS: bool>(
        &mut self,
        shot: &Shot<'_>,
        crossings: &[u8],
    ) -> Result<(), DecodeError> {
        let graph = shot.graph;
        assert!(graph.node_count() <= self.clusters.len(), "the workspace has too few nodes");
        assert!(graph.edge_count() <= self.support.len(), "the workspace has too few edges");
        self.metrics = DecodeMetrics::default();
        self.joining = shot.forest == Forest::Joining;
        self.initialize::<METRICS, FLIPS>(shot, crossings);
        match shot.growth {
            Growth::Weighted => self.grow_weighted::<METRICS, FLIPS, false>(graph, crossings),
            Growth::WeightedEdges => self.grow_weighted::<METRICS, FLIPS, true>(graph, crossings),
            Growth::Uniform => self.grow_uniform::<METRICS, FLIPS>(graph, crossings),
        }
    }

    /// Loads the defects, merges the ends of erased edges, and lists the odd clusters.
    fn initialize<const METRICS: bool, const FLIPS: bool>(
        &mut self,
        shot: &Shot<'_>,
        crossings: &[u8],
    ) {
        assert_eq!(shot.syndrome.len(), shot.graph.node_count());
        assert!(self.defects.is_empty(), "the last decode did not reset");
        assert!(self.touched.is_empty(), "the last decode did not reset");

        // Most checks are 0, so skip them eight at a time. Entries are 0 or 1, so each set bit of a
        // word is one defect, and the lowest bit belongs to the first byte. Whole words are read in
        // place, because a copy of variable length calls `memcpy` for each word.
        let (words, rest) = shot.syndrome.as_chunks::<8>();
        let mut last = [0; 8];
        last[..rest.len()].copy_from_slice(rest);
        for (word_node, &bytes) in (0u32..).step_by(8).zip(words.iter().chain([&last])) {
            let mut word = u64::from_le_bytes(bytes);
            while word != 0 {
                let node = word_node + word.trailing_zeros() / u8::BITS;
                word &= word - 1;
                self.defects.push(node);
                self.charge[node as usize] = true;
                self.clusters[node as usize].odd = true;
            }
        }
        if METRICS {
            self.metrics.defects = self.defects.len() as u64;
            self.metrics.max_cluster_size = u64::from(!self.defects.is_empty());
        }
        if let Some(erasure) = shot.erasure {
            assert_eq!(erasure.len(), shot.graph.edge_count());
            for (edge, _) in (0u32..).zip(erasure).filter(|&(_, &bit)| bit != 0) {
                self.support[edge as usize] = FULLY_GROWN;
                self.touched.push(edge);
                self.fused.push(edge);
            }
            self.merge_fused::<METRICS, FLIPS>(shot.graph, crossings);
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
        // Every step adds a half-edge, and an edge has two.
        let steps_max = 2 * graph.edge_count();
        let mut step = 0;
        if !EDGES && self.touched.is_empty() {
            step = self.grow_first_round::<METRICS, FLIPS>(graph, crossings)?;
        }
        for index in 0..self.active.len() {
            self.enqueue::<EDGES>(graph, self.active[index]);
        }
        while let Some(Reverse(entry)) = self.queue.pop() {
            // Merging a waiting cluster into the growing one leaves its entry behind and advances
            // its step. Each step pops one entry and pushes at most one, so the queue never
            // outgrows the initial number of odd clusters.
            let root = self.find::<FLIPS>(entry.min_node);
            let cluster = self.clusters[root as usize];
            if cluster.last_step != entry.last_step {
                continue;
            }
            assert!(cluster.odd, "an even cluster waits to grow");
            assert_eq!(cluster.min_node, entry.min_node);
            if cfg!(debug_assertions) {
                // Counting boundary edges again would double the cost of the queue.
                assert_eq!(self.boundary_size::<EDGES>(graph, root), entry.boundary_size);
            }

            step += 1;
            self.grow_half_edge::<METRICS>(graph, root)?;
            assert!(step as usize <= steps_max, "growth must end");
            if self.joining {
                self.fused.sort_unstable();
            }
            self.merge_fused::<METRICS, FLIPS>(graph, crossings);
            // Every merge in this step involved the grown cluster, so all of them ended in one.
            let root = self.find::<FLIPS>(entry.min_node);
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
    /// Without erasures this is exactly how weighted growth begins. A lone defect that has not
    /// grown has the smallest key there is, one boundary node and step zero, so all defects grow
    /// once, in node order, before any cluster grows twice. Each adds a half-edge to its own edges,
    /// so the order changes nothing but the steps recorded in the clusters. (A cluster without a
    /// boundary would go sooner, but it has used up its component, so the syndrome is unsatisfiable
    /// either way.)
    ///
    /// This does not hold when boundary edges are counted. A lone defect then has the size of its
    /// degree, so where degrees differ, as in a space-time graph, one cluster can grow twice before
    /// another grows once.
    fn grow_first_round<const METRICS: bool, const FLIPS: bool>(
        &mut self,
        graph: &DecodingGraph,
        crossings: &[u8],
    ) -> Result<u32, DecodeError> {
        assert!(self.touched.is_empty(), "an erasure changes the growth order");
        for &defect in &self.defects {
            let incidences = graph.incidences(defect);
            if incidences.is_empty() {
                return Err(DecodeError::Unsatisfiable { check: defect as usize });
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
        // `fused` is in the order that `Forest::Joining` needs, by defect and then by edge ID,
        // because each defect stands for one step.
        self.merge_fused::<METRICS, FLIPS>(graph, crossings);
        // A cluster's step is that of its last defect to grow, so later defects overwrite earlier
        // ones.
        let mut step = 0;
        for index in 0..self.defects.len() {
            step += 1;
            let root = self.find::<FLIPS>(self.defects[index]);
            self.clusters[root as usize].last_step = step;
        }
        self.retain_odd_roots::<FLIPS>();
        Ok(step)
    }

    fn enqueue<const EDGES: bool>(&mut self, graph: &DecodingGraph, root: u32) {
        let cluster = self.clusters[root as usize];
        assert!(cluster.odd, "only odd clusters grow");
        self.queue.push(Reverse(QueueEntry {
            boundary_size: self.boundary_size::<EDGES>(graph, root),
            last_step: cluster.last_step,
            min_node: cluster.min_node,
        }));
    }

    /// The size that orders growth. Counting edges walks the boundary list, as growing the cluster
    /// does.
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
        // Every round adds a half-edge, and an edge has two.
        let rounds_max = 2 * graph.edge_count();
        let mut round = 0;
        while !self.active.is_empty() {
            for index in 0..self.active.len() {
                self.grow_half_edge::<METRICS>(graph, self.active[index])?;
            }
            round += 1;
            assert!(round <= rounds_max, "growth must end");
            if self.joining {
                self.fused.sort_unstable();
            }
            self.merge_fused::<METRICS, FLIPS>(graph, crossings);
            self.retain_odd_roots::<FLIPS>();
        }
        if METRICS {
            self.metrics.growth_iterations = round as u64;
        }
        Ok(())
    }

    /// Replaces each active node by its cluster's root, keeping each odd cluster once. Every odd
    /// cluster contains an active node, because a union of even clusters is even.
    fn retain_odd_roots<const FLIPS: bool>(&mut self) {
        for index in 0..self.active.len() {
            let root = self.find::<FLIPS>(self.active[index]);
            self.active[index] = root;
            self.clusters[root as usize].listed = false;
        }
        let clusters = &mut self.clusters;
        self.active.retain(|&root| {
            let cluster = &mut clusters[root as usize];
            let keep = cluster.odd && !cluster.listed;
            cluster.listed |= keep;
            keep
        });
    }

    /// Adds a half-edge at every incident edge of every boundary node of one cluster. Edges that
    /// become fully grown go to `fused`, and no cluster changes until they are merged.
    fn grow_half_edge<const METRICS: bool>(
        &mut self,
        graph: &DecodingGraph,
        root: u32,
    ) -> Result<(), DecodeError> {
        let cluster = self.clusters[root as usize];
        assert!(cluster.odd, "only odd clusters grow");
        if cluster.boundary_len == 0 || graph.degree(cluster.min_node) == 0 {
            return Err(DecodeError::Unsatisfiable { check: cluster.min_node as usize });
        }
        let mut previous = NONE;
        let mut node = cluster.head;
        let mut boundary_len = 0;
        while node != NONE {
            let next = self.next[node as usize];
            if self.grown_degree[node as usize] == graph.degree(node) {
                self.unlink(root, previous, node);
                node = next;
                continue;
            }
            boundary_len += 1;
            for incidence in graph.incidences(node) {
                let support = &mut self.support[incidence.edge as usize];
                if *support >= FULLY_GROWN {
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
            node = next;
        }
        assert_eq!(boundary_len, cluster.boundary_len, "the stored boundary length is stale");
        Ok(())
    }

    /// Removes `node`, which follows `previous`, from the boundary list of `root`.
    fn unlink(&mut self, root: u32, previous: u32, node: u32) {
        let next = self.next[node as usize];
        let cluster = &mut self.clusters[root as usize];
        if previous == NONE {
            assert_eq!(cluster.head, node);
            cluster.head = next;
        } else {
            self.next[previous as usize] = next;
        }
        if cluster.tail == node {
            cluster.tail = previous;
        }
        self.next[node as usize] = NONE;
    }

    /// Merges the clusters at the ends of every newly grown edge, in the order of `fused`. Only
    /// `Forest::Joining` depends on that order.
    fn merge_fused<const METRICS: bool, const FLIPS: bool>(
        &mut self,
        graph: &DecodingGraph,
        crossings: &[u8],
    ) {
        for index in 0..self.fused.len() {
            let edge = self.fused[index];
            let [first, second] = graph.endpoints(edge);
            let (first_root, second_root, crossing) = if FLIPS {
                let (first_root, first_crossing) = self.sets.find_crossing(first);
                let (second_root, second_crossing) = self.sets.find_crossing(second);
                let crossing = first_crossing ^ second_crossing ^ crossings[edge as usize];
                (first_root, second_root, crossing)
            } else {
                (self.sets.find(first), self.sets.find(second), 0)
            };
            let root = if first_root == second_root {
                if self.joining {
                    self.support[edge as usize] = CLOSES_LOOP;
                } else {
                    self.wraps |= FLIPS && crossing != 0;
                }
                first_root
            } else {
                self.merge_clusters::<METRICS, FLIPS>(first_root, second_root, crossing)
            };
            for node in [first, second] {
                let grown_degree = &mut self.grown_degree[node as usize];
                *grown_degree += 1;
                if *grown_degree == graph.degree(node) {
                    self.clusters[root as usize].boundary_len -= 1;
                }
            }
        }
        self.fused.clear();
    }

    /// Merges two distinct clusters and returns the new root. `crossing` belongs to the path
    /// between the old roots.
    fn merge_clusters<const METRICS: bool, const FLIPS: bool>(
        &mut self,
        first: u32,
        second: u32,
        crossing: u8,
    ) -> u32 {
        let (root, absorbed) = if FLIPS {
            self.sets.union_roots_crossing(first, second, crossing)
        } else {
            self.sets.union_roots(first, second)
        };
        let source = self.clusters[absorbed as usize];
        if FLIPS && source.odd {
            // An odd number of defects now reach their root by a path that is longer by `crossing`.
            self.flips ^= crossing;
        }
        let target = &mut self.clusters[root as usize];
        if target.head == NONE {
            target.head = source.head;
            target.tail = source.tail;
        } else if source.head != NONE {
            self.next[target.tail as usize] = source.head;
            target.tail = source.tail;
        }
        target.boundary_len += source.boundary_len;
        target.min_node = target.min_node.min(source.min_node);
        target.odd ^= source.odd;
        if METRICS {
            self.metrics.merges += 1;
            let nodes = u64::from(self.sets.size(root));
            self.metrics.max_cluster_size = self.metrics.max_cluster_size.max(nodes);
        }
        root
    }

    /// Builds a spanning tree of each cluster that holds a defect, then removes leaves. A leaf that
    /// carries a defect passes its edge to `correct` and passes the defect to its parent.
    fn peel<const METRICS: bool>(&mut self, graph: &DecodingGraph, mut correct: impl FnMut(u32)) {
        assert!(self.forest.is_empty(), "the last decode did not reset");
        for index in 0..self.defects.len() {
            let (root, _) = self.sets.find_crossing(self.defects[index]);
            let cluster = self.clusters[root as usize];
            assert!(!cluster.odd, "growth left an odd cluster");
            if self.visited[cluster.min_node as usize] {
                continue;
            }
            self.peel_span_cluster(graph, cluster.min_node);
            if METRICS {
                self.metrics.final_clusters += 1;
            }
        }
        for entry in self.forest.iter().rev() {
            let charged = self.charge[entry.node as usize];
            if entry.edge == NONE {
                // Every defect has now moved to a root and cancelled there, so the correction
                // reproduces the syndrome.
                assert!(!charged, "peeling an even cluster left a defect at its root");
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

    /// Appends the spanning tree of the cluster whose lowest node is `start` to the forest.
    ///
    /// The tree is a breadth-first search in edge order, so under `Forest::Search` the correction
    /// depends only on which edges are fully grown, never on the order of unions. Under
    /// `Forest::Joining` the usable edges already form a tree, and the search only orders it.
    fn peel_span_cluster(&mut self, graph: &DecodingGraph, start: u32) {
        assert!(!self.visited[start as usize]);
        let mut cursor = self.forest.len();
        self.visited[start as usize] = true;
        self.forest.push(TreeEntry { node: start, parent: NONE, edge: NONE });
        // Each node enters the forest once, which bounds the search.
        while cursor < self.forest.len() {
            let node = self.forest[cursor].node;
            cursor += 1;
            for &Incidence { edge, neighbor } in graph.incidences(node) {
                if self.support[edge as usize] == FULLY_GROWN && !self.visited[neighbor as usize] {
                    self.visited[neighbor as usize] = true;
                    self.forest.push(TreeEntry { node: neighbor, parent: node, edge });
                }
            }
        }
    }

    /// Restores the clean state. A node differs from it only if it has a defect or a fully grown
    /// edge.
    fn reset(&mut self, graph: &DecodingGraph) {
        assert!(self.touched.len() <= graph.edge_count(), "an edge was listed twice");
        assert!(self.forest.len() <= graph.node_count(), "a node was visited twice");
        for index in 0..self.defects.len() {
            self.reset_node(self.defects[index]);
        }
        for index in 0..self.touched.len() {
            let edge = self.touched[index];
            if self.support[edge as usize] >= FULLY_GROWN {
                for node in graph.endpoints(edge) {
                    self.reset_node(node);
                }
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
        let index = node as usize;
        self.clusters[index] = Cluster::singleton(node);
        self.next[index] = NONE;
        self.grown_degree[index] = 0;
        self.charge[index] = false;
        self.visited[index] = false;
    }

    /// The root of a node's cluster. Crossing masks are only maintained, and only allowed for, with
    /// `FLIPS`.
    #[inline]
    fn find<const FLIPS: bool>(&mut self, node: u32) -> u32 {
        if FLIPS { self.sets.find_crossing(node).0 } else { self.sets.find(node) }
    }
}
