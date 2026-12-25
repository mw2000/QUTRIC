//! Counters of the work that a decode did.

use std::time::Instant;

/// Work done by one decode, recorded only by the `decode_with_metrics` methods.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct DecodeMetrics {
    /// Checks with a nonzero outcome.
    pub defects: u64,
    /// Clusters whose charge is not neutral before growth starts, after erased edges are merged.
    pub charged_clusters: u64,
    /// Clusters that hold a defect when growth ends. Zero for a logical-only decode that did not
    /// peel.
    pub final_clusters: u64,
    /// Growth iterations: single-cluster steps under weighted growth, rounds under uniform growth.
    pub growth_iterations: u64,
    /// Half-edges added to edge support.
    pub half_edges_grown: u64,
    /// Unions of two distinct clusters, including those caused by erased edges.
    pub merges: u64,
    /// Nodes in the largest cluster that existed at any time. Zero if there was no defect and no
    /// erasure.
    pub max_cluster_size: u64,
    /// Spanning-forest edges visited by peeling.
    pub peeled_edges: u64,
    /// Wall-clock time of the decode, excluding input checks.
    pub decoding_ns: u64,
}

impl DecodeMetrics {
    /// Combines two decodes: the largest cluster is a maximum and everything else is a sum.
    #[must_use]
    pub fn merge(&self, other: &Self) -> Self {
        Self {
            defects: self.defects + other.defects,
            charged_clusters: self.charged_clusters + other.charged_clusters,
            final_clusters: self.final_clusters + other.final_clusters,
            growth_iterations: self.growth_iterations + other.growth_iterations,
            half_edges_grown: self.half_edges_grown + other.half_edges_grown,
            merges: self.merges + other.merges,
            max_cluster_size: self.max_cluster_size.max(other.max_cluster_size),
            peeled_edges: self.peeled_edges + other.peeled_edges,
            decoding_ns: self.decoding_ns + other.decoding_ns,
        }
    }

    /// Records the time since `start`, and traces the metrics if the `tracing` feature is on.
    #[must_use]
    pub fn finish(mut self, start: Instant) -> Self {
        self.decoding_ns = u64::try_from(start.elapsed().as_nanos()).unwrap_or(u64::MAX);
        #[cfg(feature = "tracing")]
        tracing::trace!(
            defects = self.defects,
            charged_clusters = self.charged_clusters,
            final_clusters = self.final_clusters,
            growth_iterations = self.growth_iterations,
            half_edges_grown = self.half_edges_grown,
            merges = self.merges,
            max_cluster_size = self.max_cluster_size,
            peeled_edges = self.peeled_edges,
            decoding_ns = self.decoding_ns,
            "decoded shot"
        );
        self
    }
}
