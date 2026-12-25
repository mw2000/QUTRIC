//! The decoder for one general graph.

use core::marker::PhantomData;
use std::time::Instant;

use qutric_core::DecodingGraph;

use crate::workspace::Shot;
use crate::{
    BatchError, Capacity, Charge, ChargeWorkspace, DecodeError, DecodeMetrics, Parity, ShotShape,
    Trit,
};

/// The order in which charged clusters grow: for qubits, the clusters with an odd number of
/// defects.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Growth {
    /// Each step grows the charged cluster with the fewest boundary nodes (section 5 of
    /// arXiv:1709.06218). Ties go to the cluster that has waited longest, then to the lowest node.
    #[default]
    Weighted,
    /// Like `Weighted`, but a cluster's size is its boundary edges: the sum over its nodes of
    /// incident edges that are not fully grown. Such an edge with both ends in the cluster counts
    /// twice. The paper's text does not rule this reading out.
    WeightedEdges,
    /// Each round grows every charged cluster (Algorithm 2 of arXiv:1709.06218).
    Uniform,
}

/// The spanning forest whose edges form the correction. It never changes which clusters grow.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Forest {
    /// Breadth-first over all fully grown edges, from the lowest node, in increasing edge ID.
    #[default]
    Search,
    /// Only the edges that joined two clusters, which qsurface calls `dynamic_forest`. The edges
    /// that a growth step or round completes are taken in increasing ID, after the erased edges.
    Joining,
}

/// Union-find decoder for one [`DecodingGraph`].
///
/// A syndrome has one byte per node and a correction one byte per edge, each 0 or 1 for qubits and
/// 0, 1 or 2 for qutrits. The decoder is immutable; all working memory is in a [`ChargeWorkspace`],
/// so threads can share a decoder if each has its own workspace.
#[derive(Clone, Debug)]
pub struct GraphDecoder<C> {
    graph: DecodingGraph,
    growth: Growth,
    forest: Forest,
    charge: PhantomData<C>,
}

/// Union-find decoder for qubits.
pub type UnionFindDecoder = GraphDecoder<Parity>;

/// Union-find decoder for qutrits, on directed edges.
pub type QutritUnionFindDecoder = GraphDecoder<Trit>;

impl<C: Charge> GraphDecoder<C> {
    /// Creates a decoder that owns its graph.
    #[must_use]
    pub const fn new(graph: DecodingGraph, growth: Growth, forest: Forest) -> Self {
        Self { graph, growth, forest, charge: PhantomData }
    }

    /// The decoding graph.
    #[must_use]
    pub const fn graph(&self) -> &DecodingGraph {
        &self.graph
    }

    /// The growth order.
    #[must_use]
    pub const fn growth(&self) -> Growth {
        self.growth
    }

    /// The spanning forest that is peeled.
    #[must_use]
    pub const fn forest(&self) -> Forest {
        self.forest
    }

    /// Array lengths of one shot.
    #[must_use]
    pub const fn shape(&self) -> ShotShape {
        ShotShape {
            syndrome_len: self.graph.node_count(),
            erasure_len: self.graph.edge_count(),
            output_len: self.graph.edge_count(),
        }
    }

    /// Allocates a workspace for this decoder.
    #[must_use]
    pub fn workspace(&self) -> ChargeWorkspace<C> {
        ChargeWorkspace::new(Capacity {
            nodes: self.graph.node_count(),
            edges: self.graph.edge_count(),
        })
    }

    /// Writes a correction that reproduces `syndrome`. Panics if `workspace` is too small.
    ///
    /// `erasure` marks edges whose error is known to be random.
    ///
    /// # Errors
    ///
    /// Fails on an invalid argument, which leaves `correction` unchanged, and on an unsatisfiable
    /// syndrome, which leaves it all zeros.
    pub fn decode(
        &self,
        workspace: &mut ChargeWorkspace<C>,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        correction: &mut [u8],
    ) -> Result<(), DecodeError> {
        self.shape().check_inputs::<C>(syndrome, erasure, correction)?;
        self.decode_checked::<false>(workspace, syndrome, erasure, correction)?;
        Ok(())
    }

    /// Like [`decode`](Self::decode), and also counts and times the work.
    ///
    /// # Errors
    ///
    /// As for [`decode`](Self::decode).
    pub fn decode_with_metrics(
        &self,
        workspace: &mut ChargeWorkspace<C>,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        correction: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        self.shape().check_inputs::<C>(syndrome, erasure, correction)?;
        self.decode_checked::<true>(workspace, syndrome, erasure, correction)
    }

    /// Decodes `shots` rows stored one after another in each array.
    ///
    /// # Errors
    ///
    /// Stops at the first failed shot.
    pub fn decode_batch(
        &self,
        workspace: &mut ChargeWorkspace<C>,
        shots: usize,
        syndromes: &[u8],
        erasures: Option<&[u8]>,
        corrections: &mut [u8],
    ) -> Result<(), BatchError> {
        self.shape().decode_rows(
            shots,
            syndromes,
            erasures,
            corrections,
            |syndrome, erasure, correction| self.decode(workspace, syndrome, erasure, correction),
        )
    }

    /// Decodes inputs that already passed [`ShotShape::check_inputs`].
    pub(crate) fn decode_checked<const METRICS: bool>(
        &self,
        workspace: &mut ChargeWorkspace<C>,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        correction: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        let start = METRICS.then(Instant::now);
        correction.fill(0);
        let Self { graph, growth, forest, .. } = self;
        let shot = Shot { graph, growth: *growth, forest: *forest, syndrome, erasure };
        let metrics = workspace.decode::<METRICS>(&shot, correction)?;
        Ok(match start {
            Some(start) => metrics.finish(start),
            None => metrics,
        })
    }
}
