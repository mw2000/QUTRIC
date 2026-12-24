use std::time::Instant;

use qutric_core::DecodingGraph;

use crate::{BatchError, DecodeError, DecodeMetrics, Input, Workspace};

/// The order in which odd clusters grow.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Growth {
    /// Each step grows the odd cluster with the fewest boundary nodes (section 5 of arXiv:1709.06218).
    /// Ties go to the cluster that has waited longest, then to the lowest node ID.
    #[default]
    Weighted,
    /// Like `Weighted`, but a cluster's size is its boundary edges: the sum over its nodes of incident
    /// edges that are not fully grown. Such an edge with both ends in the cluster counts twice.
    WeightedEdges,
    /// Each round grows every odd cluster (Algorithm 2 of arXiv:1709.06218).
    Uniform,
}

/// Union-find decoder for one [`DecodingGraph`].
///
/// A syndrome has one byte per node and a correction one byte per edge, each 0 or 1. The decoder is
/// immutable; all working memory is in a [`Workspace`], so threads can share a decoder if each has its own
/// workspace.
#[derive(Clone, Debug)]
pub struct UnionFindDecoder {
    graph: DecodingGraph,
    growth: Growth,
}

impl UnionFindDecoder {
    /// Creates a decoder that owns its graph.
    pub const fn new(graph: DecodingGraph, growth: Growth) -> Self {
        Self { graph, growth }
    }

    /// The decoding graph.
    pub const fn graph(&self) -> &DecodingGraph {
        &self.graph
    }

    pub(crate) const fn growth(&self) -> Growth {
        self.growth
    }

    /// Allocates a workspace for this decoder.
    pub fn workspace(&self) -> Workspace {
        Workspace::new(self.graph.node_count(), self.graph.edge_count())
    }

    /// Writes a correction that reproduces `syndrome`.
    ///
    /// `erasure` marks edges whose error is known to be random. On failure `correction` holds no partial
    /// result: it is all zeros if the syndrome is unsatisfiable and unchanged if an argument is invalid.
    ///
    /// # Panics
    ///
    /// If `workspace` is smaller than the graph.
    pub fn decode(
        &self,
        workspace: &mut Workspace,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        correction: &mut [u8],
    ) -> Result<(), DecodeError> {
        self.check(syndrome, erasure, correction)?;
        self.decode_checked::<false>(workspace, syndrome, erasure, correction)
            .map(|_| ())
    }

    /// Like [`decode`](Self::decode), and also counts and times the work.
    pub fn decode_with_metrics(
        &self,
        workspace: &mut Workspace,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        correction: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        self.check(syndrome, erasure, correction)?;
        self.decode_checked::<true>(workspace, syndrome, erasure, correction)
    }

    /// Decodes `shots` rows stored one after another in each array. Stops at the first failed shot.
    pub fn decode_batch(
        &self,
        workspace: &mut Workspace,
        shots: usize,
        syndromes: &[u8],
        erasures: Option<&[u8]>,
        corrections: &mut [u8],
    ) -> Result<(), BatchError> {
        let (nodes, edges) = (self.graph.node_count(), self.graph.edge_count());
        decode_rows(
            shots,
            (syndromes, nodes),
            (erasures, edges),
            (corrections, edges),
            |syndrome, erasure, correction| self.decode(workspace, syndrome, erasure, correction),
        )
    }

    /// Decodes inputs that already passed [`check_inputs`].
    pub(crate) fn decode_checked<const METRICS: bool>(
        &self,
        workspace: &mut Workspace,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        correction: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        let start = METRICS.then(Instant::now);
        correction.fill(0);
        let mut metrics =
            workspace.decode::<METRICS>(&self.graph, self.growth, syndrome, erasure, correction)?;
        if let Some(start) = start {
            metrics.decoding_ns = u64::try_from(start.elapsed().as_nanos()).unwrap_or(u64::MAX);
            #[cfg(feature = "tracing")]
            tracing::trace!(
                defects = metrics.defects,
                odd_clusters = metrics.odd_clusters,
                final_clusters = metrics.final_clusters,
                growth_iterations = metrics.growth_iterations,
                half_edges_grown = metrics.half_edges_grown,
                merges = metrics.merges,
                max_cluster_size = metrics.max_cluster_size,
                peeled_edges = metrics.peeled_edges,
                decoding_ns = metrics.decoding_ns,
                "decoded shot"
            );
        }
        Ok(metrics)
    }

    fn check(
        &self,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        correction: &[u8],
    ) -> Result<(), DecodeError> {
        let edges = self.graph.edge_count();
        check_inputs(
            (syndrome, self.graph.node_count()),
            (erasure, edges),
            (correction, edges),
        )
    }
}

/// Checks each array against its expected length and every input entry against {0, 1}.
pub(crate) fn check_inputs(
    (syndrome, syndrome_len): (&[u8], usize),
    (erasure, erasure_len): (Option<&[u8]>, usize),
    (correction, correction_len): (&[u8], usize),
) -> Result<(), DecodeError> {
    check_length(Input::Syndrome, syndrome, syndrome_len)?;
    check_length(Input::Correction, correction, correction_len)?;
    check_binary(Input::Syndrome, syndrome)?;
    if let Some(erasure) = erasure {
        check_length(Input::Erasure, erasure, erasure_len)?;
        check_binary(Input::Erasure, erasure)?;
    }
    Ok(())
}

/// Splits each array into `shots` rows of the given lengths and decodes them in order.
pub(crate) fn decode_rows(
    shots: usize,
    (syndromes, syndrome_len): (&[u8], usize),
    (erasures, erasure_len): (Option<&[u8]>, usize),
    (corrections, correction_len): (&mut [u8], usize),
    mut decode: impl FnMut(&[u8], Option<&[u8]>, &mut [u8]) -> Result<(), DecodeError>,
) -> Result<(), BatchError> {
    let shape = |input, array: &[u8], row_len: usize| {
        check_length(input, array, shots.saturating_mul(row_len)).map_err(BatchError::Shape)
    };
    shape(Input::Syndrome, syndromes, syndrome_len)?;
    shape(Input::Correction, corrections, correction_len)?;
    if let Some(erasures) = erasures {
        shape(Input::Erasure, erasures, erasure_len)?;
    }

    #[cfg(feature = "tracing")]
    let _span = tracing::debug_span!("decode_batch", shots).entered();
    for shot in 0..shots {
        let row = |len: usize| shot * len..(shot + 1) * len;
        decode(
            &syndromes[row(syndrome_len)],
            erasures.map(|erasures| &erasures[row(erasure_len)]),
            &mut corrections[row(correction_len)],
        )
        .map_err(|source| BatchError::Shot { shot, source })?;
    }
    Ok(())
}

fn check_length(input: Input, array: &[u8], expected: usize) -> Result<(), DecodeError> {
    if array.len() == expected {
        Ok(())
    } else {
        Err(DecodeError::Length {
            input,
            expected,
            actual: array.len(),
        })
    }
}

fn check_binary(input: Input, array: &[u8]) -> Result<(), DecodeError> {
    // The fold has no early exit, so it vectorizes; the search for the culprit runs only on failure.
    if array.iter().fold(0, |bits, &value| bits | value) <= 1 {
        return Ok(());
    }
    let index = array
        .iter()
        .position(|&value| value > 1)
        .expect("some entry exceeds 1");
    Err(DecodeError::NotBinary {
        input,
        index,
        value: array[index],
    })
}
