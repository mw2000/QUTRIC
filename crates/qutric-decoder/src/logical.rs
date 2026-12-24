//! Predicting logical flips without a correction.
//!
//! Experiments that count logical failures need only the logical operators that the correction
//! flips. Each node stores which logical operators the path to its parent crosses. When an odd
//! cluster is absorbed by another, the crossings on the path between their old roots are added to
//! the prediction. If a grown edge closes a loop that crosses a logical operator an odd number of
//! times, the cluster wraps around the torus and the result depends on the forest, so the decoder
//! peels that shot. `Workspace::decode_flips` has the argument.
//!
//! Under [`Forest::Joining`] the paths follow the forest itself, so nothing is ever peeled.

use std::time::Instant;

use qutric_core::{DecodingGraph, LOGICALS_MAX};

use crate::workspace::Shot;
use crate::{
    BatchError, DecodeError, DecodeMetrics, Forest, Growth, LogicalsError, ShotShape,
    UnionFindDecoder, Workspace,
};

/// Predicts which logical operators the error flipped, without writing a correction.
///
/// The prediction always equals the logical flips of the correction that [`UnionFindDecoder`]
/// returns for the same graph, growth and forest. It is faster because it peels only when a cluster
/// wraps around a logical operator, and never under [`Forest::Joining`].
#[derive(Clone, Debug)]
pub struct LogicalDecoder {
    decoder: UnionFindDecoder,
    logical_count: usize,
    /// Bit i of an edge's mask is set if the edge flips logical i.
    crossings: Vec<u8>,
}

impl LogicalDecoder {
    /// Creates a decoder that owns its graph.
    ///
    /// `logicals` has one row per logical operator and one column per edge, stored row by row. An
    /// entry is 1 if an error on that edge flips that logical, and 0 otherwise.
    ///
    /// # Errors
    ///
    /// Fails on more than [`LOGICALS_MAX`] operators, a wrong length, or an entry above 1.
    pub fn new(
        graph: DecodingGraph,
        growth: Growth,
        forest: Forest,
        logical_count: usize,
        logicals: &[u8],
    ) -> Result<Self, LogicalsError> {
        if logical_count > LOGICALS_MAX {
            return Err(LogicalsError::TooMany { logical_count });
        }
        let edge_count = graph.edge_count();
        let expected = logical_count * edge_count;
        if logicals.len() != expected {
            return Err(LogicalsError::Length { expected, actual: logicals.len() });
        }
        let mut crossings = vec![0; edge_count];
        for (index, &value) in logicals.iter().enumerate() {
            if value > 1 {
                return Err(LogicalsError::NotBinary { index, value });
            }
            crossings[index % edge_count] |= value << (index / edge_count);
        }
        Ok(Self { decoder: UnionFindDecoder::new(graph, growth, forest), logical_count, crossings })
    }

    /// The decoding graph.
    #[must_use]
    pub const fn graph(&self) -> &DecodingGraph {
        self.decoder.graph()
    }

    /// Array lengths of one shot.
    #[must_use]
    pub const fn shape(&self) -> ShotShape {
        let mut shape = self.decoder.shape();
        shape.output_len = self.logical_count;
        shape
    }

    /// Allocates a workspace for this decoder.
    #[must_use]
    pub fn workspace(&self) -> Workspace {
        self.decoder.workspace()
    }

    /// Writes one 0 or 1 per logical operator. Panics if `workspace` is too small.
    ///
    /// # Errors
    ///
    /// Fails on an invalid argument or an unsatisfiable syndrome, and leaves `flips` unchanged.
    pub fn decode(
        &self,
        workspace: &mut Workspace,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        flips: &mut [u8],
    ) -> Result<(), DecodeError> {
        self.decode_flips::<false>(workspace, syndrome, erasure, flips)?;
        Ok(())
    }

    /// Like [`decode`](Self::decode), and also counts and times the work. `peeled_edges` is zero
    /// unless a cluster wrapped.
    ///
    /// # Errors
    ///
    /// As for [`decode`](Self::decode).
    pub fn decode_with_metrics(
        &self,
        workspace: &mut Workspace,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        flips: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        self.decode_flips::<true>(workspace, syndrome, erasure, flips)
    }

    /// Decodes `shots` rows stored one after another in each array.
    ///
    /// # Errors
    ///
    /// Stops at the first failed shot.
    pub fn decode_batch(
        &self,
        workspace: &mut Workspace,
        shots: usize,
        syndromes: &[u8],
        erasures: Option<&[u8]>,
        flips: &mut [u8],
    ) -> Result<(), BatchError> {
        self.shape().decode_rows(shots, syndromes, erasures, flips, |syndrome, erasure, flips| {
            self.decode(workspace, syndrome, erasure, flips)
        })
    }

    fn decode_flips<const METRICS: bool>(
        &self,
        workspace: &mut Workspace,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        flips: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        self.shape().check_inputs(syndrome, erasure, flips)?;
        let start = METRICS.then(Instant::now);
        let (growth, forest) = (self.decoder.growth(), self.decoder.forest());
        let shot = Shot { graph: self.graph(), growth, forest, syndrome, erasure };
        let (mask, metrics) = workspace.decode_flips::<METRICS>(&shot, &self.crossings)?;
        assert!(u32::from(mask) < 1 << self.logical_count, "a flip belongs to no logical");
        for (logical, flip) in flips.iter_mut().enumerate() {
            *flip = (mask >> logical) & 1;
        }
        Ok(match start {
            Some(start) => metrics.finish(start),
            None => metrics,
        })
    }
}
