//! Predicting logical flips without a correction.
//!
//! Experiments that count logical failures need only the logical operators that the correction
//! flips. Each node stores which logical operators the path to its parent crosses, and for qutrits
//! with what power. When a charged cluster is absorbed by another, the crossings on the path
//! between their old roots, times the charge, are added to the prediction. If a grown edge closes a
//! loop whose crossings of a logical operator do not cancel, the cluster wraps around the torus and
//! the result depends on the forest, so the decoder peels that shot.
//! `ChargeWorkspace::decode_flips` has the argument.
//!
//! Under [`Forest::Joining`] the paths follow the forest itself, so nothing is ever peeled.

use std::time::Instant;

use qutric_core::DecodingGraph;

use crate::workspace::Shot;
use crate::{
    BatchError, Charge, ChargeWorkspace, DecodeError, DecodeMetrics, Forest, GraphDecoder, Growth,
    LogicalsError, Parity, ShotShape, Trit,
};

/// Predicts which logical operators the error flipped, without writing a correction.
///
/// The prediction always equals the logical flips of the correction that [`GraphDecoder`]
/// returns for the same graph, growth and forest. It is faster because it peels only when a cluster
/// wraps around a logical operator, and never under [`Forest::Joining`].
#[derive(Clone, Debug)]
pub struct FlipDecoder<C> {
    decoder: GraphDecoder<C>,
    logical_count: usize,
    /// One mask per edge, with a lane for each logical operator (see [`Charge`]).
    crossings: Vec<u8>,
}

/// Logical-only decoder for qubits.
pub type LogicalDecoder = FlipDecoder<Parity>;

/// Logical-only decoder for qutrits.
pub type QutritLogicalDecoder = FlipDecoder<Trit>;

impl<C: Charge> FlipDecoder<C> {
    /// Creates a decoder that owns its graph.
    ///
    /// `logicals` has one row per logical operator and one column per edge, stored row by row. An
    /// entry is the power with which an error of power 1 on that edge acts on that logical: 0 or 1
    /// for qubits, and 0, 1 or 2 for qutrits.
    ///
    /// # Errors
    ///
    /// Fails on more than [`Charge::LOGICALS_MAX`] operators, a wrong length, or a larger entry.
    pub fn new(
        graph: DecodingGraph,
        growth: Growth,
        forest: Forest,
        logical_count: usize,
        logicals: &[u8],
    ) -> Result<Self, LogicalsError> {
        if logical_count > C::LOGICALS_MAX {
            return Err(LogicalsError::TooMany { logical_count, limit: C::LOGICALS_MAX });
        }
        let edge_count = graph.edge_count();
        let expected = logical_count * edge_count;
        if logicals.len() != expected {
            return Err(LogicalsError::Length { expected, actual: logicals.len() });
        }
        let mut crossings = vec![0; edge_count];
        for (index, &value) in logicals.iter().enumerate() {
            if value > C::POWER_MAX {
                let power_max = C::POWER_MAX;
                return Err(LogicalsError::InvalidPower { index, value, power_max });
            }
            crossings[index % edge_count] |= value << (index / edge_count * C::LANE_BITS);
        }
        Ok(Self { decoder: GraphDecoder::new(graph, growth, forest), logical_count, crossings })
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
    pub fn workspace(&self) -> ChargeWorkspace<C> {
        self.decoder.workspace()
    }

    /// Writes the power with which the correction acts on each logical operator. Panics if
    /// `workspace` is too small.
    ///
    /// # Errors
    ///
    /// Fails on an invalid argument or an unsatisfiable syndrome, and leaves `flips` unchanged.
    pub fn decode(
        &self,
        workspace: &mut ChargeWorkspace<C>,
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
        workspace: &mut ChargeWorkspace<C>,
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
        workspace: &mut ChargeWorkspace<C>,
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
        workspace: &mut ChargeWorkspace<C>,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        flips: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        self.shape().check_inputs::<C>(syndrome, erasure, flips)?;
        let start = METRICS.then(Instant::now);
        let (growth, forest) = (self.decoder.growth(), self.decoder.forest());
        let shot = Shot { graph: self.graph(), growth, forest, syndrome, erasure };
        let (mask, metrics) = workspace.decode_flips::<METRICS>(&shot, &self.crossings)?;
        assert!(
            u32::from(mask) < 1 << (self.logical_count * C::LANE_BITS),
            "a flip belongs to no logical"
        );
        for (logical, flip) in flips.iter_mut().enumerate() {
            *flip = (mask >> (logical * C::LANE_BITS)) & ((1 << C::LANE_BITS) - 1);
        }
        Ok(match start {
            Some(start) => metrics.finish(start),
            None => metrics,
        })
    }
}
