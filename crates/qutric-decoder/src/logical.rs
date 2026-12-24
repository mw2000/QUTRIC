use std::{error::Error, fmt, time::Instant};

use qutric_core::DecodingGraph;

use crate::{
    BatchError, DecodeError, DecodeMetrics, Growth, UnionFindDecoder, Workspace,
    decoder::{check_inputs, decode_rows},
};

/// Predicts which logical operators the error flipped, without writing a correction.
///
/// The prediction always equals the logical flips of the correction that [`UnionFindDecoder`] returns for the
/// same graph and growth. It is faster because it peels only when a cluster wraps around a logical operator.
#[derive(Clone, Debug)]
pub struct LogicalDecoder {
    decoder: UnionFindDecoder,
    logical_count: usize,
    /// Bit i of an edge's mask is set if the edge flips logical i.
    crossings: Vec<u8>,
}

impl LogicalDecoder {
    /// Largest number of logical operators.
    pub const MAX_LOGICALS: usize = 8;

    /// Creates a decoder that owns its graph.
    ///
    /// `logicals` has one row per logical operator and one column per edge, stored row by row. An entry is 1
    /// if an error on that edge flips that logical, and 0 otherwise.
    pub fn new(
        graph: DecodingGraph,
        growth: Growth,
        logical_count: usize,
        logicals: &[u8],
    ) -> Result<Self, LogicalsError> {
        let edges = graph.edge_count();
        if logical_count > Self::MAX_LOGICALS {
            return Err(LogicalsError::TooMany { logical_count });
        }
        if logicals.len() != logical_count * edges {
            return Err(LogicalsError::Length {
                expected: logical_count * edges,
                actual: logicals.len(),
            });
        }
        let mut crossings = vec![0; edges];
        for (index, &value) in logicals.iter().enumerate() {
            if value > 1 {
                return Err(LogicalsError::NotBinary { index, value });
            }
            crossings[index % edges] |= value << (index / edges);
        }
        Ok(Self {
            decoder: UnionFindDecoder::new(graph, growth),
            logical_count,
            crossings,
        })
    }

    /// The decoding graph.
    pub const fn graph(&self) -> &DecodingGraph {
        self.decoder.graph()
    }

    /// Entries in one prediction.
    pub const fn logical_count(&self) -> usize {
        self.logical_count
    }

    /// Allocates a workspace for this decoder.
    pub fn workspace(&self) -> Workspace {
        self.decoder.workspace()
    }

    /// Writes one 0 or 1 per logical operator. On failure `flips` is unchanged.
    ///
    /// # Panics
    ///
    /// If `workspace` is smaller than the graph.
    pub fn decode(
        &self,
        workspace: &mut Workspace,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        flips: &mut [u8],
    ) -> Result<(), DecodeError> {
        self.decode_flips::<false>(workspace, syndrome, erasure, flips)
            .map(|_| ())
    }

    /// Like [`decode`](Self::decode), and also counts and times the work. `peeled_edges` is zero unless a
    /// cluster wrapped.
    pub fn decode_with_metrics(
        &self,
        workspace: &mut Workspace,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        flips: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        self.decode_flips::<true>(workspace, syndrome, erasure, flips)
    }

    /// Decodes `shots` rows stored one after another in each array. Stops at the first failed shot.
    pub fn decode_batch(
        &self,
        workspace: &mut Workspace,
        shots: usize,
        syndromes: &[u8],
        erasures: Option<&[u8]>,
        flips: &mut [u8],
    ) -> Result<(), BatchError> {
        let graph = self.graph();
        decode_rows(
            shots,
            (syndromes, graph.node_count()),
            (erasures, graph.edge_count()),
            (flips, self.logical_count),
            |syndrome, erasure, flips| self.decode(workspace, syndrome, erasure, flips),
        )
    }

    fn decode_flips<const METRICS: bool>(
        &self,
        workspace: &mut Workspace,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        flips: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        let graph = self.graph();
        check_inputs(
            (syndrome, graph.node_count()),
            (erasure, graph.edge_count()),
            (flips, self.logical_count),
        )?;
        let start = METRICS.then(Instant::now);
        let growth = self.decoder.growth();
        let (mask, mut metrics) =
            workspace.decode_flips::<METRICS>(graph, growth, syndrome, erasure, &self.crossings)?;
        for (i, flip) in flips.iter_mut().enumerate() {
            *flip = mask >> i & 1;
        }
        if let Some(start) = start {
            metrics.decoding_ns = u64::try_from(start.elapsed().as_nanos()).unwrap_or(u64::MAX);
        }
        Ok(metrics)
    }
}

/// Why the logical operators of a [`LogicalDecoder`] were rejected.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LogicalsError {
    /// There are more than [`LogicalDecoder::MAX_LOGICALS`].
    TooMany {
        /// Requested number of logical operators.
        logical_count: usize,
    },
    /// There is not one entry per logical operator and edge.
    Length {
        /// Entries needed.
        expected: usize,
        /// Entries given.
        actual: usize,
    },
    /// An entry is neither 0 nor 1.
    NotBinary {
        /// Position of the entry.
        index: usize,
        /// The entry.
        value: u8,
    },
}

impl fmt::Display for LogicalsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooMany { logical_count } => write!(
                f,
                "{logical_count} logical operators; the limit is {}",
                LogicalDecoder::MAX_LOGICALS
            ),
            Self::Length { expected, actual } => {
                write!(f, "logicals must have {expected} entries, got {actual}")
            }
            Self::NotBinary { index, value } => {
                write!(f, "logicals entry {index} is {value}, not 0 or 1")
            }
        }
    }
}

impl Error for LogicalsError {}
