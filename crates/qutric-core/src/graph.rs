//! A general graph of checks and error locations, in contiguous arrays.
//!
//! The incidences of all nodes sit in one array, in the compressed sparse row layout. Parallel
//! edges are allowed, because the L = 2 toric lattice has them. So an edge is identified by its ID,
//! never by its endpoints.
//!
//! Edges have a direction, which only qutrits use: an error of power p on an edge adds p to the
//! outcome of the edge's first endpoint and subtracts p from that of its second, modulo 3.

use crate::{EDGES_MAX, NODES_MAX};

/// One edge as seen from one of its endpoints.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Incidence {
    /// The edge ID.
    pub edge: u32,
    /// The endpoint at the other side of the edge.
    pub neighbor: u32,
}

/// An immutable graph of checks (nodes) and error locations (edges).
///
/// Every endpoint is below [`node_count`](Self::node_count), no edge is a self-loop, and the
/// incidences of each node are in increasing edge ID.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DecodingGraph {
    /// Endpoints of each edge, indexed by edge ID.
    endpoints: Vec<[u32; 2]>,
    /// `offsets[node]..offsets[node + 1]` is the range of a node in `incidences`.
    offsets: Vec<u32>,
    incidences: Vec<Incidence>,
}

/// Why a [`DecodingGraph`] could not be built.
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum GraphError {
    /// The node count exceeds [`NODES_MAX`].
    #[error("graph has {node_count} nodes; the limit is {NODES_MAX}")]
    TooManyNodes {
        /// Requested node count.
        node_count: usize,
    },
    /// The edge count exceeds [`EDGES_MAX`].
    #[error("graph has {edge_count} edges; the limit is {EDGES_MAX}")]
    TooManyEdges {
        /// Requested edge count.
        edge_count: usize,
    },
    /// An edge names a node that does not exist.
    #[error("edge {edge} joins node {node}, but the graph has {node_count} nodes")]
    NodeOutOfRange {
        /// The edge ID.
        edge: usize,
        /// The missing node.
        node: u32,
        /// The graph's node count.
        node_count: usize,
    },
    /// An edge joins a node to itself, so it could never flip a check.
    #[error("edge {edge} joins node {node} to itself")]
    SelfLoop {
        /// The edge ID.
        edge: usize,
        /// The node at both ends.
        node: u32,
    },
}

impl DecodingGraph {
    /// Builds a graph whose edge IDs are the positions in `endpoints`.
    ///
    /// # Errors
    ///
    /// Fails if the graph is too large, or if an edge is a self-loop or names a missing node.
    pub fn new(node_count: usize, endpoints: Vec<[u32; 2]>) -> Result<Self, GraphError> {
        if node_count > NODES_MAX {
            return Err(GraphError::TooManyNodes { node_count });
        }
        if endpoints.len() > EDGES_MAX {
            return Err(GraphError::TooManyEdges { edge_count: endpoints.len() });
        }

        let offsets = Self::count_offsets(node_count, &endpoints)?;
        assert_eq!(offsets.len(), node_count + 1);
        assert_eq!(offsets[node_count] as usize, 2 * endpoints.len());

        // Filling in edge order leaves each node's incidences sorted by edge ID.
        let mut cursors = offsets.clone();
        let mut incidences = vec![Incidence { edge: 0, neighbor: 0 }; 2 * endpoints.len()];
        for (edge, &[first, second]) in (0u32..).zip(&endpoints) {
            for (node, neighbor) in [(first, second), (second, first)] {
                let cursor = &mut cursors[node as usize];
                incidences[*cursor as usize] = Incidence { edge, neighbor };
                *cursor += 1;
            }
        }
        assert_eq!(cursors[..node_count], offsets[1..], "every range is full");
        Ok(Self { endpoints, offsets, incidences })
    }

    /// Checks every edge, and returns where the range of each node starts, with the end appended.
    fn count_offsets(node_count: usize, endpoints: &[[u32; 2]]) -> Result<Vec<u32>, GraphError> {
        // `offsets[node + 1]` first counts the degree of the node. The prefix sum then turns the
        // counts into offsets.
        let mut offsets = vec![0u32; node_count + 1];
        for (edge, &[first, second]) in endpoints.iter().enumerate() {
            for node in [first, second] {
                if node as usize >= node_count {
                    return Err(GraphError::NodeOutOfRange { edge, node, node_count });
                }
                offsets[node as usize + 1] += 1;
            }
            if first == second {
                return Err(GraphError::SelfLoop { edge, node: first });
            }
        }
        for node in 0..node_count {
            offsets[node + 1] += offsets[node];
        }
        Ok(offsets)
    }

    /// Number of nodes.
    #[must_use]
    pub const fn node_count(&self) -> usize {
        self.offsets.len() - 1
    }

    /// Number of edges.
    #[must_use]
    pub const fn edge_count(&self) -> usize {
        self.endpoints.len()
    }

    /// The two endpoints of an edge, in the order given to [`new`](Self::new).
    #[inline]
    #[must_use]
    pub fn endpoints(&self, edge: u32) -> [u32; 2] {
        self.endpoints[edge as usize]
    }

    /// The edges at a node, in increasing edge ID.
    #[inline]
    #[must_use]
    pub fn incidences(&self, node: u32) -> &[Incidence] {
        let node = node as usize;
        &self.incidences[self.offsets[node] as usize..self.offsets[node + 1] as usize]
    }

    /// Number of edges at a node.
    #[inline]
    #[must_use]
    pub fn degree(&self, node: u32) -> u32 {
        self.offsets[node as usize + 1] - self.offsets[node as usize]
    }
}
