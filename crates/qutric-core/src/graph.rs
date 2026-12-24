use std::{error::Error, fmt};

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
/// Every endpoint is below [`node_count`](Self::node_count), no edge is a self-loop, and the incidences of
/// each node are in increasing edge ID.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DecodingGraph {
    /// Endpoints of each edge, indexed by edge ID.
    endpoints: Vec<[u32; 2]>,
    /// `offsets[v]..offsets[v + 1]` is the range of node `v` in `incidences`.
    offsets: Vec<u32>,
    incidences: Vec<Incidence>,
}

impl DecodingGraph {
    /// Largest accepted node count.
    pub const MAX_NODES: usize = 1 << 24;
    /// Largest accepted edge count.
    pub const MAX_EDGES: usize = 1 << 26;

    /// Builds a graph whose edge IDs are the positions in `endpoints`.
    pub fn new(node_count: usize, endpoints: Vec<[u32; 2]>) -> Result<Self, GraphError> {
        if node_count > Self::MAX_NODES {
            return Err(GraphError::TooManyNodes { node_count });
        }
        if endpoints.len() > Self::MAX_EDGES {
            return Err(GraphError::TooManyEdges {
                edge_count: endpoints.len(),
            });
        }

        // `offsets[v + 1]` first counts the degree of `v`; the prefix sum then turns counts into offsets.
        let mut offsets = vec![0u32; node_count + 1];
        for (edge, &[a, b]) in endpoints.iter().enumerate() {
            for node in [a, b] {
                if node as usize >= node_count {
                    return Err(GraphError::NodeOutOfRange {
                        edge,
                        node,
                        node_count,
                    });
                }
            }
            if a == b {
                return Err(GraphError::SelfLoop { edge, node: a });
            }
            offsets[a as usize + 1] += 1;
            offsets[b as usize + 1] += 1;
        }
        for v in 0..node_count {
            offsets[v + 1] += offsets[v];
        }

        // Filling in edge order leaves each node's incidences sorted by edge ID.
        let mut cursor = offsets.clone();
        let mut incidences = vec![
            Incidence {
                edge: 0,
                neighbor: 0
            };
            2 * endpoints.len()
        ];
        for (edge, &[a, b]) in endpoints.iter().enumerate() {
            for (node, neighbor) in [(a, b), (b, a)] {
                let slot = &mut cursor[node as usize];
                incidences[*slot as usize] = Incidence {
                    edge: edge as u32,
                    neighbor,
                };
                *slot += 1;
            }
        }
        Ok(Self {
            endpoints,
            offsets,
            incidences,
        })
    }

    /// Number of nodes.
    pub const fn node_count(&self) -> usize {
        self.offsets.len() - 1
    }

    /// Number of edges.
    pub const fn edge_count(&self) -> usize {
        self.endpoints.len()
    }

    /// The two endpoints of an edge.
    #[inline]
    pub fn endpoints(&self, edge: u32) -> [u32; 2] {
        self.endpoints[edge as usize]
    }

    /// The edges at a node, in increasing edge ID.
    #[inline]
    pub fn incidences(&self, node: u32) -> &[Incidence] {
        let node = node as usize;
        &self.incidences[self.offsets[node] as usize..self.offsets[node + 1] as usize]
    }

    /// Number of edges at a node.
    #[inline]
    pub fn degree(&self, node: u32) -> u32 {
        self.offsets[node as usize + 1] - self.offsets[node as usize]
    }
}

/// Why a [`DecodingGraph`] could not be built.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GraphError {
    /// The node count exceeds [`DecodingGraph::MAX_NODES`].
    TooManyNodes {
        /// Requested node count.
        node_count: usize,
    },
    /// The edge count exceeds [`DecodingGraph::MAX_EDGES`].
    TooManyEdges {
        /// Requested edge count.
        edge_count: usize,
    },
    /// An edge names a node that does not exist.
    NodeOutOfRange {
        /// The edge ID.
        edge: usize,
        /// The missing node.
        node: u32,
        /// The graph's node count.
        node_count: usize,
    },
    /// An edge joins a node to itself, so it could never flip a check.
    SelfLoop {
        /// The edge ID.
        edge: usize,
        /// The node at both ends.
        node: u32,
    },
}

impl fmt::Display for GraphError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooManyNodes { node_count } => {
                write!(
                    f,
                    "graph has {node_count} nodes; the limit is {}",
                    DecodingGraph::MAX_NODES
                )
            }
            Self::TooManyEdges { edge_count } => {
                write!(
                    f,
                    "graph has {edge_count} edges; the limit is {}",
                    DecodingGraph::MAX_EDGES
                )
            }
            Self::NodeOutOfRange {
                edge,
                node,
                node_count,
            } => {
                write!(
                    f,
                    "edge {edge} joins node {node}, but the graph has {node_count} nodes"
                )
            }
            Self::SelfLoop { edge, node } => write!(f, "edge {edge} joins node {node} to itself"),
        }
    }
}

impl Error for GraphError {}
