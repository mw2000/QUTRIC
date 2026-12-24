//! The toric lattice, and the graph on which each of its sectors is decoded.

use crate::{DISTANCE_MAX, DISTANCE_MIN, DecodingGraph};

/// The L×L square lattice on a torus, with one data qubit on each of its 2L² edges.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ToricLattice {
    distance: u32,
}

/// The requested code distance is outside the supported range.
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
#[error("distance must be between {DISTANCE_MIN} and {DISTANCE_MAX}, got {distance}")]
pub struct LatticeError {
    /// The rejected distance.
    pub distance: usize,
}

impl ToricLattice {
    /// Creates the lattice for code distance L.
    ///
    /// # Errors
    ///
    /// Fails unless the distance is from [`DISTANCE_MIN`] to [`DISTANCE_MAX`].
    pub fn new(distance: usize) -> Result<Self, LatticeError> {
        if !(DISTANCE_MIN..=DISTANCE_MAX).contains(&distance) {
            return Err(LatticeError { distance });
        }
        let distance = u32::try_from(distance).expect("bounded by DISTANCE_MAX");
        Ok(Self { distance })
    }

    /// The code distance L.
    #[must_use]
    pub const fn distance(&self) -> usize {
        self.distance as usize
    }

    /// Number of data qubits, 2L².
    #[must_use]
    pub const fn qubit_count(&self) -> usize {
        2 * self.checks_per_sector()
    }

    /// Number of star checks, which is also the number of plaquette checks, L².
    #[must_use]
    pub const fn checks_per_sector(&self) -> usize {
        self.distance() * self.distance()
    }

    /// The graph on which star outcomes locate Z errors. Nodes are vertices and edges are qubits.
    #[must_use]
    pub fn primal_graph(&self) -> DecodingGraph {
        // h(r, c) joins vertices (r, c) and (r, c+1); v(r, c) joins (r, c) and (r+1, c).
        self.sector_graph([0, 1], [1, 0])
    }

    /// The graph on which plaquette outcomes locate X errors. Nodes are plaquettes and edges are
    /// qubits.
    #[must_use]
    pub fn dual_graph(&self) -> DecodingGraph {
        // h(r, c) joins plaquettes (r, c) and (r-1, c); v(r, c) joins (r, c) and (r, c-1).
        self.sector_graph([self.distance - 1, 0], [0, self.distance - 1])
    }

    /// Builds a graph in which the edge at cell (r, c) joins that cell to the one displaced by the
    /// given (row, column) step, for horizontal and then vertical edges.
    fn sector_graph(self, horizontal: [u32; 2], vertical: [u32; 2]) -> DecodingGraph {
        let distance = self.distance;
        let mut endpoints = Vec::with_capacity(self.qubit_count());
        for [row_step, column_step] in [horizontal, vertical] {
            assert_eq!(row_step.min(column_step), 0, "a step moves along one axis");
            for row in 0..distance {
                for column in 0..distance {
                    let row_next = (row + row_step) % distance;
                    let column_next = (column + column_step) % distance;
                    endpoints.push([row * distance + column, row_next * distance + column_next]);
                }
            }
        }
        assert_eq!(endpoints.len(), self.qubit_count());
        DecodingGraph::new(self.checks_per_sector(), endpoints)
            .expect("a lattice within the distance limits is a valid graph")
    }
}
