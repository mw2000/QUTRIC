//! The toric lattice, and the graph on which each of its sectors is decoded.

use crate::{DISTANCE_MAX, DISTANCE_MIN, DecodingGraph};

/// The L×L square lattice on a torus, with one data qubit or qutrit on each of its 2L² edges.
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

    /// Number of data qubits or qutrits, 2L².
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
    ///
    /// Each edge starts at the star that has coefficient +1 on it in `docs/qutrit-conventions.md`.
    #[must_use]
    pub fn primal_graph(&self) -> DecodingGraph {
        // h(r, c) runs from vertex (r, c) to (r, c+1), and v(r, c) from (r, c) to (r+1, c).
        self.sector_graph([[0, 0], [0, 1]], [[0, 0], [1, 0]])
    }

    /// The graph on which plaquette outcomes locate X errors. Nodes are plaquettes and edges are
    /// qubits.
    ///
    /// Each edge starts at the plaquette that has coefficient +1 on it.
    #[must_use]
    pub fn dual_graph(&self) -> DecodingGraph {
        // h(r, c) runs from plaquette (r, c) to (r-1, c), and v(r, c) from (r, c-1) to (r, c).
        let back = self.distance - 1;
        self.sector_graph([[0, 0], [back, 0]], [[0, back], [0, 0]])
    }

    /// Builds a graph from the (row, column) steps that lead from the cell of an edge to the edge's
    /// first and second endpoint, for horizontal and then vertical edges.
    fn sector_graph(self, horizontal: [[u32; 2]; 2], vertical: [[u32; 2]; 2]) -> DecodingGraph {
        let distance = self.distance;
        let mut endpoints = Vec::with_capacity(self.qubit_count());
        for steps in [horizontal, vertical] {
            for row in 0..distance {
                for column in 0..distance {
                    endpoints.push(steps.map(|[row_step, column_step]| {
                        let row = (row + row_step) % distance;
                        let column = (column + column_step) % distance;
                        row * distance + column
                    }));
                }
            }
        }
        assert_eq!(endpoints.len(), self.qubit_count());
        DecodingGraph::new(self.checks_per_sector(), endpoints)
            .expect("a lattice within the distance limits is a valid graph")
    }
}
