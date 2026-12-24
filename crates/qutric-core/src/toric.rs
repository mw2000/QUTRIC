use std::{error::Error, fmt};

use crate::DecodingGraph;

/// The L×L square lattice on a torus, with one data qubit on each of its 2L² edges.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ToricLattice {
    distance: u32,
}

impl ToricLattice {
    /// Smallest code distance.
    pub const MIN_DISTANCE: usize = 2;
    /// Largest code distance, which bounds a lattice at 2²¹ qubits.
    pub const MAX_DISTANCE: usize = 1024;

    /// Creates the lattice for code distance L.
    pub fn new(distance: usize) -> Result<Self, LatticeError> {
        if (Self::MIN_DISTANCE..=Self::MAX_DISTANCE).contains(&distance) {
            Ok(Self {
                distance: distance as u32,
            })
        } else {
            Err(LatticeError { distance })
        }
    }

    /// The code distance L.
    pub const fn distance(&self) -> usize {
        self.distance as usize
    }

    /// Number of data qubits, 2L².
    pub const fn qubit_count(&self) -> usize {
        2 * self.checks_per_sector()
    }

    /// Number of star checks, which is also the number of plaquette checks, L².
    pub const fn checks_per_sector(&self) -> usize {
        self.distance() * self.distance()
    }

    /// The graph on which star outcomes locate Z errors. Nodes are vertices and edges are qubits.
    pub fn primal_graph(&self) -> DecodingGraph {
        // h(r, c) joins vertices (r, c) and (r, c+1); v(r, c) joins (r, c) and (r+1, c).
        self.sector_graph([0, 1], [1, 0])
    }

    /// The graph on which plaquette outcomes locate X errors. Nodes are plaquettes and edges are qubits.
    pub fn dual_graph(&self) -> DecodingGraph {
        // h(r, c) joins plaquettes (r, c) and (r-1, c); v(r, c) joins (r, c) and (r, c-1).
        self.sector_graph([self.distance - 1, 0], [0, self.distance - 1])
    }

    /// Builds a graph in which the edge at cell (r, c) joins that cell to the one displaced by the given
    /// (row, column) step, for horizontal and then vertical edges.
    fn sector_graph(&self, horizontal: [u32; 2], vertical: [u32; 2]) -> DecodingGraph {
        let l = self.distance;
        let mut endpoints = Vec::with_capacity(self.qubit_count());
        for [row_step, column_step] in [horizontal, vertical] {
            for r in 0..l {
                for c in 0..l {
                    let neighbor = (r + row_step) % l * l + (c + column_step) % l;
                    endpoints.push([r * l + c, neighbor]);
                }
            }
        }
        DecodingGraph::new(self.checks_per_sector(), endpoints)
            .expect("a toric lattice within the distance bounds is a valid decoding graph")
    }
}

/// The requested code distance is outside the supported range.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LatticeError {
    /// The rejected distance.
    pub distance: usize,
}

impl fmt::Display for LatticeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "distance must be between {} and {}, got {}",
            ToricLattice::MIN_DISTANCE,
            ToricLattice::MAX_DISTANCE,
            self.distance
        )
    }
}

impl Error for LatticeError {}
