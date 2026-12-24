#![doc = include_str!("../README.md")]

mod graph;
pub use graph::{DecodingGraph, GraphError, Incidence};

mod limits;
pub use limits::*;

mod toric;
pub use toric::{LatticeError, ToricLattice};
