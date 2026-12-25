#![doc = include_str!("../README.md")]

mod clustering;
mod clusters;
mod error;
mod lattice;
mod matching;
mod python;

pub use clustering::{Annihilation, ClusteringDecoder, Levels};
pub use error::BaselineError;
pub use lattice::{DIMENSION_MAX, DISTANCE_MAX, LAYERS_MAX, Lattice, Site};
pub use matching::MatchingDecoder;
