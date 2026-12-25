//! Errors for bad input.

use thiserror::Error;

/// Why a baseline decoder rejected its input.
#[derive(Debug, Error, PartialEq)]
pub enum BaselineError {
    /// A lattice size is out of range.
    #[error("{name} must lie in [{min}, {max}], got {value}")]
    Size {
        /// The parameter.
        name: &'static str,
        /// The rejected value.
        value: usize,
        /// Smallest accepted value.
        min: usize,
        /// Largest accepted value.
        max: usize,
    },
    /// A real parameter is out of range.
    #[error("{name} must lie strictly between 0 and 1, got {value}")]
    Fraction {
        /// The parameter.
        name: &'static str,
        /// The rejected value.
        value: f64,
    },
    /// The decoder is defined for perfect measurement only.
    #[error("the refined levels are defined for one layer, got {layers}")]
    RefinedLayers {
        /// The rejected layer count.
        layers: usize,
    },
    /// The syndrome has the wrong length.
    #[error("a syndrome must have {expected} charges, got {actual}")]
    SyndromeLength {
        /// Nodes of the decoding graph.
        expected: usize,
        /// Length of the input.
        actual: usize,
    },
    /// A charge is not a residue modulo the dimension.
    #[error("node {node} has charge {charge}, which is not below the dimension {dimension}")]
    Charge {
        /// The node.
        node: usize,
        /// The rejected charge.
        charge: u8,
        /// The modulus.
        dimension: usize,
    },
    /// No error can cause the syndrome.
    #[error("the charges sum to {total}, but every error creates a total charge of 0")]
    NotNeutral {
        /// The sum modulo the dimension.
        total: u8,
    },
}
