//! Why an input was rejected.

use core::fmt;

/// Names a decoder argument in an error.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Input {
    /// The check outcomes.
    Syndrome,
    /// The erased-edge mask.
    Erasure,
    /// The output buffer.
    Correction,
}

/// Why a shot could not be decoded.
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum DecodeError {
    /// An argument has the wrong number of entries.
    #[error("{input} must have {expected} entries, got {actual}")]
    Length {
        /// The argument.
        input: Input,
        /// Entries the decoder needs.
        expected: usize,
        /// Entries the caller passed.
        actual: usize,
    },
    /// An argument holds a value other than 0 or 1.
    #[error("{input} entries must be 0 or 1, got {value} at index {index}")]
    NotBinary {
        /// The argument.
        input: Input,
        /// Position of the first such value.
        index: usize,
        /// The value.
        value: u8,
    },
    /// A qutrit argument holds a value above 2.
    #[error("{input} entries must be 0, 1 or 2, got {value} at index {index}")]
    NotTernary {
        /// The argument.
        input: Input,
        /// Position of the first such value.
        index: usize,
        /// The value.
        value: u8,
    },
    /// A connected component of the graph holds an odd number of defects, so no error could have
    /// caused the syndrome.
    #[error(
        "no error produces this syndrome: the checks connected to check {check} have odd parity"
    )]
    Unsatisfiable {
        /// Syndrome index of the lowest check in that component.
        check: usize,
    },
    /// The qutrit outcomes in a connected component of the graph do not sum to 0 modulo 3, so no
    /// error could have caused the syndrome.
    #[error(
        "no error produces this syndrome: the outcomes of the checks connected to check {check} do \
         not sum to 0 modulo 3"
    )]
    Charged {
        /// Syndrome index of the lowest check in that component.
        check: usize,
    },
}

/// The first failure in a batch. Rows before `shot` hold their corrections.
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum BatchError {
    /// An array does not hold a whole row for every shot.
    #[error("batch {0}")]
    Shape(DecodeError),
    /// One shot failed.
    #[error("shot {shot}: {source}")]
    Shot {
        /// Row of the failed shot.
        shot: usize,
        /// Why it failed. Indices are within the row.
        source: DecodeError,
    },
}

/// Why the logical operators of a [`LogicalDecoder`](crate::LogicalDecoder) were rejected.
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum LogicalsError {
    /// There are more than a crossing mask holds.
    #[error("{logical_count} logical operators; the limit is {limit}")]
    TooMany {
        /// Requested number of logical operators.
        logical_count: usize,
        /// The most that this kind of decoder tracks.
        limit: usize,
    },
    /// There is not one entry per logical operator and edge.
    #[error("logicals must have {expected} entries, got {actual}")]
    Length {
        /// Entries needed.
        expected: usize,
        /// Entries given.
        actual: usize,
    },
    /// An entry is not a power that an edge can have.
    #[error(
        "logicals entry {index} is {value}, not {}",
        if *.power_max == 1 { "0 or 1" } else { "0, 1 or 2" }
    )]
    InvalidPower {
        /// Position of the entry.
        index: usize,
        /// The entry.
        value: u8,
        /// The largest valid entry.
        power_max: u8,
    },
}

impl fmt::Display for Input {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Syndrome => "syndrome",
            Self::Erasure => "erasure",
            Self::Correction => "correction",
        })
    }
}
