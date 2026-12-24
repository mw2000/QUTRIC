use std::{error::Error, fmt};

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

impl fmt::Display for Input {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Syndrome => "syndrome",
            Self::Erasure => "erasure",
            Self::Correction => "correction",
        })
    }
}

/// Why a shot could not be decoded.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DecodeError {
    /// An argument has the wrong number of entries.
    Length {
        /// The argument.
        input: Input,
        /// Entries the decoder needs.
        expected: usize,
        /// Entries the caller passed.
        actual: usize,
    },
    /// An argument holds a value other than 0 or 1.
    NotBinary {
        /// The argument.
        input: Input,
        /// Position of the first such value.
        index: usize,
        /// The value.
        value: u8,
    },
    /// A connected component of the graph holds an odd number of defects, so no error could have caused
    /// the syndrome.
    Unsatisfiable {
        /// Syndrome index of the lowest check in that component.
        check: usize,
    },
}

impl fmt::Display for DecodeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Length {
                input,
                expected,
                actual,
            } => {
                write!(f, "{input} must have {expected} entries, got {actual}")
            }
            Self::NotBinary {
                input,
                index,
                value,
            } => {
                write!(
                    f,
                    "{input} entries must be 0 or 1, got {value} at index {index}"
                )
            }
            Self::Unsatisfiable { check } => write!(
                f,
                "no error produces this syndrome: the checks connected to check {check} have odd parity"
            ),
        }
    }
}

impl Error for DecodeError {}

/// The first failure in a batch. Rows before `shot` hold their corrections.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BatchError {
    /// An array does not hold a whole row for every shot.
    Shape(DecodeError),
    /// One shot failed.
    Shot {
        /// Row of the failed shot.
        shot: usize,
        /// Why it failed. Indices are within the row.
        source: DecodeError,
    },
}

impl fmt::Display for BatchError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Shape(source) => write!(f, "batch {source}"),
            Self::Shot { shot, source } => write!(f, "shot {shot}: {source}"),
        }
    }
}

impl Error for BatchError {}
