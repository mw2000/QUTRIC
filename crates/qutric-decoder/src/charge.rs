//! The charges that syndromes carry: a parity for qubits, and a number modulo 3 for qutrits.
//!
//! The decoders are generic over [`Charge`] and compiled once for each, so qubits pay nothing for
//! the signs that qutrits need.
//!
//! A crossing mask holds the power with which a path acts on each logical operator, in one lane per
//! operator. A lane has one bit for qubits and two bits, holding 0, 1 or 2, for qutrits.

use core::fmt::Debug;

use qutric_core::{DecodingGraph, LOGICALS_MAX, QUTRIT_LOGICALS_MAX};

use crate::{DecodeError, Input};

/// The charge of a check or a cluster. A cluster grows until its charge is neutral.
///
/// An error of power p on an edge adds p to the charge of the edge's first node and -p to that of
/// its second. For qubits the two signs are the same.
pub trait Charge: Copy + Debug + Eq + Send + Sync + 'static {
    /// The charge of a check without a defect.
    const NEUTRAL: Self;

    /// The largest check outcome, and the largest power of an error on one edge.
    const POWER_MAX: u8;

    /// Logical operators whose lanes fit a crossing mask.
    const LOGICALS_MAX: usize;

    /// The charge of a check whose outcome is a nonzero value up to [`POWER_MAX`](Self::POWER_MAX).
    fn from_outcome(outcome: u8) -> Self;

    /// The charge of two clusters together.
    #[must_use]
    fn plus(self, other: Self) -> Self;

    /// The power to apply to `edge` so that this charge leaves `node`, one of its ends, for the
    /// other end.
    fn power_from(self, graph: &DecodingGraph, edge: u32, node: u32) -> u8;

    /// The crossing mask of one path followed by another.
    fn add_crossings(first: u8, second: u8) -> u8;

    /// The crossing mask of a path walked backwards.
    fn reverse_crossing(crossing: u8) -> u8;

    /// The crossing mask of moving this charge, which is not neutral, along a path.
    fn scale_crossing(self, crossing: u8) -> u8;

    /// The error for an input entry above [`POWER_MAX`](Self::POWER_MAX).
    fn invalid_entry(input: Input, index: usize, value: u8) -> DecodeError;

    /// The error for a graph component whose charge is not neutral.
    fn unsatisfiable(check: usize) -> DecodeError;

    /// Bits in one lane of a crossing mask.
    const LANE_BITS: usize = u8::BITS as usize / Self::LOGICALS_MAX;
}

/// The charge of a qubit check: whether a cluster holds an odd number of defects.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Parity(bool);

/// The charge of a qutrit check: 0, 1 or 2, added modulo 3.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Trit(u8);

impl Charge for Parity {
    const NEUTRAL: Self = Self(false);
    const POWER_MAX: u8 = 1;
    const LOGICALS_MAX: usize = LOGICALS_MAX;

    #[inline]
    fn from_outcome(_outcome: u8) -> Self {
        Self(true)
    }

    #[inline]
    fn plus(self, other: Self) -> Self {
        Self(self.0 ^ other.0)
    }

    #[inline]
    fn power_from(self, _graph: &DecodingGraph, _edge: u32, _node: u32) -> u8 {
        1
    }

    #[inline]
    fn add_crossings(first: u8, second: u8) -> u8 {
        first ^ second
    }

    #[inline]
    fn reverse_crossing(crossing: u8) -> u8 {
        crossing
    }

    #[inline]
    fn scale_crossing(self, crossing: u8) -> u8 {
        crossing
    }

    fn invalid_entry(input: Input, index: usize, value: u8) -> DecodeError {
        DecodeError::NotBinary { input, index, value }
    }

    fn unsatisfiable(check: usize) -> DecodeError {
        DecodeError::Unsatisfiable { check }
    }
}

impl Trit {
    /// The low bit of every lane.
    const LANES: u8 = 0b0101_0101;

    /// Adds every second lane modulo 3. The empty lane above each holds the carry.
    #[inline]
    fn add_alternate_lanes(first: u8, second: u8) -> u8 {
        let sum = (first & 0x33) + (second & 0x33);
        // Adding 1 to a sum from 0 to 4 sets the bit of value 4 exactly when the sum is at least 3.
        let wrapped = ((sum + 0x11) & 0x44) >> 2;
        sum - 3 * wrapped
    }
}

impl Charge for Trit {
    const NEUTRAL: Self = Self(0);
    const POWER_MAX: u8 = 2;
    const LOGICALS_MAX: usize = QUTRIT_LOGICALS_MAX;

    #[inline]
    fn from_outcome(outcome: u8) -> Self {
        Self(outcome)
    }

    #[inline]
    fn plus(self, other: Self) -> Self {
        let sum = self.0 + other.0;
        Self(if sum >= 3 { sum - 3 } else { sum })
    }

    #[inline]
    fn power_from(self, graph: &DecodingGraph, edge: u32, node: u32) -> u8 {
        if graph.endpoints(edge)[0] == node { self.0 } else { 3 - self.0 }
    }

    #[inline]
    fn add_crossings(first: u8, second: u8) -> u8 {
        Self::add_alternate_lanes(first, second)
            | Self::add_alternate_lanes(first >> 2, second >> 2) << 2
    }

    #[inline]
    fn reverse_crossing(crossing: u8) -> u8 {
        // Negation modulo 3 exchanges 1 and 2, which are the two bits of a lane.
        (crossing & Self::LANES) << 1 | (crossing >> 1) & Self::LANES
    }

    #[inline]
    fn scale_crossing(self, crossing: u8) -> u8 {
        // Two is minus one, modulo 3.
        if self.0 == 1 { crossing } else { Self::reverse_crossing(crossing) }
    }

    fn invalid_entry(input: Input, index: usize, value: u8) -> DecodeError {
        DecodeError::NotTernary { input, index, value }
    }

    fn unsatisfiable(check: usize) -> DecodeError {
        DecodeError::Charged { check }
    }
}
