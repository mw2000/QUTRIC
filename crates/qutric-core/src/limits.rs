//! Every size limit in the workspace, in one place.
//!
//! Larger inputs are rejected with an error, never truncated. The limits also justify storing IDs
//! and counts as `u32`, which the assertions below check at compile time.

/// Maximum number of nodes in a decoding graph. A node ID shares a `u32` with an eight-bit mask in
/// the decoder's disjoint sets.
pub const NODES_MAX: usize = 1 << 24;

/// Maximum number of edges in a decoding graph.
pub const EDGES_MAX: usize = 1 << 26;

/// Minimum code distance of a toric lattice.
pub const DISTANCE_MIN: usize = 2;

/// Maximum code distance of a toric lattice.
pub const DISTANCE_MAX: usize = 1024;

/// Maximum number of logical operators that a logical decoder tracks: one bit of a `u8` each.
pub const LOGICALS_MAX: usize = 8;

/// Maximum number of logical operators that a qutrit logical decoder tracks: two bits of a `u8`
/// each.
pub const QUTRIT_LOGICALS_MAX: usize = 4;

const _: () = assert!(DISTANCE_MIN < DISTANCE_MAX);
const _: () = assert!(DISTANCE_MAX * DISTANCE_MAX <= NODES_MAX);
const _: () = assert!(2 * DISTANCE_MAX * DISTANCE_MAX <= EDGES_MAX);
// Every edge has two ends, so there are twice as many incidences as edges.
const _: () = assert!(2 * EDGES_MAX < 1 << u32::BITS);
const _: () = assert!(LOGICALS_MAX == 8);
const _: () = assert!(2 * QUTRIT_LOGICALS_MAX == 8);
