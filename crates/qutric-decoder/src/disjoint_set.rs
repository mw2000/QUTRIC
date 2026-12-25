//! Disjoint sets with union by size and path halving.
//!
//! Each element can also carry a crossing mask: the powers with which a path from the element to
//! its root acts on the logical operators (see [`Charge`]). The mask shares a word with the parent,
//! so it costs no memory. Sets that need masks use the `_crossing` methods throughout. The plain
//! methods are faster, and assume that every mask is zero.

use qutric_core::NODES_MAX;

use crate::Charge;

/// Position of the crossing mask in a parent entry. The bits below it hold the parent.
const CROSSING_SHIFT: u32 = 24;
const PARENT_MASK: u32 = (1 << CROSSING_SHIFT) - 1;

const _: () = assert!(NODES_MAX == 1 << CROSSING_SHIFT);
const _: () = assert!(CROSSING_SHIFT + u8::BITS == u32::BITS);

/// Disjoint sets over the integers `0..len`.
#[derive(Clone, Debug)]
pub struct DisjointSet {
    /// Parent of each element, below its crossing mask. A root is its own parent, with mask zero.
    parents: Vec<u32>,
    /// Number of members, meaningful only at roots.
    sizes: Vec<u32>,
}

impl DisjointSet {
    /// Creates `len` singleton sets. `len` must be at most [`NODES_MAX`].
    #[must_use]
    pub fn new(len: usize) -> Self {
        assert!(len <= NODES_MAX, "{len} elements do not fit 24-bit IDs");
        let len_u32 = u32::try_from(len).expect("bounded by NODES_MAX");
        Self { parents: (0..len_u32).collect(), sizes: vec![1; len] }
    }

    /// The root of the set that holds `element`.
    #[inline]
    pub fn find(&mut self, mut element: u32) -> u32 {
        // Every step moves closer to the root, so the loop ends within the depth of the tree.
        loop {
            let parent = self.parents[element as usize];
            if parent == element {
                return element;
            }
            let grandparent = self.parents[parent as usize];
            self.parents[element as usize] = grandparent;
            element = grandparent;
        }
    }

    /// Like [`find`](Self::find), and also returns the element's crossing mask.
    #[inline]
    pub fn find_crossing<C: Charge>(&mut self, mut element: u32) -> (u32, u8) {
        let mut crossing = 0;
        let crossing_of = |entry: u32| (entry >> CROSSING_SHIFT) as u8;
        loop {
            let entry = self.parents[element as usize];
            let parent = entry & PARENT_MASK;
            if parent == element {
                return (element, crossing);
            }
            // Skipping the parent adds its mask to this step's. A root's own mask is zero.
            let parent_entry = self.parents[parent as usize];
            let step = C::add_crossings(crossing_of(entry), crossing_of(parent_entry));
            let grandparent = parent_entry & PARENT_MASK;
            self.parents[element as usize] = grandparent | u32::from(step) << CROSSING_SHIFT;
            crossing = C::add_crossings(crossing, step);
            element = grandparent;
        }
    }

    /// Joins the sets of two distinct roots and returns `(root, absorbed)`: the larger set's root,
    /// which now represents both, and the other one.
    #[inline]
    pub fn union_roots(&mut self, first: u32, second: u32) -> (u32, u32) {
        assert_ne!(first, second);
        assert!(self.is_root(first));
        assert!(self.is_root(second));
        let (root, absorbed) = if self.sizes[first as usize] >= self.sizes[second as usize] {
            (first, second)
        } else {
            (second, first)
        };
        self.parents[absorbed as usize] = root;
        self.sizes[root as usize] += self.sizes[absorbed as usize];
        (root, absorbed)
    }

    /// Records the crossing mask of the path from a root that was just absorbed to its new root.
    #[inline]
    pub fn set_crossing(&mut self, absorbed: u32, crossing: u8) {
        assert!(!self.is_root(absorbed));
        self.parents[absorbed as usize] |= u32::from(crossing) << CROSSING_SHIFT;
    }

    /// Number of elements in the set of a root.
    #[inline]
    #[must_use]
    pub fn size(&self, root: u32) -> u32 {
        assert!(self.is_root(root));
        self.sizes[root as usize]
    }

    /// Makes `element` a singleton again. The caller must do this for every member of a set, or for
    /// none.
    #[inline]
    pub fn reset(&mut self, element: u32) {
        self.parents[element as usize] = element;
        self.sizes[element as usize] = 1;
    }

    /// Heap memory held, in bytes.
    #[must_use]
    pub fn heap_bytes(&self) -> usize {
        (self.parents.capacity() + self.sizes.capacity()) * size_of::<u32>()
    }

    #[inline]
    fn is_root(&self, element: u32) -> bool {
        self.parents[element as usize] == element
    }
}
