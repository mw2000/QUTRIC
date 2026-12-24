/// Bits of a parent entry that hold the parent. The bits above them hold a crossing mask.
const PARENT: u32 = (1 << DisjointSet::CROSSING_SHIFT) - 1;

/// Disjoint sets over the integers `0..len`, with union by size and path halving.
///
/// Each element can also carry a crossing mask: the parity, for up to eight cuts, of how often a path from
/// the element to its root crosses each cut. The mask shares a word with the parent, so it costs no memory.
/// Sets that need masks use the `_crossing` methods throughout; the plain methods assume that all are zero.
#[derive(Clone, Debug)]
pub struct DisjointSet {
    parent: Vec<u32>,
    /// Number of members, meaningful only at roots.
    size: Vec<u32>,
}

impl DisjointSet {
    const CROSSING_SHIFT: u32 = 24;
    /// Largest number of elements.
    pub const MAX_LEN: usize = 1 << Self::CROSSING_SHIFT;

    /// Creates `len` singleton sets.
    pub fn new(len: usize) -> Self {
        assert!(len <= Self::MAX_LEN, "set elements are 24-bit IDs");
        let len = len as u32;
        Self {
            parent: (0..len).collect(),
            size: vec![1; len as usize],
        }
    }

    /// The representative of the set that holds `element`.
    #[inline]
    pub fn find(&mut self, mut element: u32) -> u32 {
        loop {
            let parent = self.parent[element as usize];
            if parent == element {
                return element;
            }
            let grandparent = self.parent[parent as usize];
            self.parent[element as usize] = grandparent;
            element = grandparent;
        }
    }

    /// Like [`find`](Self::find), and also returns the element's crossing mask.
    #[inline]
    pub fn find_crossing(&mut self, mut element: u32) -> (u32, u8) {
        let mut crossing = 0;
        loop {
            let entry = self.parent[element as usize];
            let parent = entry & PARENT;
            if parent == element {
                return (element, (crossing >> Self::CROSSING_SHIFT) as u8);
            }
            // Skipping the parent adds its mask to this step's. A root's own mask is zero.
            let shortcut = self.parent[parent as usize] ^ (entry & !PARENT);
            self.parent[element as usize] = shortcut;
            crossing ^= shortcut & !PARENT;
            element = shortcut & PARENT;
        }
    }

    /// Like [`union_roots`](Self::union_roots), for roots joined by a path with this crossing mask.
    #[inline]
    pub fn union_roots_crossing(&mut self, a: u32, b: u32, crossing: u8) -> (u32, u32) {
        let (root, absorbed) = self.union_roots(a, b);
        self.parent[absorbed as usize] |= u32::from(crossing) << Self::CROSSING_SHIFT;
        (root, absorbed)
    }

    /// Joins the sets of two distinct roots and returns `(new_root, absorbed_root)`.
    #[inline]
    pub fn union_roots(&mut self, a: u32, b: u32) -> (u32, u32) {
        debug_assert!(a != b && self.is_root(a) && self.is_root(b));
        let (root, absorbed) = if self.size[a as usize] >= self.size[b as usize] {
            (a, b)
        } else {
            (b, a)
        };
        self.parent[absorbed as usize] = root;
        self.size[root as usize] += self.size[absorbed as usize];
        (root, absorbed)
    }

    /// Number of elements in the set of a root.
    #[inline]
    pub fn size(&self, root: u32) -> u32 {
        debug_assert!(self.is_root(root));
        self.size[root as usize]
    }

    /// Makes `element` a singleton again. The caller must do this for every member of a set, or for none.
    #[inline]
    pub fn reset(&mut self, element: u32) {
        self.parent[element as usize] = element;
        self.size[element as usize] = 1;
    }

    /// Heap memory held, in bytes.
    pub fn heap_bytes(&self) -> usize {
        (self.parent.capacity() + self.size.capacity()) * size_of::<u32>()
    }

    fn is_root(&self, element: u32) -> bool {
        self.parent[element as usize] == element
    }
}
