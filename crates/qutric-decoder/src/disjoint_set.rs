/// Disjoint sets over the integers `0..len`, with union by size and path halving.
#[derive(Clone, Debug)]
pub struct DisjointSet {
    parent: Vec<u32>,
    /// Number of members, meaningful only at roots.
    size: Vec<u32>,
}

impl DisjointSet {
    /// Creates `len` singleton sets.
    pub fn new(len: usize) -> Self {
        let len = u32::try_from(len).expect("set elements are u32 IDs");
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
