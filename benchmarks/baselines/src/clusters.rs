//! Clusters of charges, the links that joined them, and the correction those links give.

use crate::error::BaselineError;
use crate::lattice::Lattice;

/// Disjoint sets of charged nodes. Reused between shots, and reset only where a shot touched it.
#[derive(Debug)]
pub(crate) struct Clusters {
    parent: Vec<u32>,
    size: Vec<u32>,
    /// Total charge of a cluster, at its root.
    charge: Vec<u8>,
    /// Links that joined two clusters, so they form a forest.
    links: Vec<[u32; 2]>,
    /// Links that end at each node, and the XOR of their other ends.
    degree: Vec<u32>,
    neighbors: Vec<u32>,
    charged: Vec<u32>,
}

impl Clusters {
    pub(crate) fn new(node_count: usize) -> Self {
        let ids = 0..u32::try_from(node_count).expect("node IDs fit 32 bits");
        Self {
            parent: ids.collect(),
            size: vec![1; node_count],
            charge: vec![0; node_count],
            links: Vec::with_capacity(node_count),
            degree: vec![0; node_count],
            neighbors: vec![0; node_count],
            charged: Vec::with_capacity(node_count),
        }
    }

    /// Starts a shot with one cluster per nonzero charge, and returns those nodes in ID order.
    pub(crate) fn start(
        &mut self,
        lattice: &Lattice,
        syndrome: &[u8],
    ) -> Result<&[u32], BaselineError> {
        lattice.check(syndrome)?;
        self.reset();
        for (node, &charge) in syndrome.iter().enumerate().filter(|&(_, &charge)| charge != 0) {
            self.charge[node] = charge;
            self.charged.push(u32::try_from(node).expect("node IDs fit 32 bits"));
        }
        Ok(&self.charged)
    }

    pub(crate) fn find(&mut self, node: u32) -> u32 {
        let mut at = node;
        // Union by size bounds the depth by the logarithm of the node count.
        for _ in 0..=u32::BITS {
            let parent = self.parent[at as usize];
            if parent == at {
                return at;
            }
            self.parent[at as usize] = self.parent[parent as usize];
            at = parent;
        }
        unreachable!("union by size keeps every path short");
    }

    pub(crate) fn is_neutral(&mut self, node: u32) -> bool {
        let root = self.find(node);
        self.charge[root as usize] == 0
    }

    /// Joins the clusters of two charged nodes and remembers the link if they were separate.
    pub(crate) fn join(&mut self, lattice: &Lattice, first: u32, second: u32) {
        let (mut large, mut small) = (self.find(first), self.find(second));
        if large == small {
            return;
        }
        if self.size[large as usize] < self.size[small as usize] {
            (large, small) = (small, large);
        }
        self.parent[small as usize] = large;
        self.size[large as usize] += self.size[small as usize];
        let sum = lattice.add(self.charge[large as usize], self.charge[small as usize]);
        self.charge[large as usize] = sum;
        self.links.push([first, second]);
    }

    /// Splits the clusters of these nodes into single charges and forgets the links between them.
    ///
    /// `active` holds whole clusters, and `charges` is zero at the nodes of all others.
    pub(crate) fn split(&mut self, active: &[u32], charges: &[u8]) {
        for &node in active {
            let index = node as usize;
            assert!(charges[index] != 0);
            self.parent[index] = node;
            self.size[index] = 1;
            self.charge[index] = charges[index];
        }
        self.links.retain(|&[first, _]| charges[first as usize] == 0);
    }

    /// Annihilates every cluster by moving charges along its links, from the leaves inwards.
    ///
    /// A cluster keeps its links once it is neutral, so all clusters can wait until the end.
    pub(crate) fn annihilate(&mut self, lattice: &Lattice, charges: &[u8], correction: &mut [u8]) {
        assert!(self.links.len() <= self.charged.len());
        for &[first, second] in &self.links {
            for (node, other) in [(first, second), (second, first)] {
                self.degree[node as usize] += 1;
                self.neighbors[node as usize] ^= other;
            }
        }
        for index in 0..self.charged.len() {
            // `charge` held cluster totals until now, and is free for the charge left at a node.
            let node = self.charged[index] as usize;
            self.charge[node] = charges[node];
        }
        let mut moves = 0;
        for index in 0..self.charged.len() {
            let mut leaf = self.charged[index] as usize;
            // Each move uses up one link, so the moves of all chains together are bounded.
            while self.degree[leaf] == 1 {
                moves += 1;
                assert!(moves <= self.links.len(), "every move removes a link");
                let next = self.neighbors[leaf] as usize;
                let charge = std::mem::take(&mut self.charge[leaf]);
                if charge != 0 {
                    let (from, to) = (lattice.site(leaf), lattice.site(next));
                    let step = lattice.displacement(from, to);
                    let end = lattice.transport(from, step, charge, correction);
                    debug_assert_eq!(lattice.node(end), Some(next));
                    self.charge[next] = lattice.add(self.charge[next], charge);
                }
                self.degree[leaf] = 0;
                self.degree[next] -= 1;
                self.neighbors[next] ^= u32::try_from(leaf).expect("node IDs fit 32 bits");
                leaf = next;
            }
        }
        assert_eq!(moves, self.links.len(), "the links form a forest");
        assert!(self.charged.iter().all(|&node| self.charge[node as usize] == 0));
    }

    fn reset(&mut self) {
        for &node in &self.charged {
            let index = node as usize;
            self.parent[index] = node;
            self.size[index] = 1;
            self.charge[index] = 0;
            self.degree[index] = 0;
            self.neighbors[index] = 0;
        }
        self.charged.clear();
        self.links.clear();
    }
}
