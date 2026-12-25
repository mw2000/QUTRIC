//! The hard-decision renormalization group (HDRG) decoders of Anwar et al. (arXiv:1311.4895) for
//! perfect measurement and Watson et al. (arXiv:1411.3028) for noisy measurement.
//!
//! Each level joins all charges within its reach of each other, then removes the clusters whose
//! charges sum to zero. The reach of one level contains that of the level before, so clusters are
//! kept between levels and each level only looks at the displacements it adds.

use crate::clusters::Clusters;
use crate::error::BaselineError;
use crate::lattice::{Lattice, Site};

/// Which displacements each level adds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Levels {
    /// Anwar et al.: the regions R(r, s) in the order (1, 0), (1, 1), (2, 0), (2, 1), (2, 2), ….
    /// R(r, s) holds the sites within r in both directions and within r + s in total.
    Refined,
    /// Watson et al.: Manhattan distance up to 1, 2, 4, 8, ….
    Doubling,
}

/// One level: the displacements it adds, one of each opposite pair, and its rule for a pair.
#[derive(Debug)]
struct Level {
    offsets: Vec<Site>,
    reach: Reach,
}

#[derive(Clone, Copy, Debug)]
struct Reach {
    each: u32,
    total: u32,
}

/// A clustering decoder with its workspace.
#[derive(Debug)]
pub struct ClusteringDecoder {
    lattice: Lattice,
    levels: Vec<Level>,
    clusters: Clusters,
    active: Vec<u32>,
    is_active: Vec<bool>,
}

impl ClusteringDecoder {
    /// # Errors
    ///
    /// Rejects refined levels on more than one layer, where the paper does not define them.
    pub fn new(lattice: Lattice, levels: Levels) -> Result<Self, BaselineError> {
        let levels = match levels {
            Levels::Refined if lattice.layers() > 1 => {
                return Err(BaselineError::RefinedLayers { layers: lattice.layers() });
            }
            Levels::Refined => Level::refined(&lattice),
            Levels::Doubling => Level::doubling(&lattice),
        };
        let node_count = lattice.node_count();
        Ok(Self {
            lattice,
            levels,
            clusters: Clusters::new(node_count),
            active: Vec::with_capacity(node_count),
            is_active: vec![false; node_count],
        })
    }

    /// The lattice this decoder was built for.
    #[must_use]
    pub fn lattice(&self) -> &Lattice {
        &self.lattice
    }

    /// Writes a correction with this syndrome into `correction`, which must start as zeros.
    ///
    /// # Errors
    ///
    /// Rejects a syndrome of the wrong length, with a charge out of range, or with a nonzero sum.
    pub fn decode(&mut self, syndrome: &[u8], correction: &mut [u8]) -> Result<(), BaselineError> {
        debug_assert!(correction.iter().all(|&power| power == 0));
        self.active.clear();
        self.active.extend_from_slice(self.clusters.start(&self.lattice, syndrome)?);
        for &node in &self.active {
            self.is_active[node as usize] = true;
        }
        for index in 0..self.levels.len() {
            if self.active.is_empty() {
                break;
            }
            self.connect(index);
            let (clusters, is_active) = (&mut self.clusters, &mut self.is_active);
            self.active.retain(|&node| {
                let charged = !clusters.is_neutral(node);
                is_active[node as usize] = charged;
                charged
            });
        }
        assert!(self.active.is_empty(), "the last level reaches the whole lattice");
        self.clusters.annihilate(&self.lattice, syndrome, correction);
        Ok(())
    }

    /// Joins every pair of active charges that this level newly reaches.
    fn connect(&mut self, index: usize) {
        let level = &self.levels[index];
        let lattice = &self.lattice;
        if self.active.len() / 2 < level.offsets.len() {
            // Few charges are left, so comparing them all beats searching around each.
            for (position, &first) in self.active.iter().enumerate() {
                let site = lattice.site(first as usize);
                for &second in &self.active[position + 1..] {
                    let step = lattice.displacement(site, lattice.site(second as usize));
                    if level.reach.contains(step) {
                        self.clusters.join(lattice, first, second);
                    }
                }
            }
            return;
        }
        for &first in &self.active {
            let site = lattice.site(first as usize);
            for offset in &level.offsets {
                let target = Site {
                    layer: site.layer + offset.layer,
                    row: site.row + offset.row,
                    column: site.column + offset.column,
                };
                let Some(second) = lattice.node(target) else { continue };
                if self.is_active[second] {
                    let second = u32::try_from(second).expect("node IDs fit 32 bits");
                    self.clusters.join(lattice, first, second);
                }
            }
        }
    }
}

impl Reach {
    fn contains(self, step: Site) -> bool {
        let steps = [step.layer, step.row, step.column].map(i32::unsigned_abs);
        steps.iter().all(|&length| length <= self.each) && steps.iter().sum::<u32>() <= self.total
    }
}

impl Level {
    fn refined(lattice: &Lattice) -> Vec<Self> {
        let half = i32::try_from(lattice.distance() / 2).expect("the distance is small");
        let pairs = (1..=half).flat_map(|r| (0..=r).map(move |s| (r, s)));
        let level = |(r, s): (i32, i32)| {
            let mut offsets = vec![(r, s), (s, r)];
            if s > 0 {
                offsets.extend([(r, -s), (s, -r)]);
            }
            if s == r {
                offsets = vec![(r, r), (r, -r)];
            }
            let site = |(row, column)| Site { layer: 0, row, column };
            let reach = Reach { each: r.unsigned_abs(), total: (r + s).unsigned_abs() };
            Self { offsets: offsets.into_iter().map(site).collect(), reach }
        };
        pairs.map(level).collect()
    }

    fn doubling(lattice: &Lattice) -> Vec<Self> {
        let half = i32::try_from(lattice.distance() / 2).expect("the distance is small");
        let height = i32::try_from(lattice.layers() - 1).expect("the layer count is small");
        let farthest = 2 * half + height;
        let mut levels = Vec::new();
        let mut reached = 0;
        for exponent in 0..i32::BITS - 1 {
            let reach = 1 << exponent;
            let mut offsets = Vec::new();
            for layer in 0..=height.min(reach) {
                for row in -half..=half {
                    for column in -half..=half {
                        let length = layer + row.abs() + column.abs();
                        // Of two opposite displacements, keep the lexicographically positive one.
                        if (layer, row, column) > (0, 0, 0) && (reached < length && length <= reach)
                        {
                            offsets.push(Site { layer, row, column });
                        }
                    }
                }
            }
            offsets.sort_by_key(|site| site.layer + site.row.abs() + site.column.abs());
            let each = reach.unsigned_abs();
            levels.push(Self { offsets, reach: Reach { each, total: each } });
            reached = reach;
            if reached >= farthest {
                break;
            }
        }
        assert!(reached >= farthest, "the last level reaches the whole lattice");
        levels
    }
}
