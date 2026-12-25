//! The minimum-weight matching HDRG decoder of Hutter, Loss and Wootton (arXiv:1410.4478).
//!
//! Each round matches some clusters in pairs, charge-blind, and leaves the rest alone. Pairs merge,
//! and neutral ones leave the syndrome. Paths may then pass through any merged cluster for free.
//!
//! The paper matches a doubled graph perfectly. Leaving cluster j out costs W(j) there, so pairing j
//! with k saves W(j) + W(k) - W(j, k), and a maximum-weight matching of the savings is the same
//! problem at half the size.
//!
//! All distances are kept in a dense table, as in the paper's equations. The paper sketches a local
//! version that would be faster on large lattices.

use rustworkx_core::max_weight_matching::max_weight_matching;
use rustworkx_core::petgraph::graph::UnGraph;

use crate::error::BaselineError;
use crate::lattice::{Lattice, Site};

/// The paper's compromise between its two costs of leaving a cluster out.
const LAMBDA: f64 = 0.3;
/// The paper's small epsilon, which makes mutual nearest neighbours pair up.
const EPSILON: f64 = 1e-4;
/// Matching weights are integers in units of 1 / `WEIGHT_SCALE`, far finer than `EPSILON`.
const WEIGHT_SCALE: f64 = 1e8;
/// Row steps are stored in units of `ROW_UNIT` and column steps in units of 1, in one number.
const ROW_UNIT: f64 = 1_048_576.0;

/// Pairwise data between the clusters of one shot, as square row-major tables.
#[derive(Debug, Default)]
struct Pairs {
    count: usize,
    /// Fewest errors that connect two clusters, given the shortcuts.
    distance: Vec<f64>,
    /// How many such error strings there are.
    multiplicity: Vec<f64>,
    /// The rows and columns that such a string crosses, from the first cluster to the second.
    winding: Vec<f64>,
}

#[derive(Clone, Copy, Debug)]
struct Cluster {
    /// Where the total charge of the cluster sits.
    site: Site,
    charge: u8,
}

/// The matching-based clustering decoder with its workspace.
#[derive(Debug)]
pub struct MatchingDecoder {
    lattice: Lattice,
    /// 1 / β, the length that one factor of e in multiplicity is worth.
    entropy_length: f64,
    log_factorials: Vec<f64>,
    clusters: Vec<Cluster>,
    pairs: Pairs,
    /// W(j, k) for every pair, and W(j) for every cluster.
    pair_weights: Vec<f64>,
    cluster_weights: Vec<f64>,
}

impl MatchingDecoder {
    /// `p` is the total chance of an error on an edge, which the weights depend on.
    ///
    /// # Errors
    ///
    /// Rejects a `p` at which an error is as likely as none, or outside (0, 1).
    pub fn new(lattice: Lattice, p: f64) -> Result<Self, BaselineError> {
        let powers = f64::from(u32::try_from(lattice.dimension() - 1).expect("small dimension"));
        let beta = -(p / powers / (1.0 - p)).ln();
        if !(p > 0.0 && p < 1.0 && beta > 0.0) {
            return Err(BaselineError::Fraction { name: "p", value: p });
        }
        let longest = u32::try_from(lattice.distance() + lattice.layers()).expect("small sizes");
        let mut log_factorials = vec![0.0];
        for factor in 1..=longest {
            log_factorials.push(log_factorials[factor as usize - 1] + f64::from(factor).ln());
        }
        Ok(Self {
            lattice,
            entropy_length: 1.0 / beta,
            log_factorials,
            clusters: Vec::new(),
            pairs: Pairs::default(),
            pair_weights: Vec::new(),
            cluster_weights: Vec::new(),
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
        self.lattice.check(syndrome)?;
        let charged = syndrome.iter().enumerate().filter(|&(_, &charge)| charge != 0);
        let lattice = self.lattice;
        self.clusters.clear();
        self.clusters
            .extend(charged.map(|(node, &charge)| Cluster { site: lattice.site(node), charge }));
        self.measure();
        for _ in 0..self.clusters.len() {
            if self.clusters.is_empty() {
                break;
            }
            self.weigh();
            let matched = self.matched();
            assert!(!matched.is_empty(), "the closest pair of clusters always matches");
            for (first, second) in matched {
                self.merge(first, second, correction);
            }
            self.pairs.keep(|index| self.clusters[index].charge != 0);
            self.clusters.retain(|cluster| cluster.charge != 0);
        }
        assert!(self.clusters.is_empty(), "every round merges at least one pair");
        Ok(())
    }

    /// Fills the tables with the distances of the bare lattice.
    fn measure(&mut self) {
        let count = self.clusters.len();
        self.pairs.reset(count);
        let powers = f64::from(u32::try_from(self.lattice.dimension() - 1).expect("small"));
        for first in 0..count {
            for second in 0..count {
                if first == second {
                    continue;
                }
                let sites = [self.clusters[first].site, self.clusters[second].site];
                let step = self.lattice.displacement(sites[0], sites[1]);
                let lengths = [step.layer, step.row, step.column].map(i32::unsigned_abs);
                let total: u32 = lengths.iter().sum();
                let orders = lengths.iter().fold(self.log_factorials[total as usize], |sum, &n| {
                    sum - self.log_factorials[n as usize]
                });
                let index = first * count + second;
                self.pairs.distance[index] = f64::from(total);
                self.pairs.multiplicity[index] = powers * orders.exp();
                // Opposite directions must agree even when both ways around are equally short.
                let sign = if first < second { 1.0 } else { -1.0 };
                let forward = self.lattice.displacement(
                    sites[usize::from(first > second)],
                    sites[usize::from(first < second)],
                );
                self.pairs.winding[index] =
                    sign * (f64::from(forward.row) * ROW_UNIT + f64::from(forward.column));
            }
        }
    }

    /// Computes the weight of each pair, and the cost of leaving each cluster out of the matching.
    fn weigh(&mut self) {
        let count = self.pairs.count;
        assert!(count > 1, "one cluster alone would be neutral");
        self.pair_weights.clear();
        let values = self.pairs.distance.iter().zip(&self.pairs.multiplicity);
        let weights = values.map(|(&distance, &multiplicity)| {
            distance - multiplicity.max(1.0).ln() * self.entropy_length
        });
        self.pair_weights.extend(weights);
        self.cluster_weights.clear();
        for cluster in 0..count {
            let row = cluster * count..(cluster + 1) * count;
            let distances = &self.pairs.distance[row.clone()];
            let others = || (0..count).filter(|&other| other != cluster);
            let nearest = others().map(|other| distances[other]).fold(f64::INFINITY, f64::min);
            let multiplicities = &self.pairs.multiplicity[row.clone()];
            let choices: f64 = others()
                .filter(|&other| distances[other] <= nearest)
                .map(|other| multiplicities[other])
                .sum();
            assert!(choices.is_finite(), "the multiplicities overflowed");
            let tag_along = nearest - choices.ln() * self.entropy_length;
            let weights = &self.pair_weights[row];
            let lightest = others().map(|other| weights[other]).fold(f64::INFINITY, f64::min);
            let abstain = lightest / 2.0 + EPSILON;
            self.cluster_weights.push(abstain + LAMBDA * (tag_along - abstain).max(0.0));
        }
    }

    /// The minimum-weight matching, as index pairs in ascending order.
    fn matched(&self) -> Vec<(usize, usize)> {
        let count = self.pairs.count;
        let mut savings = Vec::new();
        let mut degree = vec![0_u32; count];
        for first in 0..count {
            for second in first + 1..count {
                let apart = self.cluster_weights[first] + self.cluster_weights[second];
                let saving = apart - self.pair_weights[first * count + second];
                if saving > EPSILON {
                    savings.push((first, second, saving));
                    degree[first] += 1;
                    degree[second] += 1;
                }
            }
        }
        // Most clusters have one possible partner, and need no search.
        let alone =
            |&(first, second, _): &(usize, usize, f64)| degree[first] == 1 && degree[second] == 1;
        let mut matched: Vec<_> =
            savings.iter().filter(|pair| alone(pair)).map(|&(j, k, _)| (j, k)).collect();
        savings.retain(|pair| !alone(pair));
        for component in components(count, &savings) {
            matched.extend(match_component(&component));
        }
        matched.sort_unstable();
        matched
    }

    /// Moves the charge of `second` to `first`, and opens the shortcuts through the pair.
    fn merge(&mut self, first: usize, second: usize, correction: &mut [u8]) {
        let [from, to] = [self.clusters[second], self.clusters[first]];
        let (row, column) = self.pairs.steps(second, first);
        let step = Site { layer: to.site.layer - from.site.layer, row, column };
        let end = self.lattice.transport(from.site, step, from.charge, correction);
        assert_eq!(self.lattice.node(end), self.lattice.node(to.site));
        self.clusters[first].charge = self.lattice.add(to.charge, from.charge);
        self.clusters[second].charge = 0;
        self.pairs.merge(first, second);
    }
}

impl Pairs {
    fn reset(&mut self, count: usize) {
        self.count = count;
        for table in [&mut self.distance, &mut self.multiplicity, &mut self.winding] {
            table.clear();
            table.resize(count * count, 0.0);
        }
    }

    /// The rows and columns crossed on the way from one cluster to another.
    fn steps(&self, from: usize, to: usize) -> (i32, i32) {
        let winding = self.winding[from * self.count + to];
        let row = (winding / ROW_UNIT).round();
        #[expect(clippy::cast_possible_truncation, reason = "both parts are small integers")]
        let steps = (row as i32, (winding - row * ROW_UNIT).round() as i32);
        steps
    }

    /// Joins `second` to `first`, then lets every pair take the way through the joined cluster.
    fn merge(&mut self, first: usize, second: usize) {
        let count = self.count;
        let between = self.winding[first * count + second];
        let mut distance = self.distance[first * count..][..count].to_vec();
        let mut multiplicity = self.multiplicity[first * count..][..count].to_vec();
        let mut winding = self.winding[first * count..][..count].to_vec();
        for other in 0..count {
            let index = second * count + other;
            if self.distance[index] < distance[other] {
                distance[other] = self.distance[index];
                multiplicity[other] = self.multiplicity[index];
                winding[other] = between + self.winding[index];
            } else if self.distance[index] <= distance[other] {
                multiplicity[other] += self.multiplicity[index];
            }
        }
        // An infinite distance keeps every way that starts or ends at the pair itself out.
        distance[first] = f64::INFINITY;
        distance[second] = f64::INFINITY;
        for from in (0..count).filter(|&from| from != first && from != second) {
            let row = from * count..(from + 1) * count;
            let (start, ways, turn) = (distance[from], multiplicity[from], winding[from]);
            let through = distance.iter().zip(&multiplicity).zip(&winding);
            let direct = self.distance[row.clone()]
                .iter_mut()
                .zip(&mut self.multiplicity[row.clone()])
                .zip(&mut self.winding[row]);
            for (((length, count), steps), ((&rest, &more), &onward)) in direct.zip(through) {
                let detour = start + rest;
                let (shorter, equal) = (detour < *length, detour <= *length);
                let added = if equal { ways * more } else { 0.0 };
                *count = if shorter { added } else { *count + added };
                *steps = if shorter { onward - turn } else { *steps };
                *length = if shorter { detour } else { *length };
            }
            self.distance[from * count + first] = start;
            self.multiplicity[from * count + first] = ways;
            self.winding[from * count + first] = -turn;
        }
        distance[first] = 0.0;
        self.distance[first * count..][..count].copy_from_slice(&distance);
        self.multiplicity[first * count..][..count].copy_from_slice(&multiplicity);
        self.winding[first * count..][..count].copy_from_slice(&winding);
        // A later merge in the same round must not route through the empty slot of `second`.
        for other in 0..count {
            self.distance[second * count + other] = f64::INFINITY;
            self.distance[other * count + second] = f64::INFINITY;
        }
    }

    /// Drops the rows and columns of the clusters that left the syndrome.
    fn keep(&mut self, keep: impl Fn(usize) -> bool) {
        let kept: Vec<usize> = (0..self.count).filter(|&index| keep(index)).collect();
        for table in [&mut self.distance, &mut self.multiplicity, &mut self.winding] {
            for (row, &old_row) in kept.iter().enumerate() {
                for (column, &old_column) in kept.iter().enumerate() {
                    // Never writes past an entry that is still to be read.
                    table[row * kept.len() + column] = table[old_row * self.count + old_column];
                }
            }
            table.truncate(kept.len() * kept.len());
        }
        self.count = kept.len();
    }
}

type Saving = (usize, usize, f64);

/// Splits the possible pairs into groups that share no cluster.
fn components(count: usize, savings: &[Saving]) -> Vec<Vec<Saving>> {
    let mut parent: Vec<usize> = (0..count).collect();
    let find = |parent: &mut Vec<usize>, start: usize| {
        let mut at = start;
        for _ in 0..=count {
            if parent[at] == at {
                return at;
            }
            parent[at] = parent[parent[at]];
            at = parent[at];
        }
        unreachable!("the parents form a forest");
    };
    for &(first, second, _) in savings {
        let roots = (find(&mut parent, first), find(&mut parent, second));
        parent[roots.0.max(roots.1)] = roots.0.min(roots.1);
    }
    let mut groups = vec![Vec::new(); count];
    for &saving in savings {
        groups[find(&mut parent, saving.0)].push(saving);
    }
    groups.retain(|group| !group.is_empty());
    groups
}

/// The set of disjoint pairs that saves the most.
fn match_component(savings: &[Saving]) -> Vec<(usize, usize)> {
    let mut clusters: Vec<usize> = savings.iter().flat_map(|&(j, k, _)| [j, k]).collect();
    clusters.sort_unstable();
    clusters.dedup();
    let local = |cluster| {
        let index = clusters.binary_search(&cluster).expect("every cluster is listed");
        u32::try_from(index).expect("few clusters")
    };
    let graph = UnGraph::<(), f64>::from_edges(
        savings.iter().map(|&(first, second, saving)| (local(first), local(second), saving)),
    );
    #[expect(clippy::cast_possible_truncation, reason = "savings are far below 2^63 units")]
    let weight = |edge: rustworkx_core::petgraph::graph::EdgeReference<'_, f64>| {
        Ok::<i128, std::convert::Infallible>((edge.weight() * WEIGHT_SCALE) as i128)
    };
    let Ok(matched) = max_weight_matching(&graph, false, weight, false);
    let global = |(first, second): (usize, usize)| {
        let pair = (clusters[first], clusters[second]);
        (pair.0.min(pair.1), pair.0.max(pair.1))
    };
    matched.into_iter().map(global).collect()
}
