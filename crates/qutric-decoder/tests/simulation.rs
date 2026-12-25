//! Seeded simulation of the qubit and qutrit decoders through their public interface. A failure
//! prints the seed or the error pattern that replays it.

use qutric_core::{DecodingGraph, ToricLattice};
use qutric_decoder::{
    BatchError, Capacity, Charge, ChargeWorkspace, DecodeError, Forest, GraphDecoder, Growth,
    Input, Parity, QutritToricDecoder, SectorsDecoder, ToricDecoder, Trit,
};

const RULES: [(Growth, Forest); 6] = [
    (Growth::Weighted, Forest::Search),
    (Growth::Weighted, Forest::Joining),
    (Growth::WeightedEdges, Forest::Search),
    (Growth::WeightedEdges, Forest::Joining),
    (Growth::Uniform, Forest::Search),
    (Growth::Uniform, Forest::Joining),
];

/// Random graphs tried for each growth order and forest.
const SEEDS: u64 = 20_000;

/// Random graphs stay within this capacity, so that one workspace serves them all.
const CAPACITY: Capacity = Capacity { nodes: 32, edges: 80 };

/// `SplitMix64`, so that a seed replays the same shots on every platform.
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut mixed = self.0;
        mixed = (mixed ^ (mixed >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        mixed = (mixed ^ (mixed >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        mixed ^ (mixed >> 31)
    }

    fn below(&mut self, bound: usize) -> usize {
        usize::try_from(self.next() % bound as u64).expect("the bound is a usize")
    }

    /// Bits that are 1 with a probability of `percent`.
    fn bits(&mut self, len: usize, percent: u64) -> Vec<u8> {
        (0..len).map(|_| u8::from(self.next() % 100 < percent)).collect()
    }

    /// Error powers that are nonzero with a probability of `percent`, and then equally likely.
    fn powers<C: Charge>(&mut self, len: usize, percent: u64) -> Vec<u8> {
        let mut powers = self.bits(len, percent);
        for power in powers.iter_mut().filter(|power| **power != 0) {
            *power += u8::from(C::POWER_MAX == 2 && self.next() % 2 == 1);
        }
        powers
    }

    /// Any multigraph without self-loops, connected or not, with isolated nodes and parallel edges.
    fn graph(&mut self) -> DecodingGraph {
        let nodes = 2 + self.below(CAPACITY.nodes - 1);
        let endpoints = (0..self.below(CAPACITY.edges + 1))
            .map(|_| {
                let first = self.below(nodes);
                let second = (first + 1 + self.below(nodes - 1)) % nodes;
                [first, second].map(|node| u32::try_from(node).expect("the graph is small"))
            })
            .collect();
        DecodingGraph::new(nodes, endpoints).expect("every edge joins two different nodes")
    }
}

/// The outcomes that an error causes, computed without the decoder. Outcomes add up modulo 2 for
/// qubits and modulo 3 for qutrits.
fn syndrome_of<C: Charge>(graph: &DecodingGraph, error: &[u8]) -> Vec<u8> {
    assert_eq!(error.len(), graph.edge_count());
    let modulus = C::POWER_MAX + 1;
    let mut syndrome = vec![0; graph.node_count()];
    for (edge, &power) in (0u32..).zip(error) {
        let [tail, head] = graph.endpoints(edge).map(|node| node as usize);
        syndrome[tail] = (syndrome[tail] + power) % modulus;
        syndrome[head] = (syndrome[head] + modulus - power) % modulus;
    }
    syndrome
}

/// Labels the connected components by repeated relaxation, without a disjoint-set structure.
fn components_of(graph: &DecodingGraph) -> Vec<usize> {
    let mut labels: Vec<usize> = (0..graph.node_count()).collect();
    for _ in 0..graph.node_count() {
        for (edge, _) in (0u32..).zip(0..graph.edge_count()) {
            let [first, second] = graph.endpoints(edge).map(|node| node as usize);
            let lowest = labels[first].min(labels[second]);
            labels[first] = lowest;
            labels[second] = lowest;
        }
    }
    labels
}

#[test]
fn corrections_reproduce_the_syndrome_on_random_graphs() {
    check_random_errors::<Parity>();
    check_random_errors::<Trit>();
}

fn check_random_errors<C: Charge>() {
    for (growth, forest) in RULES {
        // One workspace serves every graph, so state left over from any shot would corrupt a later
        // one.
        let mut reused = ChargeWorkspace::<C>::new(CAPACITY);
        for seed in 0..SEEDS {
            let mut random = Random(seed);
            let decoder = GraphDecoder::<C>::new(random.graph(), growth, forest);
            let graph = decoder.graph();
            let error_percent = [2, 10, 30, 50, 100][random.below(5)];
            let erasure_percent = [0, 10, 50, 100][random.below(4)];
            let erasure = random.bits(graph.edge_count(), erasure_percent);
            let observed =
                syndrome_of::<C>(graph, &random.powers::<C>(graph.edge_count(), error_percent));

            let mut correction = vec![0; graph.edge_count()];
            let metrics = decoder
                .decode_with_metrics(&mut reused, &observed, Some(&erasure), &mut correction)
                .unwrap_or_else(|error| panic!("{growth:?} {forest:?} seed {seed}: {error}"));
            assert_eq!(
                syndrome_of::<C>(graph, &correction),
                observed,
                "{growth:?} {forest:?} seed {seed}"
            );
            let defects = observed.iter().filter(|&&outcome| outcome != 0).count();
            assert_eq!(metrics.defects, defects as u64, "{growth:?} {forest:?} seed {seed}");

            let mut fresh = vec![0; graph.edge_count()];
            decoder
                .decode(&mut decoder.workspace(), &observed, Some(&erasure), &mut fresh)
                .unwrap_or_else(|error| panic!("{growth:?} {forest:?} seed {seed}: {error}"));
            assert_eq!(fresh, correction, "workspace reuse, {growth:?} {forest:?} seed {seed}");
        }
    }
}

/// A random syndrome is solvable exactly when every connected component has a neutral charge.
#[test]
fn unsatisfiable_syndromes_are_reported_and_leave_the_workspace_clean() {
    check_random_syndromes::<Parity>();
    check_random_syndromes::<Trit>();
}

fn check_random_syndromes<C: Charge>() {
    for (growth, forest) in RULES {
        let mut reused = ChargeWorkspace::<C>::new(CAPACITY);
        let mut failures = 0;
        for seed in 0..SEEDS {
            let mut random = Random(seed);
            let decoder = GraphDecoder::<C>::new(random.graph(), growth, forest);
            let graph = decoder.graph();
            let observed = random.powers::<C>(graph.node_count(), 15);

            let labels = components_of(graph);
            let mut sums = vec![0; graph.node_count()];
            for (node, &outcome) in observed.iter().enumerate() {
                sums[labels[node]] += outcome;
            }
            let charged: Vec<bool> = sums.iter().map(|sum| sum % (C::POWER_MAX + 1) != 0).collect();

            let mut correction = vec![0; graph.edge_count()];
            match decoder.decode(&mut reused, &observed, None, &mut correction) {
                Ok(()) => {
                    assert!(!charged.contains(&true), "{growth:?} {forest:?} seed {seed}");
                    assert_eq!(
                        syndrome_of::<C>(graph, &correction),
                        observed,
                        "{growth:?} {forest:?} seed {seed}"
                    );
                }
                Err(DecodeError::Unsatisfiable { check } | DecodeError::Charged { check }) => {
                    // The label of a component is its lowest check.
                    assert!(charged[check], "{growth:?} {forest:?} seed {seed}: check {check}");
                    assert!(
                        correction.iter().all(|&bit| bit == 0),
                        "{growth:?} {forest:?} seed {seed}"
                    );
                    failures += 1;
                }
                Err(error) => panic!("{growth:?} {forest:?} seed {seed}: {error}"),
            }
        }
        assert!((5_000..19_000).contains(&failures), "both outcomes must be common: {failures}");
    }
}

/// One sector of the toric code, with an independent test for logical errors.
struct Sector<C> {
    distance: usize,
    dual: bool,
    decoder: GraphDecoder<C>,
}

/// An error and the erased qubits, whose total cost is `erasures + 2 * unerased errors`.
#[derive(Clone)]
struct Pattern {
    /// Qubits below this one are decided.
    qubit_next: usize,
    cost: usize,
    error: Vec<u8>,
    erasure: Vec<u8>,
}

impl<C: Charge> Sector<C> {
    /// Whether a closed set of edges winds around the torus, from the crossings of one row and one
    /// column of edges.
    fn is_logical(&self, residual: &[u8]) -> bool {
        let distance = self.distance;
        let horizontal = |row: usize, column: usize| residual[row * distance + column];
        let vertical =
            |row: usize, column: usize| residual[distance * distance + row * distance + column];
        let mut shifts = [0, 0];
        for index in 0..distance {
            if self.dual {
                // X residuals fail on overlap with Z1 = h(0, c) or Z2 = v(r, 0).
                shifts[0] += horizontal(0, index);
                shifts[1] += vertical(index, 0);
            } else {
                // Z residuals fail on overlap with X1 = h(r, 0) or X2 = v(0, c).
                shifts[0] += horizontal(index, 0);
                shifts[1] += vertical(0, index);
            }
        }
        shifts.iter().any(|shift| shift % (C::POWER_MAX + 1) != 0)
    }

    fn check_corrected(&self, workspace: &mut ChargeWorkspace<C>, pattern: &Pattern) {
        let Pattern { error, erasure, .. } = pattern;
        let context = || {
            let Self { distance, dual, decoder } = self;
            let (growth, forest) = (decoder.growth(), decoder.forest());
            format!(
                "{growth:?} {forest:?} L={distance} dual={dual} error={error:?} erasure={erasure:?}"
            )
        };
        let graph = self.decoder.graph();
        let mut correction = vec![0; graph.edge_count()];
        self.decoder
            .decode(workspace, &syndrome_of::<C>(graph, error), Some(erasure), &mut correction)
            .unwrap_or_else(|failure| panic!("{failure}: {}", context()));
        let modulus = C::POWER_MAX + 1;
        let residual: Vec<u8> =
            error.iter().zip(&correction).map(|(e, c)| (e + modulus - c) % modulus).collect();
        assert!(syndrome_of::<C>(graph, &residual).iter().all(|&bit| bit == 0), "{}", context());
        assert!(!self.is_logical(&residual), "{}", context());
    }

    /// Checks every pattern whose cost is below the distance.
    fn check_all_patterns(&self) {
        let qubits = self.decoder.graph().edge_count();
        let mut workspace = self.decoder.workspace();
        let clean = vec![0; qubits];
        let mut stack =
            vec![Pattern { qubit_next: 0, cost: 0, error: clean.clone(), erasure: clean }];
        while let Some(pattern) = stack.pop() {
            self.check_corrected(&mut workspace, &pattern);
            for qubit in pattern.qubit_next..qubits {
                // Erased without an error, erased with one, or an error alone.
                for (cost, error, erased) in [(1, 0, 1), (1, 1, 1), (2, 1, 0), (1, 2, 1), (2, 2, 0)]
                {
                    if error > C::POWER_MAX {
                        continue;
                    }
                    // The 4 million mixed patterns per sector at L = 5 would take minutes.
                    let covered = self.distance < 5 || erased == 0;
                    if covered && pattern.cost + cost < self.distance {
                        let mut extended = pattern.clone();
                        extended.qubit_next = qubit + 1;
                        extended.cost += cost;
                        extended.error[qubit] = error;
                        extended.erasure[qubit] = erased;
                        stack.push(extended);
                    }
                }
            }
        }
    }
}

/// Theorem 1 of arXiv:1709.06218: t erasures and s errors outside them are corrected when
/// t + 2s < L. The decoder does not know which erased edges carry an error, so every subset is
/// tried. L = 5 covers unerased errors only.
///
/// The proof carries over to qutrits: the error must leave every charged cluster, so each growth
/// step still covers a new half-edge of it.
#[test]
fn every_error_below_half_the_distance_is_corrected() {
    check_theorem_1::<Parity>();
    check_theorem_1::<Trit>();
}

fn check_theorem_1<C: Charge>() {
    for (growth, forest) in RULES {
        for distance in [2, 3, 4, 5] {
            let lattice = ToricLattice::new(distance).expect("the distance is supported");
            for (graph, dual) in [(lattice.primal_graph(), false), (lattice.dual_graph(), true)] {
                let decoder = GraphDecoder::<C>::new(graph, growth, forest);
                Sector { distance, dual, decoder }.check_all_patterns();
            }
        }
    }
}

#[test]
fn toric_batches_match_single_shots_and_each_sector() {
    for (distance, percent) in [(2, 30), (3, 10), (8, 10), (17, 8), (32, 12)] {
        for (growth, forest) in RULES {
            check_toric_batch::<Parity>(distance, percent, growth, forest);
            check_toric_batch::<Trit>(distance, percent, growth, forest);
        }
    }
}

fn check_toric_batch<C: Charge>(distance: usize, percent: u64, growth: Growth, forest: Forest) {
    let shots = 50;
    let lattice = ToricLattice::new(distance).expect("the distance is supported");
    let decoder = SectorsDecoder::<C>::new(lattice, growth, forest);
    let shape = decoder.shape();
    let (primal, dual) = (lattice.primal_graph(), lattice.dual_graph());
    let qubits = lattice.qubit_count();

    let mut random = Random(distance as u64);
    let mut syndromes = Vec::new();
    let mut erasures = Vec::new();
    for _ in 0..shots {
        syndromes.extend(syndrome_of::<C>(&primal, &random.powers::<C>(qubits, percent)));
        syndromes.extend(syndrome_of::<C>(&dual, &random.powers::<C>(qubits, percent)));
        erasures.extend(random.bits(qubits, 5));
    }
    let mut workspace = decoder.workspace();
    // Start from ones, so that a decoder which does not clear its output fails.
    let mut corrections = vec![1; shots * shape.output_len];
    decoder
        .decode_batch(&mut workspace, shots, &syndromes, Some(&erasures), &mut corrections)
        .expect("the syndromes come from errors");

    let rows = syndromes.chunks_exact(shape.syndrome_len).zip(erasures.chunks_exact(qubits));
    let outputs = corrections.chunks_exact(shape.output_len);
    assert_eq!(outputs.len(), shots);
    for (shot, ((observed, erasure), correction)) in rows.zip(outputs).enumerate() {
        let (x_correction, z_correction) = correction.split_at(qubits);
        let reproduced =
            [syndrome_of::<C>(&primal, z_correction), syndrome_of::<C>(&dual, x_correction)]
                .concat();
        assert_eq!(reproduced, observed, "L={distance} {growth:?} {forest:?} shot {shot}");

        let mut single = vec![0; shape.output_len];
        decoder
            .decode(&mut workspace, observed, Some(erasure), &mut single)
            .expect("the batch decoded the same shot");
        assert_eq!(single, correction, "L={distance} {growth:?} {forest:?} shot {shot}");
    }
}

#[test]
fn malformed_toric_inputs_are_rejected_by_position() {
    let lattice = ToricLattice::new(3).expect("the distance is supported");
    let decoder = ToricDecoder::new(lattice, Growth::Weighted, Forest::Search);
    let mut workspace = decoder.workspace();
    let mut correction = vec![0; 36];
    let mut decode = |syndrome: &[u8], erasure: Option<&[u8]>| {
        decoder.decode(&mut workspace, syndrome, erasure, &mut correction)
    };
    let length = |input, expected, actual| DecodeError::Length { input, expected, actual };
    assert_eq!(decode(&[0; 17], None), Err(length(Input::Syndrome, 18, 17)));
    assert_eq!(decode(&[0; 18], Some(&[0; 36])), Err(length(Input::Erasure, 18, 36)));

    // Index 13 is in the plaquette half.
    let mut syndrome = [0; 18];
    syndrome[13] = 2;
    let not_binary = DecodeError::NotBinary { input: Input::Syndrome, index: 13, value: 2 };
    assert_eq!(decode(&syndrome, None), Err(not_binary));
    // One plaquette defect cannot exist on a torus. Its component's lowest check is plaquette 0.
    syndrome[13] = 1;
    let unsatisfiable = DecodeError::Unsatisfiable { check: 9 };
    assert_eq!(decode(&syndrome, None), Err(unsatisfiable));

    let mut corrections = vec![0; 72];
    let batch = [[0; 18], syndrome].concat();
    assert_eq!(
        decoder.decode_batch(&mut workspace, 2, &batch, None, &mut corrections),
        Err(BatchError::Shot { shot: 1, source: unsatisfiable })
    );
    assert_eq!(
        decoder.decode_batch(&mut workspace, 2, &batch[1..], None, &mut corrections),
        Err(BatchError::Shape(length(Input::Syndrome, 36, 35)))
    );
}

#[test]
fn malformed_qutrit_inputs_are_rejected_by_position() {
    let lattice = ToricLattice::new(3).expect("the distance is supported");
    let decoder = QutritToricDecoder::new(lattice, Growth::Weighted, Forest::Search);
    let mut workspace = decoder.workspace();
    let mut correction = vec![0; 36];
    let mut decode = |syndrome: &[u8], erasure: Option<&[u8]>| {
        decoder.decode(&mut workspace, syndrome, erasure, &mut correction)
    };
    let mut syndrome = [0; 18];
    syndrome[13] = 3;
    let not_ternary = DecodeError::NotTernary { input: Input::Syndrome, index: 13, value: 3 };
    assert_eq!(decode(&syndrome, None), Err(not_ternary));
    // Two equal charges cancel for qubits but not here.
    syndrome[13] = 1;
    syndrome[14] = 1;
    assert_eq!(decode(&syndrome, None), Err(DecodeError::Charged { check: 9 }));
    syndrome[17] = 1;
    assert_eq!(decode(&syndrome, None), Ok(()));
    // An erasure is still a yes or a no.
    let mut erasure = [0; 18];
    erasure[4] = 2;
    let not_binary = DecodeError::NotBinary { input: Input::Erasure, index: 4, value: 2 };
    assert_eq!(decode(&syndrome, Some(&erasure)), Err(not_binary));
}
