//! Seeded simulation of the decoder through its public interface. A failure prints the seed or the error
//! pattern that replays it.

use qutric_core::{DecodingGraph, ToricLattice};
use qutric_decoder::{
    BatchError, DecodeError, Growth, Input, ToricDecoder, UnionFindDecoder, Workspace,
};

const GROWTHS: [Growth; 3] = [Growth::Weighted, Growth::WeightedEdges, Growth::Uniform];

/// `SplitMix64`, so that a seed replays the same shots on every platform.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn below(&mut self, bound: usize) -> usize {
        (self.next() % bound as u64) as usize
    }

    fn bits(&mut self, len: usize, probability: f64) -> Vec<u8> {
        let threshold = (probability * u64::MAX as f64) as u64;
        (0..len)
            .map(|_| u8::from(self.next() < threshold))
            .collect()
    }
}

fn syndrome(graph: &DecodingGraph, error: &[u8]) -> Vec<u8> {
    let mut syndrome = vec![0; graph.node_count()];
    for (edge, &bit) in error.iter().enumerate() {
        for node in graph.endpoints(edge as u32) {
            syndrome[node as usize] ^= bit;
        }
    }
    syndrome
}

/// Any connected or disconnected multigraph without self-loops, with isolated nodes and parallel edges.
fn random_graph(rng: &mut Rng) -> DecodingGraph {
    let nodes = 2 + rng.below(30);
    let edges = (0..rng.below(80))
        .map(|_| {
            let a = rng.below(nodes);
            let b = (a + 1 + rng.below(nodes - 1)) % nodes;
            [a as u32, b as u32]
        })
        .collect();
    DecodingGraph::new(nodes, edges).unwrap()
}

#[test]
fn corrections_reproduce_the_syndrome_on_random_graphs() {
    for growth in GROWTHS {
        // One workspace serves every graph, so state left over from any shot would corrupt a later one.
        let mut reused = Workspace::new(32, 80);
        for seed in 0..20_000 {
            let mut rng = Rng(seed);
            let decoder = UnionFindDecoder::new(random_graph(&mut rng), growth);
            let graph = decoder.graph();
            let density = [0.02, 0.1, 0.3, 0.5, 1.0][rng.below(5)];
            let erased = [0.0, 0.1, 0.5, 1.0][rng.below(4)];
            let erasure = rng.bits(graph.edge_count(), erased);
            let observed = syndrome(graph, &rng.bits(graph.edge_count(), density));

            let mut correction = vec![0; graph.edge_count()];
            let metrics = decoder
                .decode_with_metrics(&mut reused, &observed, Some(&erasure), &mut correction)
                .unwrap_or_else(|error| panic!("{growth:?} seed {seed}: {error}"));
            assert_eq!(
                syndrome(graph, &correction),
                observed,
                "{growth:?} seed {seed}"
            );
            assert_eq!(
                metrics.defects,
                observed.iter().map(|&bit| u64::from(bit)).sum::<u64>()
            );

            let mut fresh = vec![0; graph.edge_count()];
            decoder
                .decode(
                    &mut decoder.workspace(),
                    &observed,
                    Some(&erasure),
                    &mut fresh,
                )
                .unwrap();
            assert_eq!(fresh, correction, "workspace reuse, {growth:?} seed {seed}");
        }
    }
}

/// A random syndrome is solvable exactly when every connected component has even parity.
#[test]
fn unsatisfiable_syndromes_are_reported_and_leave_the_workspace_clean() {
    for growth in GROWTHS {
        let mut reused = Workspace::new(32, 80);
        let mut failures = 0;
        for seed in 0..20_000 {
            let mut rng = Rng(seed);
            let decoder = UnionFindDecoder::new(random_graph(&mut rng), growth);
            let graph = decoder.graph();
            let observed = rng.bits(graph.node_count(), 0.15);

            // Label components by repeated relaxation, independently of the decoder's disjoint sets.
            let mut label: Vec<u32> = (0..graph.node_count() as u32).collect();
            for _ in 0..graph.node_count() {
                for edge in 0..graph.edge_count() as u32 {
                    let [a, b] = graph.endpoints(edge).map(|node| node as usize);
                    let low = label[a].min(label[b]);
                    (label[a], label[b]) = (low, low);
                }
            }
            let mut odd = vec![false; graph.node_count()];
            for (node, &bit) in observed.iter().enumerate() {
                odd[label[node] as usize] ^= bit == 1;
            }

            let mut correction = vec![0; graph.edge_count()];
            match decoder.decode(&mut reused, &observed, None, &mut correction) {
                Ok(()) => {
                    assert!(!odd.contains(&true), "{growth:?} seed {seed}");
                    assert_eq!(
                        syndrome(graph, &correction),
                        observed,
                        "{growth:?} seed {seed}"
                    );
                }
                Err(DecodeError::Unsatisfiable { check }) => {
                    assert!(odd[check], "{growth:?} seed {seed}: check {check}");
                    assert!(correction.iter().all(|&bit| bit == 0));
                    failures += 1;
                }
                Err(error) => panic!("{growth:?} seed {seed}: {error}"),
            }
        }
        assert!(
            (5_000..19_000).contains(&failures),
            "both outcomes must be common: {failures}"
        );
    }
}

/// Whether a closed set of edges winds around the torus, from the crossings of one row and one column of
/// edges in the sector's own graph.
fn is_logical(l: usize, residual: &[u8], dual: bool) -> bool {
    let parity = |support: &mut dyn Iterator<Item = usize>| {
        support.fold(0, |parity, qubit| parity ^ residual[qubit]) == 1
    };
    let horizontal = |r: usize, c: usize| r * l + c;
    let vertical = |r: usize, c: usize| l * l + r * l + c;
    if dual {
        // X residuals fail on overlap with Z1 = h(0, c) or Z2 = v(r, 0).
        parity(&mut (0..l).map(|c| horizontal(0, c))) || parity(&mut (0..l).map(|r| vertical(r, 0)))
    } else {
        // Z residuals fail on overlap with X1 = h(r, 0) or X2 = v(0, c).
        parity(&mut (0..l).map(|r| horizontal(r, 0))) || parity(&mut (0..l).map(|c| vertical(0, c)))
    }
}

/// Theorem 1 of arXiv:1709.06218: t erasures and s errors outside them are corrected when t + 2s < L.
/// The decoder does not know which erased edges carry an error, so every subset is tried. L = 5 covers
/// unerased errors only, because its 4 million mixed patterns per sector take minutes.
#[test]
fn every_error_below_half_the_distance_is_corrected() {
    for growth in GROWTHS {
        for l in [2, 3, 4, 5] {
            let lattice = ToricLattice::new(l).unwrap();
            for (graph, dual) in [
                (lattice.primal_graph(), false),
                (lattice.dual_graph(), true),
            ] {
                let decoder = UnionFindDecoder::new(graph, growth);
                let mut workspace = decoder.workspace();
                let qubits = lattice.qubit_count();
                // Each qubit is clean, erased without error, erased with error, or in error: cost 0, 1, 1, 2.
                let mut stack = vec![(0, 0, vec![0u8; qubits], vec![0u8; qubits])];
                while let Some((first, cost, error, erasure)) = stack.pop() {
                    let observed = syndrome(decoder.graph(), &error);
                    let mut correction = vec![0; qubits];
                    decoder
                        .decode(&mut workspace, &observed, Some(&erasure), &mut correction)
                        .unwrap();
                    let residual: Vec<u8> =
                        error.iter().zip(&correction).map(|(e, c)| e ^ c).collect();
                    assert!(
                        syndrome(decoder.graph(), &residual)
                            .iter()
                            .all(|&bit| bit == 0)
                            && !is_logical(l, &residual, dual),
                        "{growth:?} L={l} dual={dual} error={error:?} erasure={erasure:?}"
                    );
                    for qubit in first..qubits {
                        for (extra, is_error, is_erased) in [(1, 0, 1), (1, 1, 1), (2, 1, 0)] {
                            if cost + extra < l && (l < 5 || is_erased == 0) {
                                let (mut error, mut erasure) = (error.clone(), erasure.clone());
                                error[qubit] = is_error;
                                erasure[qubit] = is_erased;
                                stack.push((qubit + 1, cost + extra, error, erasure));
                            }
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn toric_batches_match_single_shots_and_each_sector() {
    for (l, probability) in [(2, 0.3), (3, 0.1), (8, 0.1), (17, 0.08), (32, 0.12)] {
        for growth in GROWTHS {
            let lattice = ToricLattice::new(l).unwrap();
            let decoder = ToricDecoder::new(lattice, growth);
            let (primal, dual) = (lattice.primal_graph(), lattice.dual_graph());
            let (qubits, shots) = (lattice.qubit_count(), 50);
            let mut rng = Rng(l as u64);
            let mut syndromes = Vec::new();
            let mut erasures = Vec::new();
            for _ in 0..shots {
                let (x, z) = (rng.bits(qubits, probability), rng.bits(qubits, probability));
                syndromes.extend(syndrome(&primal, &z));
                syndromes.extend(syndrome(&dual, &x));
                erasures.extend(rng.bits(qubits, 0.05));
            }
            let mut workspace = decoder.workspace();
            let mut corrections = vec![1; shots * decoder.correction_len()];
            decoder
                .decode_batch(
                    &mut workspace,
                    shots,
                    &syndromes,
                    Some(&erasures),
                    &mut corrections,
                )
                .unwrap();
            for shot in 0..shots {
                let observed = &syndromes[shot * 2 * l * l..][..2 * l * l];
                let row = &corrections[shot * 2 * qubits..][..2 * qubits];
                let (x, z) = row.split_at(qubits);
                assert_eq!(
                    [syndrome(&primal, z), syndrome(&dual, x)].concat(),
                    observed
                );

                let mut single = vec![0; 2 * qubits];
                let erasure = &erasures[shot * qubits..][..qubits];
                decoder
                    .decode(&mut workspace, observed, Some(erasure), &mut single)
                    .unwrap();
                assert_eq!(single, row, "L={l} {growth:?} shot {shot}");
            }
        }
    }
}

#[test]
fn malformed_toric_inputs_are_rejected_by_position() {
    let decoder = ToricDecoder::new(ToricLattice::new(3).unwrap(), Growth::Weighted);
    let mut workspace = decoder.workspace();
    let mut correction = vec![0; 36];
    let mut decode = |syndrome: &[u8], erasure: Option<&[u8]>| {
        decoder.decode(&mut workspace, syndrome, erasure, &mut correction)
    };
    let length = |input, expected, actual| {
        Err(DecodeError::Length {
            input,
            expected,
            actual,
        })
    };
    assert_eq!(decode(&[0; 17], None), length(Input::Syndrome, 18, 17));
    assert_eq!(
        decode(&[0; 18], Some(&[0; 36])),
        length(Input::Erasure, 18, 36)
    );

    // Index 13 is in the plaquette half.
    let mut syndrome = [0; 18];
    syndrome[13] = 2;
    let not_binary = DecodeError::NotBinary {
        input: Input::Syndrome,
        index: 13,
        value: 2,
    };
    assert_eq!(decode(&syndrome, None), Err(not_binary));
    // One plaquette defect cannot exist on a torus. Its component's lowest check is plaquette 0.
    syndrome[13] = 1;
    assert_eq!(
        decode(&syndrome, None),
        Err(DecodeError::Unsatisfiable { check: 9 })
    );

    let mut corrections = vec![0; 72];
    let batch = [[0; 18], syndrome].concat();
    assert_eq!(
        decoder.decode_batch(&mut workspace, 2, &batch, None, &mut corrections),
        Err(BatchError::Shot {
            shot: 1,
            source: DecodeError::Unsatisfiable { check: 9 }
        })
    );
    assert_eq!(
        decoder.decode_batch(&mut workspace, 2, &batch[1..], None, &mut corrections),
        Err(BatchError::Shape(DecodeError::Length {
            input: Input::Syndrome,
            expected: 36,
            actual: 35
        }))
    );
}
