//! Times the Rust decoder without Python, on syndromes that `suite.py` wrote.
//!
//! Usage: `qutric-native-benchmark GROWTH REPEATS SYNDROMES CORRECTIONS toric DISTANCE`, or
//! `... graph NODES EDGES`, where EDGES is a file of little-endian u32 endpoint pairs. Writes the
//! corrections to CORRECTIONS and prints JSON.

use std::{env, error::Error, fs, time::Instant};

use qutric_core::{DecodingGraph, ToricLattice};
use qutric_decoder::{BatchError, DecodeError, Growth, ToricDecoder, UnionFindDecoder, Workspace};

fn main() -> Result<(), Box<dyn Error>> {
    let arguments: Vec<String> = env::args().skip(1).collect();
    let arguments: Vec<&str> = arguments.iter().map(String::as_str).collect();
    let [growth, repeats, syndromes, corrections, ref problem @ ..] = arguments[..] else {
        return Err("see the usage at the top of main.rs".into());
    };
    let growth = match growth {
        "weighted" => Growth::Weighted,
        "uniform" => Growth::Uniform,
        _ => return Err("growth must be weighted or uniform".into()),
    };
    let repeats: usize = repeats.parse()?;
    let syndromes = fs::read(syndromes)?;

    let start = Instant::now();
    let output = match *problem {
        ["toric", distance] => {
            let decoder = ToricDecoder::new(ToricLattice::new(distance.parse()?)?, growth);
            let workspace = decoder.workspace();
            let construction = start.elapsed().as_nanos();
            measure(
                Run {
                    repeats,
                    syndromes,
                    construction,
                    workspace,
                },
                [decoder.syndrome_len(), decoder.correction_len()],
                |workspace, syndrome, correction| {
                    decoder.decode(workspace, syndrome, None, correction)
                },
                |workspace, shots, syndromes, corrections| {
                    decoder.decode_batch(workspace, shots, syndromes, None, corrections)
                },
            )?
        }
        ["graph", nodes, edges] => {
            let endpoints = fs::read(edges)?
                .as_chunks::<4>()
                .0
                .iter()
                .map(|&id| u32::from_le_bytes(id))
                .collect::<Vec<_>>()
                .as_chunks::<2>()
                .0
                .to_vec();
            let graph = DecodingGraph::new(nodes.parse()?, endpoints)?;
            let decoder = UnionFindDecoder::new(graph, growth);
            let workspace = decoder.workspace();
            let construction = start.elapsed().as_nanos();
            measure(
                Run {
                    repeats,
                    syndromes,
                    construction,
                    workspace,
                },
                [decoder.graph().node_count(), decoder.graph().edge_count()],
                |workspace, syndrome, correction| {
                    decoder.decode(workspace, syndrome, None, correction)
                },
                |workspace, shots, syndromes, corrections| {
                    decoder.decode_batch(workspace, shots, syndromes, None, corrections)
                },
            )?
        }
        _ => return Err("the problem must be toric DISTANCE or graph NODES EDGES".into()),
    };
    fs::write(corrections, output)?;
    Ok(())
}

struct Run {
    repeats: usize,
    syndromes: Vec<u8>,
    construction: u128,
    workspace: Workspace,
}

/// Times batches and single calls, on the given syndromes and on all-zero ones.
fn measure(
    run: Run,
    [syndrome_len, correction_len]: [usize; 2],
    decode: impl Fn(&mut Workspace, &[u8], &mut [u8]) -> Result<(), DecodeError>,
    decode_batch: impl Fn(&mut Workspace, usize, &[u8], &mut [u8]) -> Result<(), BatchError>,
) -> Result<Vec<u8>, Box<dyn Error>> {
    let Run {
        repeats,
        syndromes,
        construction,
        mut workspace,
    } = run;
    let shots = syndromes.len() / syndrome_len;
    let zeros = vec![0; syndromes.len()];
    let mut corrections = vec![0; shots * correction_len];
    print!("{{\"construction_ns\": {construction}");
    for (prefix, rows) in [("zero_", &zeros), ("", &syndromes)] {
        // The first pass warms the caches and is not reported.
        let mut batch = Vec::with_capacity(repeats + 1);
        for _ in 0..=repeats {
            let start = Instant::now();
            decode_batch(&mut workspace, shots, rows, &mut corrections)?;
            batch.push(start.elapsed().as_nanos() as f64 / shots as f64);
        }
        let mut calls = Vec::with_capacity(repeats * shots);
        for _ in 0..repeats {
            let outputs = corrections.chunks_exact_mut(correction_len);
            for (syndrome, correction) in rows.chunks_exact(syndrome_len).zip(outputs) {
                let start = Instant::now();
                decode(&mut workspace, syndrome, correction)?;
                calls.push(start.elapsed().as_nanos());
            }
        }
        calls.sort_unstable();
        print!(
            ", \"{prefix}batch_ns_per_shot\": {:?}, \"{prefix}call_ns_p50\": {}",
            &batch[1..],
            calls[calls.len() / 2]
        );
    }
    println!("}}");
    Ok(corrections)
}
