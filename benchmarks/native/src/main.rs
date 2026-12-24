//! Times the Rust decoder without Python, on syndromes that `suite.py` wrote.
//!
//! Usage: `qutric-native-benchmark MODE GROWTH REPEATS SYNDROMES CORRECTIONS toric DISTANCE`, or
//! `... graph NODES EDGES`, where EDGES is a file of little-endian u32 endpoint pairs. Writes the
//! corrections to CORRECTIONS and one line of JSON to standard output.
//!
//! MODE `time` measures batches and single calls. MODE `loop` only decodes the batch REPEATS times,
//! so that a profiler sees nothing else.

use std::error::Error;
use std::io::Write;
use std::time::Instant;
use std::{env, fs, io};

use qutric_core::{DecodingGraph, ToricLattice};
use qutric_decoder::{
    BatchError, DecodeError, Forest, Growth, ShotShape, ToricDecoder, UnionFindDecoder, Workspace,
};

/// What to measure, apart from the decoder.
struct Run {
    profiling: bool,
    repeats: u32,
    shape: ShotShape,
    syndromes: Vec<u8>,
    construction_ns: u128,
    workspace: Workspace,
}

fn main() -> Result<(), Box<dyn Error>> {
    let arguments: Vec<String> = env::args().skip(1).collect();
    let arguments: Vec<&str> = arguments.iter().map(String::as_str).collect();
    let [mode, growth, repeats, syndromes, corrections, ref problem @ ..] = arguments[..] else {
        return Err("see the usage at the top of main.rs".into());
    };
    let profiling = match mode {
        "time" => false,
        "loop" => true,
        _ => return Err("mode must be time or loop".into()),
    };
    let growth = match growth {
        "weighted" => Growth::Weighted,
        "uniform" => Growth::Uniform,
        _ => return Err("growth must be weighted or uniform".into()),
    };
    let repeats = repeats.parse()?;
    let syndromes = fs::read(syndromes)?;

    let start = Instant::now();
    let output = match *problem {
        ["toric", distance] => {
            let decoder =
                ToricDecoder::new(ToricLattice::new(distance.parse()?)?, growth, Forest::Search);
            let workspace = decoder.workspace();
            let construction_ns = start.elapsed().as_nanos();
            let shape = decoder.shape();
            Run { profiling, repeats, shape, syndromes, construction_ns, workspace }.measure(
                |workspace, syndrome, correction| {
                    decoder.decode(workspace, syndrome, None, correction)
                },
                |workspace, shots, syndromes, corrections| {
                    decoder.decode_batch(workspace, shots, syndromes, None, corrections)
                },
            )?
        }
        ["graph", nodes, edges] => {
            let graph = DecodingGraph::new(nodes.parse()?, read_endpoints(edges)?)?;
            let decoder = UnionFindDecoder::new(graph, growth, Forest::Search);
            let workspace = decoder.workspace();
            let construction_ns = start.elapsed().as_nanos();
            let shape = decoder.shape();
            Run { profiling, repeats, shape, syndromes, construction_ns, workspace }.measure(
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

fn read_endpoints(path: &str) -> Result<Vec<[u32; 2]>, Box<dyn Error>> {
    let bytes = fs::read(path)?;
    let (pairs, rest) = bytes.as_chunks::<8>();
    if !rest.is_empty() {
        return Err("the edge file ends inside a pair".into());
    }
    let endpoints = pairs.iter().map(|&[a, b, c, d, e, f, g, h]| {
        [u32::from_le_bytes([a, b, c, d]), u32::from_le_bytes([e, f, g, h])]
    });
    Ok(endpoints.collect())
}

impl Run {
    /// Times batches and single calls, on the given syndromes and on all-zero ones. Returns the
    /// corrections of the given syndromes.
    fn measure(
        self,
        decode: impl Fn(&mut Workspace, &[u8], &mut [u8]) -> Result<(), DecodeError>,
        decode_batch: impl Fn(&mut Workspace, usize, &[u8], &mut [u8]) -> Result<(), BatchError>,
    ) -> Result<Vec<u8>, Box<dyn Error>> {
        let Self { profiling, repeats, shape, syndromes, construction_ns, mut workspace } = self;
        let shots = syndromes.len() / shape.syndrome_len;
        let shots_f64 = f64::from(u32::try_from(shots)?);
        let mut corrections = vec![0; shots * shape.output_len];
        let mut stdout = io::stdout().lock();
        if profiling {
            let start = Instant::now();
            for _ in 0..repeats {
                decode_batch(&mut workspace, shots, &syndromes, &mut corrections)?;
            }
            let ns_per_shot =
                start.elapsed().as_secs_f64() * 1e9 / (shots_f64 * f64::from(repeats));
            writeln!(stdout, "{{\"batch_ns_per_shot\": {ns_per_shot}}}")?;
            return Ok(corrections);
        }

        write!(stdout, "{{\"construction_ns\": {construction_ns}")?;
        let zeros = vec![0; syndromes.len()];
        for (prefix, rows) in [("zero_", &zeros), ("", &syndromes)] {
            let mut batches = Vec::new();
            for _ in 0..=repeats {
                let start = Instant::now();
                decode_batch(&mut workspace, shots, rows, &mut corrections)?;
                batches.push(start.elapsed().as_secs_f64() * 1e9 / shots_f64);
            }
            // The first pass warms the caches and is not reported.
            let batches = &batches[1..];

            let mut calls = Vec::new();
            for _ in 0..repeats {
                let outputs = corrections.chunks_exact_mut(shape.output_len);
                for (syndrome, correction) in rows.chunks_exact(shape.syndrome_len).zip(outputs) {
                    let start = Instant::now();
                    decode(&mut workspace, syndrome, correction)?;
                    calls.push(start.elapsed().as_nanos());
                }
            }
            calls.sort_unstable();
            let median = calls.get(calls.len() / 2).ok_or("there is nothing to time")?;
            write!(stdout, ", \"{prefix}batch_ns_per_shot\": {batches:?}")?;
            write!(stdout, ", \"{prefix}call_ns_p50\": {median}")?;
        }
        writeln!(stdout, "}}")?;
        Ok(corrections)
    }
}
