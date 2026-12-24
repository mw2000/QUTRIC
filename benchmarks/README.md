# Decoder benchmarks

The suite times each decoder on the same seeded syndromes and keeps simulation, initialization, call overhead and decoding apart.

```sh
uv run benchmarks/suite.py --config quick --out /tmp/bench                # under a minute
uv run benchmarks/suite.py --config full --out benchmarks/results/<name>
uv run benchmarks/report.py benchmarks/results/<name>                     # summary.md and figures
```

Run the full configuration from a clean commit on an idle machine. `configs/` holds the seeds, distances, error rates and repeat counts. The noise is code capacity: every qubit suffers an X flip and a Z flip independently, each with probability p.

## What runs

| Decoder | Returns |
| --- | --- |
| `pymatching` | The full correction, in QUTRIC's layout. Compare union-find with this one |
| `pymatching-logicals` | Only the four predicted logical flips, which is less work |
| `noop` | A zero correction. It shows the cost of the harness, and is not a decoder |

Each decoder and workload pair gets a new process pinned to one CPU. All of them must report the same SHA-256 of the syndromes. A slow decoder that cannot finish every shot in the time limit takes a prefix of the same samples, and `shots` records how many.

## What each number means

An all-zero syndrome needs no decoding, so its time is overhead. Subtracting it isolates decoding without touching the decoder's own code.

| Stage | Definition |
| --- | --- |
| Simulate | Sampling errors and computing syndromes, before any decoder runs |
| Import | Loading the decoder's library |
| Construct | Building the decoder from the lattice |
| First decode | One decode on a new decoder. PyMatching finishes its graph here |
| Batch overhead | Time per all-zero shot in the largest batch |
| Decode | Time per real shot in the largest batch, minus batch overhead |
| Extra in a batch call of one | Time for a batch call holding one all-zero shot, minus batch overhead |
| Extra in a single call | Median `decode` call on an all-zero syndrome, minus batch overhead. This is mostly Python binding cost |

- **Throughput** is the median over repeats of the largest batch, on one CPU. Syndrome bits per second is that times 2L².
- **Latency** times every single `decode` call, over several passes. It includes about 0.1 µs of clock and loop cost. `best_of_passes_ns` keeps each shot's fastest pass, which removes interruptions by the machine and leaves the variation between syndromes. A percentile needs at least ten samples beyond it.
- **Allocations** counts `malloc`-family calls through a preloaded shim, in a separate process so the shim cannot slow the timings. Python's own objects are included, so the batched figure is the one that shows the decoder's native code.
- **Memory** is resident set size. Decoder MiB covers the graph, the workspace and the outputs of the runs.
- **Process scaling** runs independent decoders, one per CPU. It measures the machine and memory contention, not threading inside a decoder.
- **Hardware counters** come from `perf_event_open`. Events the kernel refuses are listed under `counters_unavailable` with the reason. Many virtual machines, including Amp orbs, offer none.
- **Steal** (`steal_ms`) is time the hypervisor gave to other machines. Distrust a run where it is large.

A wrong syndrome is a decoder bug. A logical failure is not, and different decoders can fail on different shots.
