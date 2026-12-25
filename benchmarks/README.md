# Decoder benchmarks

The suite times each decoder on the same seeded syndromes and keeps simulation, initialization, call overhead and decoding apart.

```sh
uv run benchmarks/suite.py --config quick --out /tmp/bench                # about two minutes
uv run benchmarks/suite.py --config full --out benchmarks/results/<name>
uv run benchmarks/report.py benchmarks/results/<name>                     # summary.md and figures
```

Run the full configuration from a clean commit on an idle machine. `configs/` holds the seeds, distances, error rates and repeat counts.

`uv run benchmarks/profile_rust.py --distance 17 --probability 0.05` shows where the Rust decoder spends its time, by phase and by source line. It samples the CPU clock with `perf`, so it works without hardware counters. On Debian, install `linux-perf` and `binutils`.

## Qutrit decoders

**QUTRIC's qutrit union-find is faster than every other author's decoder we timed, and close to our own clustering decoder.** That one follows Anwar et al. and Watson et al., and we wrote it in Rust from the papers. It takes 1.04 to 2.04 times as long as union-find in the runs below. Other authors' decoders, timed in [their own code](../experiments/qutrit/authors/README.md), are all slower than union-find, but one is more accurate: a BP+OSD decoder in Rust fails 1.4 to 23 times less often and takes 78 to 1,540 times as long.

**Union-find also leads at L = 5, by 1.09x to 1.62x.** The [separate comparison with other authors' code](../experiments/qutrit/authors/README.md) has clustering ahead in one case, L = 5 and p = 5% with perfect measurement: 0.40 µs against 0.47 µs. The two runs here at that point give union-find a lead of 1.13x and 1.32x, with no overlap between repeats. All three runs timed the same algorithms, but that comparison timed each decoder for only about 4 ms there, so one slow moment of the machine can change the order. We take the longer runs as the better measurement.

Each row compares with `qutrit-rust`, which returns a full correction, on the Z-error sector alone:

| Decoder | Whose code | Time against `qutrit-rust` |
| --- | --- | --- |
| Clustering (Anwar et al., Watson et al.), our default | Ours, Rust | 1.04x to 2.04x |
| Clustering, with the first paper's rule for cancelling charges | Ours, Rust | 1.09x to 1.77x |
| Matching-based clustering (Hutter et al.) | Ours, Rust, not optimized | 5.2x to 835x |
| qLDPC 0.5.1 `GUFDecoder` | Its authors', pure Python | 520x to 890x |
| Minimum weight by integer program | HiGHS through SciPy | 25,000x to 180,000x |

- Union-find has the lower median batch time against both clustering rules in all 17 workloads of `qutrit-full`, and against the default rule in all 4 of `qutrit-all`. In four of them the repeats of union-find and default clustering overlap: L = 9 and 13 at p = 0.05 with perfect measurement, and L = 3 and 5 at p = 0.01 with noisy rounds. The second L = 5 run at that rate does not overlap.
- The slowest 1% of single calls do not separate the two: clustering has the lower 99th percentile on 6 of the 17 workloads of `qutrit-full`.
- On the same 10,000 shots, union-find failed 901 times and clustering 1,186 times at L = 17, p = 0.1, and 611 against 833 times at L = 9, p = 0.03 with noisy rounds. At L = 5 with perfect measurement clustering failed less often, 282 against 292 times at p = 0.05 and 2,417 against 2,492 at p = 0.11. The paper's rule fails more often than both there, 629 and 3,448 times. Most other workloads have too few failures to compare. [experiments/qutrit](../experiments/qutrit/README.md) has the thresholds measured so far.
- Returning only the logical shifts takes 0.68x to 1.03x the time of a full correction. It gains most with noisy rounds at low error rates, and most other gains are within the spread.
- The gap to the matching-based decoder says little about that method. Our version updates a dense table of distances after every merge, which grows as the cube of the number of charges. Its authors sketch a local version that we did not write.
- The gap to qLDPC compares compiled Rust with Python.

[results/qutrit-full](results/qutrit-full/summary.md) has the compiled decoders and [results/qutrit-all](results/qutrit-all/summary.md) adds the slow ones, both at commit `5db5b12` on one CPU of a shared virtual machine.

![Decoding time by distance](results/qutrit-full/qutrit-times.png)

```sh
uv run benchmarks/suite.py --config qutrit-full --out benchmarks/results/<name>
uv run --with qldpc==0.5.1 benchmarks/suite.py --config qutrit-all --out benchmarks/results/<name>
uv run benchmarks/qutrit_report.py benchmarks/results/<name>
```

The rest of this page is about the qubit decoders.

## Results

All times are for one CPU of a shared virtual machine. Each folder keeps the raw timings and names its commit.

### Latest: every decoder at commit `4bda5c5`

[results/2026-12-24-4bda5c5](results/2026-12-24-4bda5c5/summary.md) covers 16 workloads and compares like with like.

- When both return only the logical flips, Rust union-find is 1.8x to 2.9x faster than PyMatching.
- When both return the full correction, it is 1.5x to 3.0x faster. At L = 17, p = 0.001 that gain is within noise.
- Returning only the flips changes no outcome: `rust-logicals` agreed with `rust-weighted` on every shot.

Union-find is less accurate. These are the logical failures in the same 10,000 shots, for the workloads where these decoders finished them all and at least one shot failed:

| Noise | L | p | PyMatching, both forms | Rust weighted and logicals | Rust uniform |
| --- | --- | --- | --- | --- | --- |
| perfect | 5 | 0.05 | 615 | 869 | 915 |
| perfect | 9 | 0.05 | 154 | 247 | 273 |
| perfect | 13 | 0.05 | 38 | 69 | 83 |
| perfect | 17 | 0.05 | 11 | 29 | 33 |
| faulty | 5 | 0.01 | 14 | 32 | 34 |
| faulty | 9 | 0.01 | 0 | 1 | 1 |

### Earlier: before `rust-logicals`, at commit `b43128f`

[results/2026-12-24](results/2026-12-24/summary.md) holds every decoder at commit `b43128f`, with raw timings and a [profile](results/2026-12-24/profile.md) of the Rust decoder.

- Weighted Rust union-find was 1.6x to 3.2x faster than PyMatching across all 16 workloads when both return the full correction.
- Against PyMatching returning only logical flips, it was up to 2.9x faster. Three workloads are within noise: both at p = 0.001, and L = 5 with faulty measurement.
- Union-find is less accurate. At L = 17, p = 0.05 it failed on 29 of 10,000 shots, and PyMatching on 11 of the same shots.
- Building the spanning forest and peeling it is the largest cost at p = 0.05, at 29% of the time. At p = 0.001 it is scanning the syndrome and setting up, at 45%.

### Before and after runs

[results/first-round](results/first-round) holds the before and after runs behind [docs/research.md](../docs/research.md); `compare.py` prints them.

[results/logical-flips](results/logical-flips) holds the runs behind idea 3 in the same document.

### The joining-edge forest

[results/joining-edges](results/joining-edges) compares `forest="joining"` with the default forest and PyMatching at commit `844798f`. All three return only the logical flips.

- Joining is 2.0x to 3.6x faster than PyMatching across the 16 workloads. No repeat came out slower.
- Its speed is close to the default's: 0.88x to 1.22x. Most differences change direction between runs or repeats. At L = 17, p = 0.1 joining was faster in both runs, by 1.11x and 1.14x. At L = 17, p = 0.05 it was slower in both, at 0.98x and 0.94x.

These are the logical failures on the shots that all three decoders finished, for the workloads with at least 200 failures of the default:

| Noise | L | p | Shots | PyMatching | Joining | Default | Speedup over PyMatching |
| --- | --- | --- | --- | --- | --- | --- | --- |
| perfect | 5 | 0.05 | 10,000 | 615 | 825 | 869 | 1.96x |
| perfect | 9 | 0.05 | 10,000 | 154 | 237 | 247 | 2.03x |
| perfect | 17 | 0.08 | 6,447 | 583 | 887 | 955 | 3.03x |
| perfect | 17 | 0.1 | 3,133 | 1,239 | 1,407 | 1,467 | 3.55x |
| faulty | 9 | 0.025 | 8,152 | 217 | 470 | 517 | 2.68x |

The other workloads have too few failures to compare, and joining failed more often in two of them. [experiments/README.md](../experiments/README.md#building-corrections-from-joining-edges-helps-but-leaves-most-of-the-gap) has the accuracy measurement.

The numbers come from `quiet.json`, which ran alone. Other work overlapped the start of `overlapped.json`, so it only shows how much runs differ. To print the speeds:

```sh
R=benchmarks/results/joining-edges/quiet.json
uv run benchmarks/compare.py rust-joining-logicals --old-decoder pymatching-logicals --old $R --new $R
uv run benchmarks/compare.py rust-joining-logicals --old-decoder rust-logicals --old $R --new $R
```

## What runs

| Noise | Problem |
| --- | --- |
| `code_capacity` | Perfect measurement. Every qubit suffers an X flip and a Z flip independently, each with probability p. One call decodes both sectors |
| `phenomenological` | L noisy rounds and a perfect one, with data and measurement errors at the same rate p. One call decodes the Z-error sector, as in the threshold experiments |

Do not compare times between the two: the graphs differ.

| Decoder | Returns |
| --- | --- |
| `pymatching` | The full correction, from the same baseline as the threshold experiments. Compare union-find with this one |
| `pymatching-logicals` | Only the predicted logical flips, which is less work |
| `fusion-blossom` | The full correction, from the serial solver. Its Python interface decodes one shot at a time from a list of defects, so its times include that conversion |
| `reference-weighted`, `reference-uniform` | The full correction, from the readable Python union-find with that growth rule. Its input and output checks always run |
| `rust-weighted`, `rust-uniform` | The full correction, from the Rust union-find through its Python bindings |
| `rust-logicals` | Only the logical flips of the `rust-weighted` correction. The run stops if one shot differs. Compare it with `pymatching-logicals` |
| `rust-joining-logicals` | The same with `forest="joining"`, checked against the full corrections of that forest |
| `noop` | A zero correction. It shows the cost of the harness, and is not a decoder |

Each decoder and workload pair gets a new process pinned to one CPU. All of them must report the same SHA-256 of the syndromes. A slow decoder that cannot finish every shot in the time limit takes a prefix of the same samples, and `shots` records how many. Logical failures are also counted on the shots that every decoder finished, and only those counts compare.

**A Rust number is published only if the decoder agrees with the reference.** For every workload the suite compares the first 300 corrections, or all of them if fewer were timed, with the Python reference using the same growth rule, and stops if one bit differs. `native/` holds a small Rust program that makes the same calls without Python; its corrections must match too.

## What each number means

An all-zero syndrome needs no decoding, so its time is overhead. Subtracting it isolates decoding without touching the decoder's own code.

| Stage | Definition |
| --- | --- |
| Simulate | Sampling errors and computing syndromes, before any decoder runs |
| Import | Loading the decoder's library in a fresh interpreter that already holds NumPy |
| Construct | Building the decoder from the lattice |
| First decode | One decode on a new decoder. PyMatching finishes its graph here |
| Batch overhead | Time per all-zero shot in the largest batch |
| Decode | Time per real shot in the largest batch, minus batch overhead. A decoder that scans the whole lattice even without defects has that scan counted as overhead |
| Extra in a batch call of one | Time for a batch call holding one all-zero shot, minus batch overhead |
| Extra in a single call | Median `decode` call on an all-zero syndrome, minus batch overhead. This is mostly Python binding cost |

- **Throughput** is the median over repeats of the largest batch, on one CPU. Syndrome bits per second is that times the number of nodes in the graph.
- **Latency** times every single `decode` call, over several passes. It includes about 0.1 µs of clock and loop cost. `best_of_passes_ns` keeps each shot's fastest pass, which removes interruptions by the machine and leaves the variation between syndromes. A percentile needs at least ten distinct shots beyond it, because repeated passes add no new syndromes.
- **Allocations** counts `malloc`-family calls through a preloaded shim, in a separate process so the shim cannot slow the timings. Python's own objects are included, so for a native decoder the batched figure is the one that shows its own code.
- **Memory** is resident set size. Decoder MiB covers the graph, the workspace and the outputs of the runs.
- **Process scaling** runs independent decoders, one per CPU. It measures the machine and memory contention, not threading inside a decoder. A virtual machine may misreport which CPUs share a core, so the step from cores to siblings says little about hyperthreading.
- **Hardware counters** come from `perf_event_open`. Events the kernel refuses are listed under `counters_unavailable` with the reason. Many virtual machines, including Amp orbs, offer none.
- **Steal** (`steal_ms`) is time the hypervisor gave to other machines. Distrust a run where it is large.

The suite stops if the machine is suspended during a run, because a virtual machine can resume on another host. In an Amp orb, keep the orb active until the run ends.

A wrong syndrome is a decoder bug. A logical failure is not, and different decoders can fail on different shots. Two exact matchers also differ: when several corrections have the same weight, each breaks the tie in its own way, most often at even L.
