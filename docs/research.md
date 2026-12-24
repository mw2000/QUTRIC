# Research foundations

This page records what the published thresholds assume, which paper each part of QUTRIC follows, and which optimization to try next. The bibliography is in [papers/README.md](../papers/README.md). "DN" below means Delfosse and Nickerson, [arXiv:1709.06218v3](https://arxiv.org/abs/1709.06218v3), the version published as Quantum 5, 595 (2021). Section, figure and table numbers refer to v3.

## What the 9.9% and 2.6% thresholds assume

**Both numbers belong to the Weighted Growth decoder, not to the basic union-find decoder.** Uniform growth gives 9.2% and 2.4% (DN Section 5). The abstract and Table 1 quote 9.9% and 2.6% without saying so.

| Assumption | 9.9% (2D) | 2.6% (2+1D) | Where DN says it |
| --- | --- | --- | --- |
| Noise | Independent Z errors with probability p_Z per qubit, no erasure | Phenomenological: each qubit gets a Z error with probability p_Z between rounds, and each measurement outcome flips with the same probability p_Z, no erasure | Section 1 "Error model"; Section 6; Fig. 6 caption |
| Error sectors | One: phase flips, detected by vertex operators. "The X-part of a Pauli error can be corrected identically" | Same | Section 1; Table 1 caption |
| Geometry | Square lattice on an L×L torus, n = 2L² qubits | The same torus repeated in time, giving a cubic syndrome lattice | Section 1; Fig. 1 axis label; Section 6; Section 6.1 ("we have only simulated the performance on a torus") |
| Measurement | Perfect, one round | L rounds for lattice size L | Abstract; Section 6 |
| Decoder | Union-find with Weighted Growth, then peeling | Same, on the 3D graph with no other change | Section 5; Fig. 5 legend; Section 6 |
| Growth order | Always grow the cluster with the smallest boundary, by one half-edge | Same | Section 5; half-edge step in Algorithms 1 and 2 |
| Sizes L | 10, 18, 26, 34 | 6, 10, 14, 18 | Fig. 6(a), 6(b) legends |
| Error rates plotted | 9.2% to 10.5%, every 0.1% | 2.40% to 2.80%, every 0.05% | Fig. 6(a), 6(b) axes |
| Samples | Repeated until at least 10,000 failures per point | Same | Appendix B |
| Threshold estimate | Method not stated. Appendix B only points at plots of logical error rate against p_Z | Same | Appendix B; Fig. 6 |

These are not depolarizing thresholds, and p_Z is the marginal phase-flip rate. Depolarizing noise of strength p gives each sector a marginal rate of 2p/3, so decoding the sectors separately puts the 2D threshold at a depolarizing strength of about 14.9%. That conversion is ours, not DN's. Circuit-level noise is outside the paper: Section 7 says it still "will need to be studied".

The 10⁹ trials in Fig. 7 belong to a different experiment, below threshold with 10% erasure. The 10⁶ trials in Fig. 1 belong to the timing experiment.

### What DN leaves unspecified

| Gap | Why it matters | What QUTRIC should do |
| --- | --- | --- |
| Definition of a logical failure: either of the two logical qubits, or one of them | Changes every logical error rate, though not the asymptotic crossing | Count a shot as failed when either logical qubit fails, and record both separately |
| End of the 2+1D experiment: a final perfect round, or periodic time. Fig. 6(b) says only "3d toric code" | Changes finite-size logical error rates and crossings | Use periodic time to compare with Fig. 6(b), and L noisy rounds plus one perfect round, as [Huang et al.](https://arxiv.org/abs/2004.04693) do in Section III, for a memory experiment. Never mix the two in one fit |
| Meaning of "boundary size": boundary vertices, or edges leaving the cluster | Changes growth order, with a small effect on logical error rates | Name the choice. The decoders count vertices, which is what Section 4.2 stores. Counting edges fits Fig. 6 slightly better |
| Ties between clusters of equal boundary size | **Decides whether one-at-a-time Weighted Growth beats uniform growth at all** | Grow the least recently grown cluster first. Of the three rules tried, only this one comes near Fig. 6. Growing all tied clusters in one round needs no rule and does about as well |
| When the order is recomputed: after each cluster grows, or once per pass | Section 5 says "always", which suggests after each growth, but gives no pseudocode | Recompute after each growth step. DN's curves [may come from rounds](#duplicate-roots-would-explain-most-of-the-gap) |
| Spanning forest and root choice for peeling | Any choice is valid, but corrections differ | Use a deterministic rule and document it |
| Fitting method, crossing rule and uncertainty | 9.9% and 2.6% have no error bars, so there is no published interval to agree with | Fit a finite-size scaling form, report its interval, and list pairwise crossings |
| Exact trials per point, random generator, seeds | The published runs cannot be replayed | Store our own |

DN also describes the implementation in Section 1 as "without periodic boundary conditions", which conflicts with the torus simulations. Section 6.1 settles it for the numerics.

### What the published curves show

DN prints no table of values, but the plots are vector graphics. [papers/read_thresholds.py](../papers/read_thresholds.py) reads their data points into [papers/1709.06218-thresholds.csv](../papers/1709.06218-thresholds.csv). The arXiv source also contains two uniform-growth plots that the paper never shows; those rows are marked `source only`, and nothing in the paper describes how they were run.

The script fits P = a + bx + cx² with x = (p − p_c)L^μ to the points within 0.5% (2D) or 0.2% (2+1D) of the crossing. The weights assume exactly 10,000 failures per point. These fits are ours, not DN's.

| Curves | DN reports | Crossings of size pairs | Fit, all L | Fit, smallest L dropped | Logical error rate at p_c |
| --- | --- | --- | --- | --- | --- |
| 2D weighted | 9.9% | 9.79% to 9.91% | 9.85% (χ²/dof 36/39) | 9.87% (32/28) | 26% |
| 2+1D weighted | 2.6% | 2.62% to 2.67% | 2.64% (165/30) | 2.63% (80/21) | 11% to 12% |
| 2D uniform (source only) | 9.2% | 9.16% to 9.45% | 9.30% (25/20) | 9.25% (7/15) | 23% to 24% |
| 2+1D uniform (source only) | 2.4% | 2.37% to 2.43% | 2.40% (64/15) | 2.39% (46/10) | 9% to 10% |

The 2+1D crossings fall steadily as L grows, from 2.67% for L = 6 and 10 to 2.62% for L = 14 and 18, and the scaling form fits poorly. Treat 2.6% as a rounded value from small lattices. Fig. 5(b) itself plots the zero-erasure weighted point near 2.65%.

### Which unstated choices fit Fig. 6

[papers/infer_choices.py](../papers/infer_choices.py) simulates a separate union-find decoder under several readings of the paper and compares each with DN's points for the same growth rule. The first four rows below use weighted growth. The gap is our logical error rate minus DN's, averaged over the shared points.

| Reading | 2D gap | 2D fit | 2+1D gap | 2+1D fit |
| --- | --- | --- | --- | --- |
| Boundary counted in edges, least recently grown first | -0.46 pp | 9.97% | -0.11 pp | 2.66% |
| Boundary counted in vertices, least recently grown first | -0.71 pp | 9.99% | -0.50 pp | 2.67% |
| Edges, random ties | +7.13 pp | 9.48% | +13.33 pp | 2.37% |
| Edges, most recently grown first | +12.27 pp | 9.28% | not run | not run |
| Uniform growth | no shared points | 9.70% | -2.85 pp | 2.52% |

The 2+1D columns use periodic time, and every row counts a failure when either spatial logical flips. With an open end (L noisy rounds and a perfect one), the first reading is 2.45 pp below DN on average, and its fit moves to 2.76%. That fit is poor (χ²/dof 119/19), so it shows finite-size drift and does not estimate a different threshold.

**The evidence favours periodic time and either-logical failures.** This is our inference; DN states neither. Two mismatches remain in this table:

- The best reading is close but not exact (χ² 174 in 2D and 54 in 2+1D, on 24 points each). It falls below DN as L grows: by 1.04 pp at L = 34 in 2D and 0.54 pp at L = 18 in 2+1D.
- Uniform growth fails far less often than DN's source-only curves and fits 9.70% and 2.52%, against DN's 9.2% and 2.4%. The reference decoder [shows the same gap](reference-decoder.md#limits).

### Duplicate roots would explain most of the gap

**DN's curves look like the output of a decoder that kept duplicate roots in its growth list.** This is an inference about code we cannot see. The printed Algorithm 2 rules duplicates out: its step (iv) replaces roots "in a way that does not create duplicated elements". Section 4.2 first describes the step without that condition, then explains the fix under "Avoiding growth duplication".

Without the fix, a cluster is listed once for each listed cluster that fused into it. If it is listed twice, it grows twice in a round before any fusion, so it advances a full edge instead of a half-edge. Large odd clusters then grow too fast, and the decoder fails more often.

[papers/duplicate_roots.py](../papers/duplicate_roots.py) simulates every point in DN's plots, with periodic time in 2+1D and a failure when either logical flips. Each round grows the listed clusters at once, then fuses them. For weighted growth, a round grows only the clusters tied for the smallest boundary, which needs no tie rule. χ² assumes 10,000 failures per DN point and covers the points inside the plots' axes. The thresholds use the same fit and window for our counts as for DN's points.

| Growth | Boundary | Duplicates | 2D χ² / points | 2D fit | 2+1D χ² / points | 2+1D fit |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform | | kept | **32 / 28** | 9.32% | 279 / 32 | 2.387% |
| Uniform | | removed | 692 / 28 | 9.75% | 9547 / 32 | 2.519% |
| *DN's points, uniform* | | | | *9.30%* | | *2.399%* |
| Weighted, in rounds | edges | kept | **75 / 56** | 9.89% | **95 / 36** | 2.646% |
| Weighted, in rounds | vertices | kept | 104 / 56 | 9.92% | 260 / 36 | 2.652% |
| Weighted, in rounds | edges | removed | 261 / 56 | 10.00% | 110 / 36 | 2.662% |
| Weighted, in rounds | vertices | removed | 345 / 56 | 9.99% | 379 / 36 | 2.666% |
| *DN's points, weighted* | | | | *9.85%* | | *2.644%* |

One change accounts for uniform and weighted growth together, and in 2D it also removes the drift with L: at L = 34 the weighted gap is 0.13 pp with duplicates and 1.36 pp without, counting edges. Three limits remain:

- **Uniform growth in 2+1D is close, not exact.** At L = 6 our rates are 4% lower than DN's on average, and DN's own sampling error does not explain that. Something else differs there.
- In 2+1D weighted growth, one DN point (L = 14, p = 2.4%) gives 52 of the 95. Without it, χ² is 43 on 35 points. Duplicates matter less here: the main evidence is L = 18, where χ² falls from 73 to 18 on 9 points.
- DN's 2+1D points outside the axes cannot test any reading. At L = 6, 10 and 14 the weighted curves scatter around a smooth curve far more than 10,000 failures allow (χ² 231, 570 and 518, on 17, 17 and 14 degrees of freedom). Our simulated curves do not.

Another defect with the same effect would fit as well, so this does not prove how DN's code worked. It gives no reason to change QUTRIC's decoders. They follow the printed algorithm, which fails less often than the published curves.

### Reproduction targets

1. Weighted growth in 2D against 9.9%, with L = 10, 18, 26, 34 and p_Z from 9.2% to 10.5%.
2. Weighted growth in 2+1D against 2.6%, with L = 6, 10, 14, 18, L rounds in periodic time, q = p, and p_Z from 2.4% to 2.8%. Report runs that end in a perfect round separately, and do not compare them with the CSV point by point.
3. Uniform growth against 9.2% and 2.4%, as a control. Expect a miss: a decoder that follows Algorithm 2 fails less often than DN's curves. [Duplicate roots](#duplicate-roots-would-explain-most-of-the-gap) are the likely reason. Do not tune the decoder to match.
4. Logical error rates point by point against the CSV. At 10,000 failures DN's own relative sampling error is at most 1%, so this tests far more than the crossing does. Expect differences of about 1 pp at L = 34 in 2D with one-at-a-time growth, and more with vertex counting.

Do not test the uniform decoder against 9.9%. A correct implementation will miss it.

## Which paper each algorithm follows

### Implemented

| Part of QUTRIC | Source | How QUTRIC differs |
| --- | --- | --- |
| Toric code, logical operators, homology test for failure (`lattice.py`) | Dennis et al., Section III.A | Conventions are our own; see [conventions.md](conventions.md) |
| Space-time graph for repeated measurement (`space_time_edges`) | Dennis et al., Section IV.B; DN Section 6 | Ends in a perfect round. Periodic time exists only for the comparison with Fig. 6(b) |
| Cluster growth by half-edges until no cluster is odd | DN Section 2 (Algorithm 1), Section 4.3 (Algorithm 2) | None known |
| Union by size, path compression, boundary lists | DN Sections 4.1 and 4.2 | Rust uses path halving, and links boundary lists in constant time where DN appends the shorter list |
| Weighted growth, the default | DN Section 5 | Adds a tie rule: least recently grown first |
| Erasure input and peeling | Delfosse and Zémor, Algorithm 1 and Theorem 1 | Fixes the spanning forest: breadth-first from the lowest node |
| Guaranteed correction when t + 2s < L, used in tests | DN Theorem 1 | None |
| Circuit-level noise and extraction order | Huang et al., Section III and Fig. 2 | Rates are separate parameters. The default circuit prepares star ancillas with Hadamards; see [noise.md](noise.md) |
| Sampling | Gidney, Sections 3 and 5.6 (Stim) | Used as a library |
| Matching baselines | Higgott, Section 3; Higgott and Gidney, Section 3; Wu and Zhong | Used as libraries. PyMatching 2 runs Sparse Blossom, not the local matching of Higgott, Section 4 |
| Threshold fit | Wang et al., Section IV.B | Fixes the exponent of the finite-size correction and varies it to get a range |

**"Weighted" has two meanings.** DN's weighted growth orders clusters by boundary size, and every edge counts the same. Huang et al., Section II, give edges different lengths according to their error probability. QUTRIC implements only the first.

### Planned or possible

These are the research directions in the project specification. None is implemented.

| Direction | Start from |
| --- | --- |
| Weighted edges for circuit-level noise | Huang et al., Section II: growth by the smallest remaining edge weight, and a minimum-weight forest. Wu et al. relate it to the blossom algorithm |
| Union-find without the usual disjoint-set optimizations | Griffiths and Browne, Section III.B: union by size and path compression did not pay in their simulated hardware design |
| Geometry-specialized decoding, SIMD, cache-aware layouts | Fu et al., Section III-B; Gidney, Section 5.1 |
| Sparse and adaptive decoding | Delfosse (lazy decoder); Higgott and Gidney, Section 3.4 |
| Parallel cluster growth | Liyanage et al. (Helios); Chan and Benjamin (Actis); Ziad et al. (LCD). All target hardware or local processors |
| Streaming space-time decoding | Skoric et al.; Tan et al.; Wu and Zhong |
| Use of X-Z correlations from Y errors | Lin and Lai |
| Open boundaries | Delfosse and Zémor, Algorithm 2 |
| AI-assisted heuristics | No paper reviewed |

Chen, Yan and Cui, Section 2.4, prepare toric-code ground states with a unitary circuit. QUTRIC does not use that circuit: its experiments start from a noiseless stabilizer measurement. They put Z checks on vertices and X checks on plaquettes, the opposite of our convention.

## The reference decoder matches the published algorithm

We found no discrepancy between `python/qutric/reference.py` and DN. Its growth matched the separate decoder in `papers/infer_choices.cpp`, written from the paper alone, on every shot of a one-off comparison in 2D and 2+1D, with and without erasures and for both growth rules. Logical outcomes sometimes differed, because the two build different spanning forests and DN allows any. The comparison script is not committed. The committed evidence is in [reference-decoder.md](reference-decoder.md#evidence-that-it-is-correct).

Two differences from DN's curves remain, and neither contradicts the paper's text. Uniform growth fails less often than DN's curves, which [duplicate roots in DN's runs](#duplicate-roots-would-explain-most-of-the-gap) would mostly explain. Counting boundary edges fits Fig. 6 better than counting nodes.

## How other projects measure speed

| Project | Method | What to copy or avoid |
| --- | --- | --- |
| Stim (`src/stim/perf.perf.h`) | Repeats each benchmark until a time target, and prints the result beside a stored goal | Fixed time targets suit small kernels. Goals tied to one machine do not transfer |
| PyMatching (`benchmarks/surface_codes`) | At least 10,000 Stim shots held in memory, one warm-up decode, then one timed batch | Warm up first, because the graph is built on first use. Report repeats, which its example omits |
| Fusion Blossom (`benchmark`) | Pre-generated syndrome files, with the correctness checker off while timing | Decode identical syndromes with every decoder, and check them outside the timed region |
| QEC Playground | Records time per decoding stage | Stage times show where an optimization can pay. Total time does not |

QUTRIC's [benchmark suite](../benchmarks/README.md) already follows these rules. `benchmarks/profile_rust.py` splits union-find time by phase.

## Shortlist for one new optimization

**Ideas 1 and 3 are built.** The exact first round makes the Rust decoder 1.2x to 1.6x faster on most workloads. The logical-only decoder is another 1.2x to 1.9x faster when only logical flips are needed. Ideas 2, 4 and 5 are not implemented, and their speedups are hypotheses.

### Most growth happens in the first round

Every defect starts with a boundary of one node, so weighted growth first grows each defect once, in node order. Without erasures, the result is the same as growing all of them at once: an edge gets one half-edge from each end that is a defect. [papers/growth_profile.py](../papers/growth_profile.py) checks this on every shot and counts what remains afterwards. Each row is one sector and 400 shots.

| Noise | L | p | Defects per shot | Settled by round one | Shots finished by round one | Growth steps per defect |
| --- | --- | --- | --- | --- | --- | --- |
| Code capacity | 17 | 1% | 11.3 | 96.8% | 85.0% | 1.03 |
| Code capacity | 17 | 5% | 49.7 | 74.3% | 3.0% | 1.14 |
| Code capacity | 17 | 10% | 85.5 | 31.9% | 0.0% | 1.20 |
| Phenomenological, 9 rounds + 1 | 9 | 1% | 44.4 | 92.7% | 36.0% | 1.05 |
| Phenomenological, 13 rounds + 1 | 13 | 1% | 132.2 | 93.0% | 4.5% | 1.05 |

"Settled" means that the defect's cluster was even after round one and never changed again. Round one is 1/1.14, or 88%, of all growth steps even at p = 5%. These are counts, not times: later steps grow larger clusters and cost more each.

### Result: the first round in one pass

Before the round was built, the hypothesis was that it would help most below p = 5%. In fact the gain is similar at every error rate where the timings are stable, and at p = 5% it is larger on the bigger lattices.

The decoder now adds the first half-edges of all defects in one pass, merges once, and queues only the clusters that are still odd. It also finds defects by scanning the syndrome eight checks at a time. It does not use one-bit-per-check lattice planes as first proposed, because every half-edge still has to be written where later clusters can see it.

Corrections did not change. The suite compared 300 shots per workload with the reference decoder and found no difference, and [a test](../tests/test_rust_decoder.py) replays a syndrome that fails if the growth order after the round is recorded wrongly.

| Noise | L | p | Before, µs per shot | After, µs per shot | Speedup | Lowest to highest | p99 speedup |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Code capacity | 5 | 5.0% | 1.87 | 1.45 | 1.29x | 1.08x to 1.69x | 1.15x |
| Code capacity | 9 | 5.0% | 7.58 | 5.58 | 1.36x | 0.92x to 1.81x | 1.27x |
| Code capacity | 13 | 5.0% | 13.07 | 9.70 | 1.35x | 1.26x to 1.72x | 1.27x |
| Code capacity | 17 | 5.0% | 23.47 | 17.05 | 1.38x | 1.22x to 1.47x | 1.30x |
| Code capacity | 25 | 5.0% | 57.95 | 37.00 | 1.57x | 1.45x to 1.67x | 1.40x |
| Code capacity | 33 | 5.0% | 95.20 | 66.02 | 1.44x | 1.37x to 1.56x | 1.39x |
| Code capacity | 17 | 0.1% | 1.27 | 0.63 | 2.02x | 0.91x to 4.17x | 1.24x |
| Code capacity | 17 | 1.0% | 3.73 | 3.12 | 1.20x | 0.61x to 1.49x | 1.59x |
| Code capacity | 17 | 3.0% | 12.50 | 8.91 | 1.40x | 1.35x to 1.52x | 1.32x |
| Code capacity | 17 | 8.0% | 41.63 | 32.03 | 1.30x | 1.06x to 1.44x | 1.28x |
| Code capacity | 17 | 10.0% | 52.84 | 40.97 | 1.29x | 1.25x to 2.89x | 1.25x |
| Phenomenological | 5 | 1.0% | 1.63 | 1.35 | 1.20x | 1.03x to 1.35x | 1.16x |
| Phenomenological | 9 | 1.0% | 9.77 | 7.21 | 1.36x | 0.99x to 1.53x | 1.29x |
| Phenomenological | 13 | 1.0% | 31.72 | 23.04 | 1.38x | 1.25x to 1.48x | 1.33x |
| Phenomenological | 9 | 0.1% | 1.46 | 1.20 | 1.22x | 0.78x to 2.24x | 1.27x |
| Phenomenological | 9 | 2.5% | 31.00 | 24.67 | 1.26x | 1.12x to 1.37x | 1.21x |

Times come from `benchmarks/suite.py --config full` on one CPU of a shared virtual machine: two runs per commit, alternating, five repeats each. "Lowest to highest" divides the extreme repeats. Where that range reaches below 1.00x, noise could explain the difference, so do not quote the 2.02x at p = 0.1%. Raw results are in [benchmarks/results/first-round](../benchmarks/results/first-round). To print the table again:

```sh
cd benchmarks/results/first-round
uv run ../../compare.py rust-weighted --old old1.json old2.json --new new1.json new2.json
```

Decoding with erasures takes the old path and gains only the faster scan. Uniform growth also gains only the scan.

### Idea 3 measured: logical flips without peeling

**`LogicalUnionFindDecoder` returns only the logical flips, 1.2x to 1.9x faster than the full decoder and 1.7x to 3.3x faster than PyMatching's equivalent mode.** It is a separate decoder. The full correction and its bits did not change.

It fails exactly as often as the full decoder, because its answer is always the logical flips of the full correction. Each node of a cluster stores which logical operators its path to the root crosses. If every grown edge agrees with those paths, all corrections inside the cluster flip the same logical operators, so the flips can be added up while clusters merge. If an edge disagrees, the cluster wraps around a logical operator, and the decoder peels that shot.

[simulations/logical_flips.py](../simulations/logical_flips.py) compares the decoders on identical errors in one sector, with weighted growth. No shot differs. The 1.45 million shots include many where peeling is needed.

| Noise | L | p | Shots | Failures, both union-find modes | Failures, matching | Shots peeled |
| --- | --- | --- | --- | --- | --- | --- |
| Code capacity | 17 | 1.0% | 200,000 | 0.000% | 0.000% | 0.00% |
| Code capacity | 9 | 5.0% | 400,000 | 1.369% | 0.823% | 1.68% |
| Code capacity | 17 | 5.0% | 400,000 | 0.111% | 0.050% | 0.14% |
| Code capacity | 17 | 8.0% | 200,000 | 7.334% | 4.792% | 7.31% |
| Code capacity | 17 | 10.0% | 100,000 | 27.329% | 21.834% | 24.40% |
| Phenomenological | 9 | 1.0% | 100,000 | 0.009% | 0.002% | 0.02% |
| Phenomenological | 9 | 2.5% | 50,000 | 6.168% | 2.284% | 9.31% |

The speed comes with union-find's lower accuracy: matching still fails less often. Times are µs per shot in batches, on the same syndromes.

| Noise | L | p | Full correction | PyMatching, logicals only | Logicals only | Over full correction | Lowest to highest | Over PyMatching | Lowest to highest |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Code capacity | 5 | 5.0% | 1.44 | 2.13 | 1.22 | 1.18x | 0.88x to 1.61x | 1.75x | 1.31x to 2.60x |
| Code capacity | 9 | 5.0% | 5.04 | 7.22 | 3.30 | 1.53x | 1.38x to 2.01x | 2.19x | 2.05x to 2.56x |
| Code capacity | 13 | 5.0% | 9.41 | 16.44 | 6.72 | 1.40x | 0.97x to 1.53x | 2.45x | 1.66x to 2.95x |
| Code capacity | 17 | 5.0% | 18.47 | 27.26 | 11.68 | 1.58x | 1.18x to 1.88x | 2.33x | 1.86x to 2.50x |
| Code capacity | 25 | 5.0% | 35.94 | 56.14 | 26.57 | 1.35x | 1.19x to 1.54x | 2.11x | 1.87x to 2.32x |
| Code capacity | 33 | 5.0% | 64.15 | 99.86 | 48.60 | 1.32x | 1.15x to 1.53x | 2.05x | 1.86x to 2.37x |
| Code capacity | 17 | 0.1% | 0.53 | 0.60 | 0.28 | 1.88x | 1.28x to 2.44x | 2.11x | 1.93x to 2.38x |
| Code capacity | 17 | 1.0% | 2.53 | 3.44 | 1.88 | 1.35x | 0.86x to 1.89x | 1.83x | 1.15x to 2.11x |
| Code capacity | 17 | 3.0% | 8.58 | 12.42 | 6.03 | 1.42x | 1.38x to 1.52x | 2.06x | 1.99x to 3.00x |
| Code capacity | 17 | 8.0% | 30.46 | 66.57 | 23.24 | 1.31x | 1.18x to 1.42x | 2.86x | 2.64x to 3.23x |
| Code capacity | 17 | 10.0% | 40.87 | 113.50 | 34.48 | 1.19x | 1.08x to 1.24x | 3.29x | 3.09x to 3.54x |
| Phenomenological | 5 | 1.0% | 1.33 | 1.70 | 0.90 | 1.48x | 1.27x to 1.75x | 1.90x | 1.80x to 2.08x |
| Phenomenological | 9 | 1.0% | 6.97 | 9.33 | 4.52 | 1.54x | 1.38x to 1.84x | 2.06x | 1.84x to 2.37x |
| Phenomenological | 13 | 1.0% | 22.33 | 32.11 | 14.55 | 1.54x | 1.44x to 2.05x | 2.21x | 1.93x to 2.74x |
| Phenomenological | 9 | 0.1% | 0.95 | 1.22 | 0.55 | 1.73x | 0.43x to 2.75x | 2.21x | 0.63x to 2.42x |
| Phenomenological | 9 | 2.5% | 23.92 | 44.06 | 16.62 | 1.44x | 1.32x to 1.82x | 2.65x | 2.34x to 3.13x |

Times come from two runs of `benchmarks/suite.py --config full` on one CPU of a shared virtual machine, five repeats each, alternating with two runs of the previous commit. Code-capacity rows decode both sectors. "Lowest to highest" divides the extreme repeats, and noise could explain a row whose range reaches below 1.00x. The gain shrinks near threshold, where more clusters wrap: at p = 8% and 10% the 99th percentile of single-call latency is 2% to 5% worse than for the full decoder.

The full decoder showed no clear change against the previous commit: its median ratios are 0.89x to 1.15x, and at p = 0.1%, L = 17 they are too noisy to read. Raw results are in [benchmarks/results/logical-flips](../benchmarks/results/logical-flips). `old` files are commit 4996ed0. `new` files say d860db8, which became the commit that added this decoder after a rebase that left the decoder and benchmark code unchanged. To print the comparisons:

```sh
cd benchmarks/results/logical-flips
uv run ../../compare.py rust-logicals --old-decoder rust-weighted --old new1.json new2.json --new new1.json new2.json
uv run ../../compare.py rust-logicals --old-decoder pymatching-logicals --old new1.json new2.json --new new1.json new2.json
uv run ../../compare.py rust-weighted --old old1.json old2.json --new new1.json new2.json
```

Higgott and Gidney describe union-find without full peeling in Appendix A of Sparse Blossom, using compressed cluster trees. Detecting wraps, and peeling only then, is what makes our answer equal to the full correction's. We have not searched for prior art on that step.

### Ranking

| Rank | Idea | Hypothesis | Same corrections? |
| --- | --- | --- | --- |
| 1 (built) | Exact parallel first round | Computing round one with word operations on a bit-packed lattice, then queueing only the clusters that are still odd, cuts decode time most below p = 5% | Yes, bit for bit |
| 2 | Bit-sliced first round over 64 shots | One word per node, one bit per shot, makes round one cheaper per shot than idea 1 in large batches at low p, and loses at high p | Yes, bit for bit |
| 3 (built) | Logical flips without peeling | Tracking logical crossings during merges removes the forest and the correction array when only logical flips are needed | Same logical flips, by falling back to peeling when a cluster wraps |
| 4 | Bucket queue | First-in-first-out buckets indexed by boundary size replace the binary heap in constant time per step | Yes, bit for bit |
| 5 | Streaming windows | Decoding overlapping time windows bounds latency and memory for long experiments at a small accuracy cost | No |

**1. Exact parallel first round.** Beyond Blossom (Fu et al., Section III-A) does the closest thing for exact matching: its local predecoder gave a further 2.49x to 5.19x over its SIMD version. The lazy decoder, Smith et al. and Promatch settle easy defects locally but may change the answer. The union-find decoder [backlog](https://github.com/jcedrik/backlog/blob/main/docs/decoder.md) has two such modes, both up to 1.9x faster. The mode that settles part of a shot changes answers, because union-find no longer sees the settled defects. Keeping their half-edges and growth order avoids that, and is the possible contribution here. backlog also warns that the time saved is much smaller than the share of defects settled.

**2. Bit-sliced first round.** Stim samples many shots per word this way (Gidney, Section 5.1). Our searches found no CPU union-find decoder that does it, which does not prove that none exists. The gain depends on shots finishing early: 85.0% do at p = 1%, L = 17, but 3.0% at p = 5%.
- Measure throughput against batch size, including the transposition into bit slices. Single-shot latency cannot improve.

**3. Logical flips without peeling.** Built and measured [above](#idea-3-measured-logical-flips-without-peeling). It mostly reproduces Higgott and Gidney, Appendix A.

**4. Bucket queue.** [qsurface](https://qsurface.readthedocs.io/en/latest/decoders/unionfind.html) already grows clusters from buckets. Clusters enter in the order in which they last grew, so each bucket keeps our tie rule without sorting. At least 99.3% of growth steps in the profile involve a boundary of 16 nodes or fewer, so few buckets are needed. Idea 1 now empties most of the queue, so little gain is left.
- Measure queue time first. If it is under 5% of decode time, stop.

**5. Streaming windows.** Skoric et al. and Tan et al. cover this well, and Tan et al. already use union-find inside the windows. It also needs open time boundaries, which neither decoder supports.
- Measure time per round and logical error rate against window size, with whole-history decoding as the baseline.

We left out three ideas. Dropping union by size and path compression is published (Griffiths and Browne). Parallel growth inside one shot pays for synchronization: in Beyond Blossom's ablation at d = 13 and p = 0.1%, decoding the two sectors on separate cores raised the time from 1.831 µs to 2.798 µs. A GPU adds transfer cost, and we have no evidence that the workload needs one.

### How to judge the result

1. Profile the Rust decoder with `benchmarks/profile_rust.py` before writing code. If the idea targets a small share of the time, change the ranking.
2. Fix the baseline commit, the workloads in `benchmarks/configs/full.json` and the smallest speedup worth keeping before the first measurement.
3. Decode the same syndromes with both versions. For ideas 2 and 4, any differing correction is a bug.
4. Report every workload, including those that got slower, with medians, repeats and tail latency.
