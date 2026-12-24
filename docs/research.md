# Research foundations

The bibliography is in [papers/README.md](../papers/README.md). "DN" below means Delfosse and Nickerson, [arXiv:1709.06218v3](https://arxiv.org/abs/1709.06218v3), the version published as Quantum 5, 595 (2021). Section, figure and table numbers refer to v3.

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
| Ties between clusters of equal boundary size | **Decides whether Weighted Growth beats uniform growth at all** | Grow the least recently grown cluster first. Of the three rules tried, only this one comes near Fig. 6 |
| When the order is recomputed: after each cluster grows, or once per pass | Section 5 says "always", which suggests after each growth, but gives no pseudocode | Recompute after each growth step |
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

**The evidence favours periodic time, either-logical failures and least-recently-grown ties.** This is our inference; DN states none of it. Two mismatches remain:

- The best reading is close but not exact (χ² 174 in 2D and 54 in 2+1D, on 24 points each). It falls below DN as L grows: by 1.04 pp at L = 34 in 2D and 0.54 pp at L = 18 in 2+1D.
- **Uniform growth does not reproduce.** Ours fails less often than DN's source-only curves and fits 9.70% and 2.52%, against DN's 9.2% and 2.4%. The cause is unknown. The reference decoder [shows the same gap](reference-decoder.md#limits).

### Reproduction targets

1. Weighted growth in 2D against 9.9%, with L = 10, 18, 26, 34 and p_Z from 9.2% to 10.5%.
2. Weighted growth in 2+1D against 2.6%, with L = 6, 10, 14, 18, L rounds in periodic time, q = p, and p_Z from 2.4% to 2.8%. Report runs that end in a perfect round separately, and do not compare them with the CSV point by point.
3. Uniform growth against 9.2% and 2.4%, as a control. Expect a miss: the reference decoder and the separate one above both fail less often than DN's. Report it as unexplained instead of tuning the decoder.
4. Logical error rates point by point against the CSV. At 10,000 failures DN's own relative sampling error is at most 1%, so this tests far more than the crossing does. Expect differences of about 1 pp at L = 34 in 2D even with the best reading, and more with vertex counting.

Do not test the uniform decoder against 9.9%. A correct implementation will miss it.
