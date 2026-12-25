# Threshold experiments

**The published union-find thresholds do not reproduce exactly: every one of ours is higher.** The likely reason is that the published simulations grew some clusters twice per round. A simulation with that flaw fits most of the paper's points, while ours follows the printed algorithm, which removes duplicates. This is an inference about code we cannot see. The same pipeline recovers the published matching thresholds, which are the control.

| Decoder and noise | Threshold | Full range | Published |
| --- | --- | --- | --- |
| Weighted growth, perfect measurement | 10.00% | 9.96% to 10.02% | 9.9% |
| Weighted growth counting edges, perfect measurement | 9.99% | 9.96% to 10.02% | 9.9% |
| Uniform growth, perfect measurement | 9.73% | 9.70% to 9.77% | 9.2% |
| Matching, perfect measurement | 10.31% | 10.24% to 10.35% | 10.3% |
| Weighted growth, L noisy rounds, periodic time | 2.66% | 2.65% to 2.66% | 2.6% |
| Weighted growth counting edges, L noisy rounds, periodic time | 2.64% | 2.63% to 2.64% | 2.6% |
| Weighted growth, L noisy rounds, perfect final round | 2.67% | 2.63% to 2.68% | not stated |
| Weighted growth counting edges, L noisy rounds, perfect final round | 2.65% | 2.61% to 2.67% | not stated |
| Uniform growth, L noisy rounds, periodic time | 2.51% | 2.51% to 2.52% | 2.4% |
| Uniform growth, L noisy rounds, perfect final round | 2.53% | 2.48% to 2.55% | not stated |
| Matching, L noisy rounds, perfect final round | 2.95% | 2.87% to 2.99% | 2.9% |

The weighted rows with noisy rounds use L = 6 to 26, and the other noisy rows L = 6 to 18. The published values are from Table 1 and Section 5 of [arXiv:1709.06218](https://arxiv.org/abs/1709.06218), which does not say whether it counts a cluster's boundary in vertices or edges. "Full range" covers the 95% bootstrap interval of every analysis variant described below, so it includes the choice of fit as well as sampling error.

**With periodic time, the weighted estimates have settled.** Crossings of neighbouring sizes fall from 2.68% to 2.66% by L = 14 and 18, then only to 2.65% at L = 22 and 26. The fit over the whole range of p is poor (χ²/dof 260/48), because large lattices stretch the scaling variable. Fits within 0.15% of the crossing are better (χ²/dof 2.0 or less) and give 2.66%, or 2.64% when counting edges.

**With a perfect final round, they have not.** The crossings are still falling, from 2.73% at L = 10 and 14 to 2.66% at L = 22 and 26, and the fits are poor (χ²/dof 446/48). Treat those rows as upper estimates. The last crossing has come down to the periodic value, as expected if the time boundary matters less on larger lattices.

![QUTRIC's weighted-growth failure rates over the published points](figures/published-comparison.svg)

## The difference is in the decoders, not in the analysis

The paper does not say how it estimated its thresholds. We put its plotted points through our fit, and got its own numbers back:

| Published points | Our fit of them | Quoted in the paper |
| --- | --- | --- |
| Weighted, perfect measurement | 9.87% [9.82%, 9.92%] | 9.9% |
| Weighted, 2+1D | 2.61% [2.58%, 2.62%] | 2.6% |
| Uniform, perfect measurement | 9.22% [9.09%, 9.29%] | 9.2% |
| Uniform, 2+1D | 2.38% [2.36%, 2.39%] | 2.4% |

The scaling form fits the two published 2+1D curve sets badly (χ²/dof 84/30 and 48/14), so their ranges are too narrow. The uniform points come from plots in the arXiv source that the paper does not show.

Our decoder is close to the paper on the smallest lattices and fails less often on large ones. The mean ratio of our failure rate to the published one is:

- Weighted, perfect measurement: 1.00 at L = 10, 0.98 at L = 18, 0.96 at L = 26, 0.94 at L = 34.
- Weighted, periodic time: 0.98 at L = 6, 0.98 at L = 10, 0.95 at L = 14, 0.90 at L = 18.
- Uniform, perfect measurement: 1.01 at L = 6, 0.97 at L = 10, 0.93 at L = 14, 0.90 at L = 18, 0.85 at L = 22.
- Uniform, periodic time: 0.92 at L = 6, 0.79 at L = 10, 0.66 at L = 14, 0.55 at L = 18.

These gaps are far outside sampling error. With a perfect final round the weighted ratio drops to 0.63 at L = 18, so periodic time is the closer match to the paper.

### Counting boundary edges closes only part of the weighted gap

We ran both counts of cluster size on the same errors. Counting edges moves the threshold from 10.00% to 9.99% with perfect measurement, and from 2.66% to 2.64% with periodic time.

| Weighted growth | Counting vertices, χ² | Counting edges, χ² | Points |
| --- | --- | --- | --- |
| Perfect measurement | 788 | 431 | 56 |
| Periodic time | 926 | 127 | 36 |

It fits the paper's points better because it fails slightly more often, and it still falls below them as L grows. Vertex counting stays the default: it is the more accurate decoder here, and we do not choose a rule because it lands on a published number.

### Duplicate growth explains most of the rest

When several listed clusters fuse, their shared root can appear in the growth list more than once, and the cluster then grows twice in a round. The paper describes this problem in Section 4.2, and step (iv) of its Algorithm 2 avoids it. A simulation without that step matches the uniform points with perfect measurement (χ² 32 on 28 points, against 692 without duplicates). It also explains most of the other curves, including the weighted ones when each round grows all the smallest clusters together.

We found this by trying variants, so it was then tested with separate code and new seeds in [papers/duplicate_roots.py](../papers/duplicate_roots.py). [docs/research.md](../docs/research.md#duplicate-roots-would-explain-most-of-the-gap) has every number. One mismatch remains: uniform growth in 2+1D is close but not exact (χ² 279 on 32 points), and at L = 6 the simulation fails 4% less often than the paper.

## What was simulated

- Independent Z errors at rate p, decoded on the star sector alone. These are not depolarizing thresholds.
- L noisy rounds whose outcomes flip at rate q = p. The paper does not say how its runs end, so there are two versions. In the files ending in `-periodic` the last round connects to the first, which no experiment can do but which fits the published points better. In the other `-3d` files a perfect round follows, and qubits suffer errors before that round too.
- A shot fails when the residual flips either logical qubit. The results also count each one alone.
- Weighted growth grows the odd cluster with the fewest boundary vertices. Among equals the least recently grown goes first, then the lowest vertex ID. The `edges-*` files also run a version that counts [boundary edges](../docs/reference-decoder.md#how-weighted-edges-counts-edges) instead. The tie rule is ours and [changes accuracy a lot](../docs/reference-decoder.md#ties-decide-whether-weighted-growth-helps).
- Every decoder in a file decodes the same errors, and `errors_sha256` identifies them. An error depends only on the seed, noise model, L, p and chunk index.

`check-2d` and `check-3d` run the Python reference and Fusion Blossom on the first shots of the main runs. The reference and Rust decoders failed on the same shots. The two matchers can break ties between equal-weight corrections differently, so their failure counts differ slightly. No correction in any file left a syndrome behind.

## How a threshold is estimated

The fit is P = a₀ + a₁x + a₂x² + bL^(-ω) with x = (p - p_th)L^(1/ν), by binomial maximum likelihood. The interval is a parametric bootstrap with 1,000 resamples. The full range also covers ω = 1 and 3 instead of 2, and a cubic polynomial.

The L^(-ω) term matters. Without it, the matching run gave 10.375% [10.363%, 10.388%] with χ²/dof = 65/31, a precise and wrong answer, because small lattices cross higher. We chose the form on matching data, where the answer is known, before running union-find. [finite_size.py](finite_size.py) repeats the matching fit over L = 6 to 50 and gives 10.28% to 10.36% for any ω from 0.5 to 4. It also repeats the noisy weighted fits on narrower ranges of p.

## Accuracy against matching

Matching fails less often at every point, and its lead grows with L below threshold. These rows are the lowest error rates sampled:

| Noise | L | Weighted | Uniform | Matching | Weighted / matching |
| --- | --- | --- | --- | --- | --- |
| Perfect measurement, p = 9.2% | 10 | 20.88% | 22.28% | 18.96% | 1.10 |
| Perfect measurement, p = 9.2% | 34 | 13.36% | 16.76% | 9.37% | 1.42 |
| Perfect final round, p = 2.4% | 6 | 7.33% | 8.39% | 5.57% | 1.31 |
| Perfect final round, p = 2.4% | 18 | 1.97% | 3.92% | 0.51% | 3.89 |

All three decoders saw the same errors: 100,000 shots per point with perfect measurement and 200,000 with a perfect final round.

## Building corrections from joining edges helps, but leaves most of the gap

**On large lattices this rule closes less than a fifth of the gap to matching, and it does not move the threshold.** Union-find ends with clusters of grown edges, and any spanning forest of them gives a valid correction. The default forest is a breadth-first search over all grown edges. The option `forest="joining"` keeps only the edges that joined two different clusters, taking the edges that each growth step completes in increasing ID. Growth and the final clusters are the same.

All three decoders saw the same errors. These rows cover every point near threshold, with 200,000 shots each, and every 95% interval on the change excludes zero:

| Noise | Failures against the default | Gap to matching closed, smallest L | Gap to matching closed, largest L |
| --- | --- | --- | --- |
| Perfect measurement, p = 9.5% to 10.7% | 2.7% to 5.3% fewer | 65% to 74% at L = 10 | 17% to 20% at L = 34 |
| Perfect final round, p = 2.4% to 3.0% | 10.7% to 13.2% fewer | 49% to 55% at L = 6 | 15% to 18% at L = 18 |
| Periodic time, p = 2.4% to 3.0% | 9.1% to 14.4% fewer | 40% to 46% at L = 6 | 16% to 18% at L = 18 |

| Threshold, with full range | Default | Joining | Matching |
| --- | --- | --- | --- |
| Perfect measurement | 9.98% [9.95%, 10.00%] | 9.98% [9.95%, 10.01%] | 10.33% [10.27%, 10.36%] |
| Perfect final round | 2.68% [2.63%, 2.70%] | 2.67% [2.61%, 2.69%] | above the sampled range |
| Periodic time | 2.66% [2.65%, 2.66%] | 2.65% [2.64%, 2.66%] | 2.93% [2.89%, 2.94%] |

The fits with a perfect final round are poor (χ²/dof 144/34 for joining), and so is the periodic matching fit (431/34).

Below threshold the gain is similar where it can be measured. At p = 8% with perfect measurement it is 5.9% to 6.5%, and at p = 2.2% with a perfect final round 9.4% to 13.0%. These points had too few failures to show a difference either way:

- Perfect measurement, 1,000,000 shots: L = 18 at p = 4%, and L = 26 and 34 at p = 4% and 5%. At L = 26, p = 5% joining failed 16% more often, with an interval from 5% fewer to 38% more.
- Perfect final round, 500,000 shots: L = 10 at p = 1%, L = 14 at p = 1% and 1.4%, and L = 18 at p = 1%, 1.4% and 1.8%.

Joining costs about the same time as the default and is 2.0x to 3.6x faster than PyMatching when all three return only the logical flips. [benchmarks/](../benchmarks/README.md#the-joining-edge-forest) has the timings.

### Shots with a wrapping cluster hold most of the gap

Two forests can disagree about a logical operator only if a cluster wraps around the torus ([Wu et al.](https://arxiv.org/abs/2211.03288), Section 4.4.2). No forest rule can fix the other failures. The syndrome alone decides whether a cluster wraps, so a decoder could hand just those shots to matching. We counted what that would give, on 400,000 shots per point with perfect measurement and 200,000 with a perfect final round:

| Noise | L | Wrapped shots | Default failures | Matching on wrapped shots only | Matching on all shots | Gap closed |
| --- | --- | --- | --- | --- | --- | --- |
| Perfect measurement, p = 8% | 18 | 6.9% | 27,442 | 20,928 | 21,693 | 113% ± 6% |
| Perfect measurement, p = 8% | 34 | 2.3% | 9,499 | 6,389 | 5,785 | 84% ± 4% |
| Perfect measurement, p = 9.9% | 34 | 21.4% | 102,400 | 81,697 | 78,720 | 87% ± 2% |
| Perfect final round, p = 2.2% | 10 | 3.6% | 4,548 | 2,342 | 2,492 | 107% ± 5% |
| Perfect final round, p = 2.2% | 18 | 0.8% | 1,092 | 392 | 263 | 84% ± 5% |
| Perfect final round, p = 2.6% | 18 | 8.3% | 12,067 | 4,898 | 3,481 | 83% ± 1% |

Above 100% the combination fails less often than matching alone, which happens on the smaller lattices. The share falls as L grows, so larger lattices may keep more of the gap. These are counts from decoding every shot with both decoders. Nobody has built or timed the combination.

### The rule is not new

[qsurface](https://qsurface.readthedocs.io/en/latest/decoders/unionfind.html) has it as `dynamic_forest`, and [Karil et al.](https://arxiv.org/abs/2612.11609) use it as a baseline. A brief search found no published accuracy gain. [Chan and Benjamin](https://arxiv.org/abs/2305.18534) argue that the choice of tree should not visibly change accuracy, at least in the gradient below threshold.

```sh
uv run python experiments/joining_edges.py run experiments/configs/joining-*.toml
uv run python experiments/joining_edges.py wrapped       # failures with and without a wrapping cluster
uv run python experiments/joining_edges.py report        # every point, with intervals
```

## Reproduce it

```sh
uv run qutric run experiments/configs/uf-2d.toml          # sample; resumes if interrupted
uv run qutric analyze experiments/results/uf-2d.csv       # fit, crossings and figure
uv run python experiments/compare_published.py            # against the published points
uv run python experiments/finite_size.py                  # how the fits depend on size and range
```

`run` refuses to mix configurations in one result file, so delete or move a result to sample it again. Each `.json` beside a result holds the configuration, seed, package versions, commit and start time of every run that contributed. `decode_seconds` is there to plan runs; [benchmarks/](../benchmarks) has the timings to quote.
