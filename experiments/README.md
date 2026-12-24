# Threshold experiments

**The published union-find thresholds do not reproduce exactly: every one of ours is higher.** Weighted growth crosses at 10.00% with perfect measurement, against a published 9.9%, and at 2.65% with repeated noisy measurement, against 2.6%. Uniform growth misses by more. The same pipeline does recover the published matching thresholds, which are the control. Growing the smallest cluster first beats uniform growth in every setting, as the paper reports.

| Decoder and noise | Threshold | Full range | Published |
| --- | --- | --- | --- |
| Weighted growth, perfect measurement | 10.00% | 9.96% to 10.02% | 9.9% |
| Uniform growth, perfect measurement | 9.73% | 9.70% to 9.77% | 9.2% |
| Matching, perfect measurement | 10.31% | 10.24% to 10.35% | 10.3% |
| Weighted growth, L noisy rounds, periodic time | 2.65% | 2.64% to 2.66% | 2.6% |
| Weighted growth, L noisy rounds, perfect final round | 2.68% | 2.61% to 2.71% | not stated |
| Uniform growth, L noisy rounds, periodic time | 2.51% | 2.51% to 2.52% | 2.4% |
| Uniform growth, L noisy rounds, perfect final round | 2.53% | 2.48% to 2.55% | not stated |
| Matching, L noisy rounds, perfect final round | 2.95% | 2.87% to 2.99% | 2.9% |

The published values are from Table 1 and Section 5 of [arXiv:1709.06218](https://arxiv.org/abs/1709.06218). "Full range" covers the 95% bootstrap interval of every analysis variant described below, so it includes the choice of fit as well as sampling error.

Read the repeated-measurement ranges with care. The scaling form fits the weighted runs poorly (χ²/dof 49/30 with periodic time, 61/30 with a perfect final round), and their crossings are still falling at L = 18: from 2.68% to 2.65% with periodic time. Larger lattices could move the estimate below its range.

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

These gaps are far outside sampling error. **We do not know their cause.** With a perfect final round the weighted ratio drops to 0.63 at L = 18, so periodic time is the closer match to the paper.

One candidate for the weighted gap is the meaning of "boundary size", which the paper does not define. Ours counts vertices. A separate simulation in [docs/research.md](../docs/research.md) finds that counting edges fits the figure better, though not exactly, and we have not run these experiments that way. It cannot explain the uniform gap, because uniform growth ignores boundary size.

## What was simulated

- Independent Z errors at rate p, decoded on the star sector alone. These are not depolarizing thresholds.
- L noisy rounds whose outcomes flip at rate q = p. The paper does not say how its runs end, so there are two versions. In `uf-3d-periodic` the last round connects to the first, which no experiment can do but which fits the published points better. In `uf-3d` and `mwpm-3d` a perfect round follows, and qubits suffer errors before that round too.
- A shot fails when the residual flips either logical qubit. The results also count each one alone.
- Weighted growth grows the odd cluster with the fewest boundary vertices. Among equals the least recently grown goes first, then the lowest vertex ID. This tie rule is ours and [changes accuracy a lot](../docs/reference-decoder.md#ties-decide-whether-weighted-growth-helps).
- Every decoder in a file decodes the same errors, and `errors_sha256` identifies them. An error depends only on the seed, noise model, L, p and chunk index.

`check-2d` and `check-3d` run the Python reference and Fusion Blossom on the first shots of the main runs. The reference and Rust decoders failed on the same shots. The two matchers can break ties between equal-weight corrections differently, so their failure counts differ slightly. No correction in any file left a syndrome behind.

## How a threshold is estimated

The fit is P = a₀ + a₁x + a₂x² + bL^(-ω) with x = (p - p_th)L^(1/ν), by binomial maximum likelihood. The interval is a parametric bootstrap with 1,000 resamples. The full range also covers ω = 1 and 3 instead of 2, and a cubic polynomial.

The L^(-ω) term matters. Without it, the matching run gave 10.375% [10.363%, 10.388%] with χ²/dof = 65/31, a precise and wrong answer, because small lattices cross higher. We chose the form on matching data, where the answer is known, before running union-find. [finite_size.py](finite_size.py) repeats the matching fit over L = 6 to 50 and gives 10.28% to 10.36% for any ω from 0.5 to 4.

## Accuracy against matching

Matching fails less often at every point, and its lead grows with L below threshold. These rows are the lowest error rates sampled:

| Noise | L | Weighted | Uniform | Matching | Weighted / matching |
| --- | --- | --- | --- | --- | --- |
| Perfect measurement, p = 9.2% | 10 | 20.88% | 22.28% | 18.96% | 1.10 |
| Perfect measurement, p = 9.2% | 34 | 13.36% | 16.76% | 9.37% | 1.42 |
| Perfect final round, p = 2.4% | 6 | 7.33% | 8.39% | 5.57% | 1.31 |
| Perfect final round, p = 2.4% | 18 | 1.97% | 3.92% | 0.51% | 3.89 |

All three decoders saw the same errors: 100,000 shots per point with perfect measurement and 200,000 with a perfect final round.

## Reproduce it

```sh
uv run qutric run experiments/configs/uf-2d.toml          # sample; resumes if interrupted
uv run qutric analyze experiments/results/uf-2d.csv       # fit, crossings and figure
uv run python experiments/compare_published.py            # against the published points
uv run python experiments/finite_size.py                  # the matching fit over L = 6 to 50
```

`run` refuses to mix configurations in one result file, so delete or move a result to sample it again. Each `.json` beside a result holds the configuration, seed, package versions, commit and start time of every run that contributed. `decode_seconds` is there to plan runs; [benchmarks/](../benchmarks) has the timings to quote.
