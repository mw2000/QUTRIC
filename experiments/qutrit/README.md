# Qutrit experiments

**QUTRIC's weighted union-find has a threshold of 12.12% for the qutrit toric code with perfect measurement, and 3.21% with noisy measurement.** Our clustering baseline reaches about 11.2% and 2.8%. Three decoders fail less often than union-find and are slower: BP+OSD, exact minimum weight, and matching-based clustering, which took 5 to 835 times as long in [our timings](../../benchmarks/README.md#qutrit-decoders). The qubit experiments are in [the folder above](../README.md); do not compare the two.

| Decoder and noise | Threshold | Range | Last pair of sizes crosses at |
| --- | --- | --- | --- |
| Weighted union-find, perfect measurement | 12.12% | 12.10% to 12.13% | 12.14%, L = 48 and 64 |
| Uniform union-find, perfect measurement | 11.77% | 11.71% to 11.80% | 11.78%, L = 48 and 64 |
| Matching-based clustering, perfect measurement | 12.46% | 12.22% to 12.61% | 12.49%, L = 20 and 30 |
| Clustering, perfect measurement | 11.12% | 11.09% to 11.17% | 11.19%, L = 128 and 256 |
| Weighted union-find, noisy measurement | 3.21% | 3.13% to 3.23% | 3.21%, L = 32 and 40 |
| Uniform union-find, noisy measurement | 3.00%, upper estimate | 2.96% to 3.02% | 3.00%, L = 32 and 40 |
| Clustering, noisy measurement | 2.81% | 2.63% to 2.86% | not resolved |

p is the total chance of an error on an edge, half for each power, in the Z-error sector alone. Noisy runs have measurement errors with the same p, L noisy rounds and one perfect round. The range covers the 95% bootstrap interval of every variant of the fit, as in the qubit experiments. It is sampling error and the choice of fit, and not a guarantee for larger lattices. In 89,345,000 corrections, none left a syndrome.

**With noisy measurement the weighted crossings have stopped falling.** They go 3.32%, 3.26%, 3.23% up to L = 20, then 3.21% for L = 24 and 32 and again for L = 32 and 40. The scaling form fits the whole range of p badly, so the two noisy union-find rows come from [`crossings.py`](crossings.py), which keeps p within 0.1% to 0.2% of the crossing and L from 12, 16 or 20 up. The table gives a middle value and the full range of those nine fits. The narrowest ones fit well (χ²/dof 19/21 for weighted growth). The uniform crossings still fall, from 3.02% to 3.00%, so that row is an upper estimate.

The fits with perfect measurement are not good either (χ²/dof 140/64 weighted, 151/64 uniform), but the weighted crossings stay between 12.11% and 12.14%. The uniform ones still fall, from 11.99% to 11.78%.

![Failure rates with perfect measurement](figures/threshold-2d.png)

![Failure rates with noisy measurement, L = 24 to 40](figures/threshold-3d-large.png)

The value printed on the noisy figure is the poor fit over the whole range. Use the table.

## Below threshold, union-find pulls ahead of clustering as the code grows

| Failures (%), 500,000 or 200,000 shots | L = 4 | L = 8 | L = 12 | L = 16 | L = 24 |
| --- | --- | --- | --- | --- | --- |
| Weighted union-find, perfect, p = 5% | 5.57 | 0.77 | 0.11 | 0.018 | 0.001 |
| Clustering, perfect, p = 5% | 5.42 | 0.80 | 0.21 | 0.076 | 0.012 |
| Weighted union-find, noisy, p = 2% | 4.96 | 0.55 | 0.082 | not run | not run |
| Clustering, noisy, p = 2% | 4.95 | 0.76 | 0.28 | not run | not run |

The L = 24 entry for union-find is only 5 failures, against 61 for clustering. [low-2d](results/low-2d.csv) and [low-3d](results/low-3d.csv) have the other rates and uniform growth, which is close to weighted growth at these rates.

## Union-find is not the most accurate qutrit decoder

**Matching-based clustering fails less often than union-find, by 9% to 25% with perfect measurement and 19% to 32% with noisy.** That holds at all 60 points of [matching-2d](results/matching-2d.csv) (L = 10 to 30) and [matching-3d](results/matching-3d.csv) (L = 6 to 12), which lie near the thresholds. It is told p, and union-find is not. Its lead in threshold is not settled: on the same sizes the ranges overlap, 12.22% to 12.61% against 12.05% to 12.34%.

![Matching-based clustering against union-find](figures/matching-2d.png)

On small lattices we could also run exact minimum weight. This table gives each decoder's failures divided by those of weighted union-find on the same errors, over the rates we ran:

| Failures against weighted union-find | L = 3 | L = 5 | L = 7 | L = 3, noisy | L = 5, noisy |
| --- | --- | --- | --- | --- | --- |
| Minimum weight | 0.69 to 0.85 | 0.60 to 0.78 | 0.31 to 0.68 | 0.47 to 0.65 | 0.26 to 0.38 |
| Matching-based clustering | 0.77 to 0.90 | 0.86 to 0.93 | 0.88 to 1.12 | 0.60 to 0.77 | 0.76 to 0.81 |
| Clustering | 0.99 to 1.05 | 0.95 to 1.01 | 0.96 to 1.14 | 0.95 to 1.00 | 0.99 to 1.05 |
| Union-find, qLDPC | 0.87 to 0.94 | 1.06 to 1.24 | 1.27 to 2.47 | 1.20 to 1.22 | 2.02 to 3.86 |

The rates are p = 5% to 14% with perfect measurement (5,000 shots) and 2% to 4% with noisy (3,000 shots). The clustering ratios are too close to 1 to tell from chance here. With 20,000 shots per rate, clustering fails 2% to 4% less often than union-find at L = 5 with perfect measurement from p = 7% up, and union-find leads from L = 13.

[Other authors' own decoders](authors/README.md) ran on the same errors. A BP+OSD decoder in Rust fails 1.2 to 23 times less often than weighted union-find and takes 98 to 1,410 times as long. The other authors' union-find, clustering and fusion decoders are slower than union-find, and from L = 5 up they fail more often. With perfect measurement at L = 3 and 4, qLDPC's union-find fails 3% to 21% less often than ours at p = 1% to 13%. It returns the lightest of several corrections, and ours computes only one. From L = 5, and with noisy measurement from L = 3, ours fails less often.

Our clustering baseline fails far less often than the clustering in the other authors' code, so it is a strong decoder to compare with.

## Who wrote each decoder

| Decoder | Code |
| --- | --- |
| Union-find | QUTRIC, Rust |
| Clustering, both rules | Ours, Rust, from [arXiv:1311.4895](https://arxiv.org/abs/1311.4895) for perfect and [arXiv:1411.3028](https://arxiv.org/abs/1411.3028) for noisy measurement |
| Matching-based clustering | Ours, Rust, from [arXiv:1410.4478](https://arxiv.org/abs/1410.4478), not optimized |
| Minimum weight | Our integer program, solved by HiGHS |
| Union-find, qLDPC | Its authors', Python |

PyMatching alone cannot decode qutrits, because their charges do not always cancel in pairs. [docs/qutrit-research.md](../../docs/qutrit-research.md) explains why.

## Our baselines reproduce their papers, except clustering for qutrits

| Baseline | Our threshold | Published |
| --- | --- | --- |
| Matching-based clustering, perfect | 12.46%, 12.22% to 12.61% | 12.3% |
| Matching-based clustering, noisy | no estimate; L = 8 and 10 cross at 3.37%, 3.26% to 3.47% | 3.2%, L = 8 to 32 |
| Clustering, d = 2, noisy | 2.14%, 2.06% to 2.18% | 2.15%, planar code |
| Clustering, d = 3, noisy | 2.81%, 2.63% to 2.86% | 2.76%, read from a plot, planar code |

The noisy matching check is weak. We stopped at L = 12 because the decoder is slow, and small lattices cross too high. The noisy clustering paper uses a planar code whose last layer is open, so those two rows need not agree exactly.

For clustering with perfect measurement, the first paper does not say exactly how the charges of a cluster cancel, which matters once a cluster is half as wide as the torus. We ran two rules:

| Dimension, perfect measurement | Along links, our default | To the nearest charge, the paper's rule | Published |
| --- | --- | --- | --- |
| 2 | 8.44%, 8.41% to 8.46% | 8.43%, 8.32% to 8.47% | 8.4%, stated |
| 3 | 11.12%, 11.09% to 11.17% | 11.29%, 11.12% to 11.36% | 11.86% ± 0.15%, read from a plot |
| 5 | 13.07%, 13.04% to 13.11% | 13.59%, 13.56% to 13.62% | 13.66% ± 0.09%, read from a plot |

**The paper moved each charge to the nearest one.** Its qubit figure gives success rates, and that rule reproduces them at L = 16 to 128 (χ² = 28 on 20 points). Our default does not (χ² = 481), and at L = 16 it succeeds 2 to 3 points more often. `compare_clustering.py` makes this comparison. The rule also explains the published value for d = 5.

**For qutrits the published 11.86% stays unexplained.** With the paper's rule, L = 16 and 32 cross at 11.99%, 32 and 64 at 11.62%, 64 and 128 at 11.19%, and 128 and 256 at 11.20%. So the crossing stops falling near 11.2%, where our default rule crosses too (11.19%). The published value lies between the first two, so lattices up to L = 64 could give it. The paper does not list its qutrit sizes, so we cannot confirm that this is the reason.

We looked for a bug and found none. A second program that shares no code with the baseline gave the same failure rates. QTop's clustering decoder, in its author's code, gave the same outcomes at low error rates wherever the rule cannot matter. Neither the literal reading of the paper's noise formula nor a mix-up with d = 4 explains the value.

**What this means for union-find:** its lead in threshold is about 0.9 points over both of our rules on the largest lattices, and 0.26 over the published value. The default rule fails less often than the paper's on small lattices, so comparing with it does not flatter union-find.

## Reproduce

```sh
uv run qutric run experiments/qutrit/configs/<name>.toml --output-dir experiments/qutrit/results
uv run qutric analyze experiments/qutrit/results/<name>.csv --figures-dir experiments/qutrit/figures
uv run python experiments/qutrit/crossings.py
```

Each result has a JSON file with its configuration, seed, versions and commit.
