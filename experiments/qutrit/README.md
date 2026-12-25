# Qutrit experiments

**QUTRIC's weighted union-find has a threshold of 12.12% for the qutrit toric code with perfect measurement, 0.8 to 1.0 points above our clustering baselines and 0.26 above the published clustering threshold.** With noisy measurement it is at most about 3.2%, and still falling with lattice size. Some runs are not finished, so this page holds only the ones that are. The qubit experiments are in [the folder above](../README.md); do not compare the two.

| Decoder and noise | Threshold | Full range | Last pair of sizes crosses at |
| --- | --- | --- | --- |
| Weighted union-find, perfect measurement | 12.12% | 12.10% to 12.13% | 12.14%, L = 48 and 64 |
| Uniform union-find, perfect measurement | 11.77% | 11.71% to 11.80% | 11.78%, L = 48 and 64 |
| Clustering, perfect measurement | 11.12% | 11.09% to 11.17% | 11.10%, L = 64 and 128 |
| Weighted union-find, noisy measurement | 3.18%, not settled | 3.13% to 3.22% | 3.18%, L = 20 and 24 |
| Uniform union-find, noisy measurement | 3.03%, not settled | 2.99% to 3.06% | 3.03%, L = 20 and 24 |

p is the total chance of an error on an edge, half for each power, in the Z-error sector alone. Noisy runs have measurement errors with the same p, L noisy rounds and one perfect round. "Full range" covers the 95% bootstrap interval of every variant of the fit, as in the qubit experiments. No decoder left a syndrome in any run.

**Treat the noisy rows as upper estimates.** The weighted crossings fall from 3.32% at L = 8 and 12 to 3.18% at L = 20 and 24, and the fit is poor (χ²/dof 958/69), so its range is too narrow. `threshold-3d-large` goes on to L = 40.

The perfect-measurement fits are not good either (χ²/dof 140/64 weighted, 151/64 uniform), but the weighted crossings stay between 12.11% and 12.14%. The uniform ones still fall, from 11.99% to 11.78%.

![Failure rates with perfect measurement](figures/threshold-2d.png)

![Failure rates with noisy measurement](figures/threshold-3d.png)

## Our clustering reproduces its paper for d = 2 and 5, and not for qutrits

Both clustering decoders are our code, from [arXiv:1311.4895](https://arxiv.org/abs/1311.4895) for perfect and [arXiv:1411.3028](https://arxiv.org/abs/1411.3028) for noisy measurement. The first paper does not say exactly how the charges of a cluster cancel, which matters once a cluster is half as wide as the torus. We ran two rules:

| Dimension, perfect measurement | Along links, our default | To the nearest charge, the paper's rule | Published |
| --- | --- | --- | --- |
| 2 | 8.44%, 8.41% to 8.46% | 8.43%, 8.32% to 8.47% | 8.4%, stated |
| 3 | 11.12%, 11.09% to 11.17% | 11.29%, 11.12% to 11.36% | 11.86% ± 0.15%, read from a plot |
| 5 | 13.07%, 13.04% to 13.11% | 13.59%, 13.56% to 13.62% | 13.66% ± 0.09%, read from a plot |

**The paper moved each charge to the nearest one.** Its qubit figure gives success rates, and that rule reproduces them at L = 16 to 128 (χ² = 28 on 20 points). Our default does not (χ² = 481), and at L = 16 it succeeds 2 to 3 points more often. `compare_clustering.py` makes this comparison. The rule also explains the published value for d = 5.

**For qutrits the published 11.86% stays unexplained on large lattices.** With the paper's rule, L = 16 and 32 cross at 11.99%, 32 and 64 at 11.62%, and 64 and 128 at 11.19%. The published value lies between the first two, so lattices up to L = 64 could give it. Above it, L = 128 already fails more often than L = 64. The paper does not list its qutrit sizes, so we cannot confirm that this is the reason.

We looked for a bug and found none. A second program that shares no code with the baseline gave the same failure rates. QTop's clustering decoder, in its author's code, gave the same outcomes at low error rates wherever the rule cannot matter. Neither the literal reading of the paper's noise formula nor a mix-up with d = 4 explains the value.

**What this means for union-find:** its lead in threshold is 1.0 point over our default rule, 0.8 over the paper's rule on the same sizes, and 0.26 over the published value. The default rule fails less often than the paper's on small lattices, so comparing with it does not flatter union-find.

## Union-find is not the most accurate qutrit decoder

[Other authors' own decoders](authors/README.md) ran on the same errors. A BP+OSD decoder in Rust fails 1.2 to 23 times less often than weighted union-find and takes 98 to 1,410 times as long. The other authors' union-find, clustering and fusion decoders are slower than union-find, and from L = 5 up they fail more often. With perfect measurement at L = 3 and 4, qLDPC's union-find fails 3% to 21% less often than ours at p = 1% to 13%. It returns the lightest of several corrections, and ours computes only one. From L = 5, and with noisy measurement from L = 3, ours fails less often.

Our clustering baseline fails far less often than the clustering in the other authors' code, so it is a strong decoder to compare with. With perfect measurement it even fails 2% to 4% less often than union-find at L = 5 from p = 7% up. Union-find leads from L = 13.

## Reproduce

```sh
uv run qutric run experiments/qutrit/configs/<name>.toml --output-dir experiments/qutrit/results
uv run qutric analyze experiments/qutrit/results/<name>.csv --figures-dir experiments/qutrit/figures
```

Each result has a JSON file with its configuration, seed, versions and commit.
