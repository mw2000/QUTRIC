# Qutrit experiments

**QUTRIC's weighted union-find has a threshold of 12.12% for the qutrit toric code with perfect measurement, one point above our clustering baseline.** With noisy measurement it is at most about 3.2%, and still falling with lattice size. Some runs are not finished, so this page holds only the ones that are. The qubit experiments are in [the folder above](../README.md); do not compare the two.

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

## Our clustering baseline matches its paper for qubits, and falls short for qutrits

Both clustering decoders are our code, from [arXiv:1311.4895](https://arxiv.org/abs/1311.4895) for perfect and [arXiv:1411.3028](https://arxiv.org/abs/1411.3028) for noisy measurement.

| Dimension, perfect measurement | Along links | To the nearest charge | Published |
| --- | --- | --- | --- |
| 2 | 8.44%, 8.41% to 8.46% | 8.43%, 8.32% to 8.47% | 8.4%, stated |
| 3 | 11.12%, 11.09% to 11.17% | 11.29%, 11.12% to 11.36% | 11.86%, read from a plot |

The paper does not say how the charges of a cluster cancel, which matters once a cluster is half as wide as the torus. We ran two ways. Neither reaches the published qutrit value on large lattices. The second crosses at 11.99% for L = 16 and 32, 11.62% for 32 and 64, and 11.19% for 64 and 128, so a fit to small lattices could give the published number. That is a guess: the paper does not list its qutrit sizes.

**So the one-point lead is over our implementation.** Against the published 11.86%, the lead of weighted union-find is 0.26 points, and uniform union-find is slightly behind.

Other authors' own decoders are compared in [authors](authors).

## Reproduce

```sh
uv run qutric run experiments/qutrit/configs/<name>.toml --output-dir experiments/qutrit/results
uv run qutric analyze experiments/qutrit/results/<name>.csv --figures-dir experiments/qutrit/figures
```

Each result has a JSON file with its configuration, seed, versions and commit.
