# Qutrit experiments

Threshold and failure-rate experiments for the qutrit toric code. The qubit experiments are in [the folder above](../README.md). Results are being sampled, and this page will hold them.

```sh
uv run qutric run experiments/qutrit/configs/<name>.toml --output-dir experiments/qutrit/results
uv run qutric analyze experiments/qutrit/results/<name>.csv --figures-dir experiments/qutrit/figures
```
