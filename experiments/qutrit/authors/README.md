# QUTRIC against other authors' own code

This folder runs decoders that other people wrote, in their own code, on the same errors as QUTRIC's qutrit union-find. It covers one sector of the qutrit toric code, with p as [qutrit-conventions.md](../../../docs/qutrit-conventions.md) defines it.

**QUTRIC's union-find fails less often and runs faster than the other authors' union-find, clustering and fusion decoders. It fails more often than BP+OSD.** The one tie on failures is with qLDPC at L = 3 and p = 1% with noisy measurement. The BP+OSD decoder of qutrit-depth5-qldpc, also in Rust, fails 1.4 to 23 times less often wherever the 95% interval settles it, and takes 78 to 1,540 times as long.

| Decoder | Language | Failures (%), L = 9, p = 5% | µs per shot | Failures (%), L = 13, p = 11% | µs per shot |
| --- | --- | --- | --- | --- | --- |
| QUTRIC union-find | Rust | 0.43 [0.34, 0.53] | 1.2 | 20.0 [19.5, 20.6] | 6.8 |
| BP+OSD, qutrit-depth5-qldpc | Rust | **0.06 [0.03, 0.11]** | 276 | **6.6 [6.3, 6.9]** | 3,461 |
| Union-find, qLDPC | Python | 2.5 [2.1, 2.9] | 431 | 57.4 [56.0, 58.8] | 2,267 |
| Clustering, Bridgeman et al. | Python | 4.1 [3.9, 4.4] | 325 | 43.2 [42.6, 43.9] | 1,896 |
| Renormalization, QTop | Python 2 | 2.7 [2.3, 3.2] | 3,474 | 43.8 [42.4, 45.2] | 128,938 |
| Greedy fusion, ttc-simulator | TypeScript | 3.1 [2.9, 3.4] | 76 | 43.9 [43.2, 44.6] | 698 |
| For reference: QUTRIC in Python | Python | the same as in Rust | 199 | the same as in Rust | 751 |
| For reference: clustering, our code | Rust | 0.52 [0.43, 0.63] | 1.6 | 21.2 [20.7, 21.8] | 9.9 |

These rows are for perfect measurement. Brackets are 95% intervals, from 20,000 shots, or 5,000 for qLDPC and QTop. [results/summary.md](results/summary.md) has every size and rate, with paired ratios. All 8,467,000 corrections reproduced their syndrome.

![Failure rate by distance](results/failures.png)

![Failure rate against decoding time](results/tradeoff.png)

## BP+OSD is more accurate, and QUTRIC is far faster

| Perfect measurement, p = 5%, 400,000 shots | QUTRIC failures | BP+OSD failures | BP+OSD over QUTRIC |
| --- | --- | --- | --- |
| L = 5 | 11,394 | 5,842 | 0.51 [0.50, 0.52] |
| L = 9 | 1,870 | 408 | 0.22 [0.20, 0.24] |
| L = 13 | 301 | 32 | 0.11 [0.08, 0.15] |

- **BP+OSD fails about as often as an exact minimum-weight decoder** at L = 5 and 9, where we could run one. So most of what QUTRIC loses there is the usual price of union-find.
- **The gap is wider with noisy measurement.** At L = 11 and p = 3%, BP+OSD failed 9 times in 4,000 shots and QUTRIC 208 times.
- **The time gap grows with size.** At p = 5%, BP+OSD takes 78 times as long at L = 5 and 1,080 times at L = 25. Both are compiled Rust, so this is mostly a gap between methods, though neither program is proven to be the fastest of its kind.
- BP+OSD is told p, and QUTRIC does not use it. Its order-2 search barely matters: order 0 fails at most 1.3 times as often and takes up to 18% less time. At L = 25 the search still finds lighter corrections, but both orders failed equally often.
- We went no further than L = 25 with perfect measurement and L = 11 with noise, so this says nothing about BP+OSD on larger lattices.

## The other decoders fail more often, and more so on larger lattices

- **At L = 5 some are close.** qLDPC's union-find fails 1.04 to 1.24 times as often as ours there. Our own clustering code fails slightly less often than union-find at L = 5, by 2% to 4% from p = 7% up. Union-find leads it from L = 13.
- **At p = 7% QUTRIC improves with size and qLDPC's union-find gets worse**, from 8.9% at L = 5 to 13.1% at L = 13. With noise it gets worse at p = 2% too. It grows neutral clusters along with charged ones, which is a likely reason we did not test.
- Bridgeman et al., QTop and ttc-simulator fail 1.2 to 3 times as often as QUTRIC at L = 5, and 3.7 to 3.8 times at L = 25 and p = 11%, where we ran the first and the last.
- Clustering in our code fails far less often than in the other authors' code. The clustering baseline in our [benchmarks](../../../benchmarks/README.md) is therefore no weak stand-in.

## Much of the speed lead over Python is the language

QUTRIC in Rust is 278 to 449 times as fast as qLDPC's union-find. **Our readable Python version, which returns the same corrections, is only 1.0 to 3.0 times as fast as it.** The same version takes 0.3 to 1.2 times as long as Bridgeman et al.'s decoder, and theirs is the faster of the two only with noisy measurement at p = 1%. ttc-simulator is quicker than our Python up to L = 13, and slower at L = 25.

## What each decoder is

| Decoder | Pinned version | Language | License | What we changed or added |
| --- | --- | --- | --- | --- |
| [qutrit-depth5-qldpc](https://github.com/Andyi955/qutrit-depth5-qldpc), belief propagation with ordered statistics (BP+OSD) | `a9468a4` | Rust | MIT | Nothing. We compile its one file with the options of its release profile. It is told the true p |
| [qLDPC](https://github.com/qLDPCOrg/qLDPC) `GUFDecoder`, generalized union-find | 0.5.1 | Python | Apache-2.0 | Nothing |
| [qLDPC](https://github.com/qLDPCOrg/qLDPC) `ILPDecoder`, exact minimum weight | 0.5.1 | Python, HiGHS | Apache-2.0 | Nothing |
| [qudit-single-shot](https://github.com/MikeVasmer/qudit-single-shot), clustering by Bridgeman, Kubica and Vasmer | `a25b5d4` | Python | MIT | Nothing. We allow 2L growth steps, as their input script does |
| [QTop](https://github.com/jacobmarks/QTop), hard-decision renormalization | `495e1a2` | Python 2 | GPL-3.0 | Its decoder is unchanged. QTop only has planar codes, so our adapter describes a torus as a QTop code object |
| [ttc-simulator](https://github.com/opsforgeconsulting/ttc-simulator), greedy fusion | `7f283c0` | TypeScript | PolyForm Noncommercial 1.0.0 | Nothing. Research use only |
| [QuditLDPCCodes](https://github.com/txhaug/QuditLDPCCodes), exact minimum weight, by Spencer et al. | `a1e8073` | Python, CBC | MIT | We load its decoder class alone, because importing the file runs an example |

No third-party code is in this repository. [`fetch.py`](fetch.py) downloads it at these versions. Each downloaded decoder runs in its own process without network access or our environment variables. qLDPC comes from PyPI and runs in ours.

**Bridgeman, Kubica and Vasmer's decoder works on the 2D toric code as released.** It accepts any check matrix whose columns have one or two nonzero entries, and every edge of a toric code touches two checks. The same holds with repeated measurement. Its authors tested it on 3D subsystem codes only, so these numbers say nothing about its performance there.

## What cannot be compared fairly

| Code | Why |
| --- | --- |
| [quditstim](https://github.com/JVCSampaio/quditstim) (C++, MIT) | Its decoder is a lookup table inside a circuit simulator, and it takes no outside syndromes. Larger codes fall back to a search that may leave a syndrome |
| [qudis](https://github.com/stfc/qudis) (Python) | BP+OSD over GF(q), written to find code distances. It states no license, so we did not run it. qutrit-depth5-qldpc covers the method |
| [TOPO-QC](https://github.com/steamdou/TOPO-QC) (Python) | Decodes D₄ topological order, needs the commercial Gurobi solver, and states no license |
| [hexagonal-qutrit-qec](https://github.com/mred11/hexagonal-qutrit-qec) (Python, MIT) | Matches the positions of charges on a hexagonal code and ignores their values, which [does not work for qutrits](../../../docs/qutrit-research.md#pymatching-cannot-decode-qutrits-directly-but-it-can-be-a-part) |
| [gd-css-decoder](https://github.com/kasaikenta/gd-css-decoder) (C++) | Its field tables cover powers of two only |

We found no public code from the authors of the published qutrit thresholds: Anwar et al., Duclos-Cianci and Poulin, Hutter et al., or Watson et al. The search on 25 December 2026 covered the web and GitHub, so unindexed code could exist.

## How the comparison works

- **Same errors.** Every decoder at a given L and p sees the same errors, drawn by [`sample_errors`](../../../python/qutric/qutrit/experiments.py). The digest in each result row proves it.
- **Full corrections.** Decoders get the syndrome, never the error. We check that every correction reproduces it, then judge the logical outcome ourselves.
- **Paired intervals.** The ratio of two failure rates uses the shots on which only one of the two decoders failed.
- **Decoding time alone.** One core, no start-up, no graph building, no file passing, median of five repeats.
- **Adapters are checked.** [`check.py`](check.py) confirms that each decoder corrects every single error, that ttc-simulator fails as often on our samples as its authors report, and that three integer programs find corrections of equal weight.

## Run it

```sh
uv run experiments/qutrit/authors/fetch.py          # Linux x86-64, with cargo and Node.js 24
with="--with qldpc==0.5.1 --with cvxpy==1.9.3"
uv run $with experiments/qutrit/authors/check.py    # about 5 minutes
uv run $with experiments/qutrit/authors/timing.py   # about 7 minutes, on an idle machine
uv run $with experiments/qutrit/authors/run.py      # about two hours on four cores
uv run experiments/qutrit/authors/report.py         # writes results/summary.md and the figures
```
