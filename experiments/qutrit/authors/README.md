# QUTRIC against other authors' own code

This folder runs decoders that other people wrote, in their own code, on the same errors as QUTRIC's qutrit union-find. It covers one sector of the qutrit toric code, with p as [qutrit-conventions.md](../../../docs/qutrit-conventions.md) defines it.

**From L = 5 up, QUTRIC's union-find fails less often and runs faster than the other authors' union-find, clustering and fusion decoders. It fails more often than BP+OSD at every size.** The BP+OSD decoder of qutrit-depth5-qldpc, also in Rust, fails 1.2 to 23 times less often wherever the 95% interval settles it, and takes 98 to 1,410 times as long.

**With perfect measurement at L = 3 and 4, qLDPC's union-find fails less often than ours**, by 3% to 21%. [The reason](#at-l--3-and-4-qldpcs-union-find-beats-ours) is that it compares several corrections and we compute only one. With noisy measurement ours leads at every size we ran, from L = 3.

| Decoder | Language | Failures (%), L = 9, p = 5% | µs per shot | Failures (%), L = 13, p = 11% | µs per shot |
| --- | --- | --- | --- | --- | --- |
| QUTRIC union-find | Rust | 0.43 [0.34, 0.53] | 1.2 | 20.0 [19.5, 20.6] | 7.6 |
| BP+OSD, qutrit-depth5-qldpc | Rust | **0.06 [0.03, 0.11]** | 274 | **6.6 [6.3, 6.9]** | 3,372 |
| Union-find, qLDPC | Python | 2.5 [2.1, 2.9] | 417 | 57.4 [56.0, 58.8] | 2,122 |
| Clustering, Bridgeman et al. | Python | 4.1 [3.9, 4.4] | 333 | 43.2 [42.6, 43.9] | 1,728 |
| Renormalization, QTop | Python 2 | 2.7 [2.3, 3.2] | 3,314 | 43.8 [42.4, 45.2] | 133,778 |
| Greedy fusion, ttc-simulator | TypeScript | 3.1 [2.9, 3.4] | 69 | 43.9 [43.2, 44.6] | 766 |
| For reference: QUTRIC in Python | Python | the same as in Rust | 196 | the same as in Rust | 655 |
| For reference: clustering, our code | Rust | 0.52 [0.43, 0.63] | 1.5 | 21.2 [20.7, 21.8] | 8.6 |

These rows are for perfect measurement. Brackets are 95% intervals, from 20,000 shots, or 5,000 for qLDPC and QTop. [results/summary.md](results/summary.md) has every size and rate, with paired ratios. All 47,667,000 corrections reproduced their syndrome.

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
- **The time gap grows with size.** At p = 5%, BP+OSD takes 98 times as long at L = 5 and 1,070 times at L = 25. Both are compiled Rust, so this is mostly a gap between methods, though neither program is proven to be the fastest of its kind.
- BP+OSD is told p, and QUTRIC does not use it. Its order-2 search barely matters: order 0 fails at most 1.3 times as often and takes up to 13% less time. At L = 25 the search still finds lighter corrections, but both orders failed equally often.
- We went no further than L = 25 with perfect measurement and L = 11 with noise, so this says nothing about BP+OSD on larger lattices.

## From L = 5 the other decoders fail more often, and more so on larger lattices

- **At L = 5 some are close.** With perfect measurement, qLDPC's union-find fails 1.06 to 1.20 times as often as ours there. Our own clustering code fails slightly less often than union-find at L = 5, by 2% to 4% from p = 7% up. Union-find leads it from L = 13.
- **At p = 7% QUTRIC improves with size and qLDPC's union-find gets worse**, from 8.9% at L = 5 to 13.1% at L = 13. With noise it gets worse at p = 2% too. It grows neutral clusters along with charged ones, which is a likely reason we did not test.
- Bridgeman et al., QTop and ttc-simulator fail 1.2 to 3 times as often as QUTRIC at L = 5, and 3.7 to 3.8 times at L = 25 and p = 11%, where we ran the first and the last.
- Clustering in our code fails far less often than in the other authors' code. The clustering baseline in our [benchmarks](../../../benchmarks/README.md) is therefore no weak stand-in.

## At L = 3 and 4, qLDPC's union-find beats ours

This holds with perfect measurement, at every rate we ran from p = 1% to 13%. The table gives qLDPC's failure rate divided by ours, from 200,000 shots, or 2,000,000 at p = 1%:

| p | L = 3 | L = 4 | L = 5 | L = 6 | L = 7 |
| --- | --- | --- | --- | --- | --- |
| 1% | **0.79 [0.77, 0.80]** | **0.80 [0.77, 0.84]** | 1.12 [1.02, 1.23] | 1.21 [1.01, 1.45] | 3.57 [2.30, 5.56] |
| 5% | **0.87 [0.86, 0.88]** | **0.90 [0.89, 0.92]** | 1.20 [1.17, 1.22] | 1.61 [1.56, 1.65] | 2.62 [2.52, 2.72] |
| 13% | **0.94 [0.94, 0.94]** | **0.97 [0.96, 0.97]** | 1.06 [1.06, 1.07] | 1.17 [1.17, 1.18] | 1.31 [1.30, 1.31] |

**qLDPC picks the lightest of several corrections, and we never compare any.** It solves a linear system inside the grown region, which gives it several solutions, and returns the one with the fewest errors. Ours peels one spanning tree, which allows a single correction. [`small_lattices.py`](small_lattices.py) makes qLDPC return its first solution instead, and its lead is gone:

| Perfect measurement, p = 5% | QUTRIC | qLDPC | qLDPC, first solution |
| --- | --- | --- | --- |
| L = 3, exact failure rate | 6.57% | **5.73%** | 7.55% |
| L = 3, two-error patterns that fail, of 612 | 108 | **84** | 132 |
| L = 4, failures in 100,000 shots | 5,570 | **4,962** | 6,603 |
| L = 5, failures in 100,000 shots | **2,908** | 3,482 | 5,439 |

The L = 3 rates are exact, from all 3¹⁸ errors, so chance plays no part. We did not test why the lead reverses from L = 5. A likely reason is that qLDPC also grows neutral clusters, which join up on larger lattices.

- **With noisy measurement ours fails less often from L = 3.** qLDPC fails 1.07 [1.04, 1.11] times as often at L = 3 and p = 1%, and 1.46 times at L = 4 and p = 3%, from 100,000 shots each.
- **Bridgeman et al.'s clustering is level with ours at L = 3** with perfect measurement, and fails 2% to 4% less often from p = 7% up. At L = 4 it fails 1.15 to 1.72 times as often.
- Our own clustering code fails 1% to 3% less often than union-find at L = 4 with perfect measurement.

## Much of the speed lead over Python is the language

QUTRIC in Rust is 267 to 639 times as fast as qLDPC's union-find. **Our readable Python version, which returns the same corrections, is only 1.2 to 3.2 times as fast as it.** The same version takes 0.3 to 1.8 times as long as Bridgeman et al.'s decoder, and theirs is the faster of the two only with noisy measurement at p = 1%. ttc-simulator is quicker than our Python up to L = 9, and slower at L = 25. At L = 13 the order depends on p.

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
uv run $with experiments/qutrit/authors/timing.py   # about 10 minutes, on an idle machine
uv run $with experiments/qutrit/authors/run.py      # up to two and a half hours on four cores
uv run $with experiments/qutrit/authors/small_lattices.py  # about 3 minutes
uv run experiments/qutrit/authors/report.py         # writes results/summary.md and the figures
```
