# Qutrit decoding research

**QUTRIC would not be the first union-find decoder for qutrits. We found no fast one, and no published threshold for one on the toric code.** This page says what exists, how union-find changes for qutrits, what to compare with, and how good any decoder can be.

Every error rate below is the total chance p of any error, as [qutrit-conventions.md](qutrit-conventions.md) defines it. Links to papers are in the [bibliography](../papers/README.md#qutrit-and-qudit-decoding). Figure and section numbers refer to the arXiv versions. Searches were last run on 25 December 2026.

## Union-find for qudits has been released, but not a fast one

| Prior work | What it does | What it leaves open |
| --- | --- | --- |
| [qLDPC](https://github.com/qLDPCOrg/qLDPC), `GUFDecoder`, added 9 February 2025 | Generalized union-find for a parity-check matrix over any finite field. Its tests decode a GF(3) surface code | Its docstring calls it "highly unoptimized". It grows every cluster at once, neutral ones included, and solves a linear system instead of peeling. We found no published qutrit threshold for it |
| Bridgeman, Kubica and Vasmer (2024), Section IV.B, with [code](https://github.com/MikeVasmer/qudit-single-shot) | Grows only charged clusters, attaches the smaller to the larger, stops when the charge is 0 modulo d, and moves charges along the cluster's tree | Simulated only on 3D subsystem codes. The paper says the decoder could be adapted to resemble union-find and then run in almost linear time, but the released code does not do this. It runs on the 2D toric code [without changes](../experiments/qutrit/authors/README.md) |
| Anwar et al. (2014), Section IV.A; Watson et al. (2015) | Hard-decision renormalization: join charges within a search distance, remove neutral clusters, then increase the distance | No guarantee up to half the code distance: Hutter et al. (2015, abstract) put the fewest errors that defeat earlier decoders of this kind at order L^(2/3) |
| Delfosse, Londe and Beverland (2021), Algorithm 1 | The generalized union-find that qLDPC implements | Written for qubits. It keeps growing valid clusters on purpose (Section 9) |

**What we can claim.** We found no union-find decoder for the qutrit toric code that combines half-edge growth of charged clusters only, peeling modulo 3 and near-linear time, and no threshold for one. Say "we found no published", not "the first": a search cannot prove absence. We searched the web and GitHub, and scanned the titles and abstracts of papers that Semantic Scholar lists as citing Delfosse and Nickerson (410), Delfosse et al. (85), Anwar et al. (87) and Duclos-Cianci and Poulin (30). The scan misses papers that mention qudits only in the body.

Bridgeman et al. also say that "the standard version of the union-find decoder is only applicable in our setting for the Z2 model". The parity rule is the part that fails. The next section replaces it.

## Union-find needs three changes for qutrits

"DN" is Delfosse and Nickerson, arXiv:1709.06218v3. Each sector is decoded alone on a directed graph.

| Step | Qubits (DN) | Qutrits |
| --- | --- | --- |
| Is a cluster finished? | Even number of defects (Lemma 1) | Charges sum to 0 modulo 3 |
| Growth | Half-edge on every boundary edge of an odd cluster (Algorithm 1) | The same, for every charged cluster. Direction does not matter |
| Merge | Add parities. Two odd clusters always finish | Add charges modulo 3. **Two charged clusters may stay charged**, as in 1 + 1 = 2, and must keep growing |
| Peel a leaf with charge s | Flip the edge if s = 1 | Put power s on the edge if the leaf is its tail, and -s if it is its head. Add s to the parent's charge and set the leaf to 0 |

**Neutral means correctable.** A correction inside a connected cluster exists exactly when its charges sum to 0 modulo 3. Each edge adds k to one end and -k to the other, so the sum never changes. Conversely, peeling any spanning tree moves all charge to the root, where the sum is 0. The correction is unique for a given tree, and different trees may give different corrections. Anwar et al., Section IV.A, use the same neutrality rule.

Three consequences for the code:

- Put a cluster back in the queue after a merge that leaves it charged. Qubit code that assumes a merge of two unfinished clusters finishes is wrong here.
- A charged cluster that absorbs a neutral one stays charged. A cluster that touches only trivial nodes keeps its charge.
- Growth order is still free. DN's weighted growth (Section 5) grows the cluster with the smallest boundary first. Whether it helps qutrits as much as qubits is not published, so measure it.

### The guarantee carries over: t erasures and s errors when t + 2s < L

Here s counts edges outside the erasure with a nonzero power, whether 1 or 2. DN prove this for qubits (Theorem 1). The extension below is ours, for decoders that grow one cluster at a time.

1. **A charged cluster always has an error leaving it.** Its charge is the net power that the error sends across its edge boundary. That is nonzero modulo 3, so at least one boundary edge carries an error and is not fully grown. DN use parity here.
2. **Each growth step covers a new half-edge of the error.** The s errors have 2s half-edges, so there are at most 2s steps.
3. **Clusters stay small.** A step widens a cluster by at most one edge, and merging adds widths. If u half-edges of the error stay uncovered, the widths total at most t + (2s - u).
4. **No loop fits around the torus.** The residual lies on the clusters plus the uncovered half-edges, whose total extent is at most t + 2s - u + u/2 ≤ t + 2s < L. A loop around the torus needs extent L, so the residual is a product of stabilizers.

The argument uses no property of peeling except that the correction lies in the clusters and matches the syndrome. It covers any growth order and any spanning forest. It also covers the space-time graph, where s counts data and measurement errors together. Growing many clusters in one round needs a separate argument, because two clusters can cover the same half-edge.

The bound is about worst cases. It does not make union-find as accurate as a minimum-weight decoder, which also has the bound but fails less often beyond it.

Erasure alone is still decoded optimally. An erased qutrit has power 0, 1 or 2 with equal chance, so all corrections in the erased region that match the syndrome are equally likely. Delfosse and Zémor prove the qubit version (arXiv:1703.01517, Theorem 1).

## Compare with these decoders

All thresholds are for one sector of the qutrit toric code with independent noise: power 1 and power 2 each with probability p/2. **Every paper here already uses our p, so no conversion is needed.**

### Perfect measurement

| Decoder | Threshold | Source | Usable code |
| --- | --- | --- | --- |
| Integer program, minimum weight | **15.346(5)%** | Jing et al. (2026), Section IV.C and Fig. 2(b) | qLDPC's `ILPDecoder` solves the same problem over GF(3) with a free solver. The authors' [repository](https://github.com/steamdou/TOPO-QC) holds D₄ simulations and states no license |
| Soft-decision renormalization with 2×2 cells | 13.0% | Duclos-Cianci and Poulin (2013), Fig. 4, L = 32, 64, 128 | None found |
| Matching inside hard-decision renormalization | 12.3% | Hutter et al. (2015), Section VI.A and Fig. 3 | None found |
| Hard-decision renormalization | about 11.9%, read from the plot | Anwar et al. (2014), Fig. 2 | None found from the authors. [QTop](https://github.com/jacobmarks/QTop) (GPL, 2020) has a planar version |
| Soft-decision renormalization, smaller cells | about 10.9%, read from the plot | Anwar et al. (2014), Figs. 2 and 13, L = 512, 1024, 2048 | None found |
| Greedy charge fusion | 8.8% to 10.1% by lattice pair | [ttc-simulator](https://github.com/opsforgeconsulting/ttc-simulator) README, not peer reviewed | TypeScript, noncommercial license |

Anwar et al. also describe an "enhanced" version that first removes small neutral groups. It lowers the qutrit threshold (Section IV.D and Fig. 10), so do not build it.

### Noisy measurement, q = p

| Decoder | Threshold | Setup | Source |
| --- | --- | --- | --- |
| Matching inside hard-decision renormalization | 3.2% | Torus, L noisy rounds, then a perfect one. This is our setup | Hutter et al. (2015), Section VI.B and Fig. 6, L = 8 to 32 |
| Hard-decision renormalization | about 2.8%, read from the plot | **Planar code, L rounds, and no perfect last round.** Clusters may end on the last time layer | Watson et al. (2015), Sections II to IV and Fig. 6 |

Compare only the first row with our numbers directly.

### What to run

1. **qLDPC's `ILPDecoder`** as the accuracy reference. It finds a minimum-weight correction, which is what PyMatching does for qubits. It is slow, so use it for logical failures at small L.
2. **qLDPC's `GUFDecoder`** as the existing union-find decoder.
3. **Our own hard-decision renormalization decoder**, written from Anwar et al., Section IV.A. Check it against 11.9%.

4. **BP+OSD from [qutrit-depth5-qldpc](https://github.com/Andyi955/qutrit-depth5-qldpc)** (MIT, Rust), which decodes any GF(3) check matrix. It is the only compiled decoder we found that takes a syndrome of the toric code, and it is more accurate than our union-find and much slower.

**We ran these and others in their authors' own code.** [Other authors' decoders](../experiments/qutrit/authors/README.md) has the failures, times, versions and licenses, and says which code cannot be compared. The rest are written in Python or TypeScript, so a speed claim must say what language each one uses.

### How the existing decoders behave

[papers/qutrit_existing_decoders.py](../papers/qutrit_existing_decoders.py) runs qLDPC 0.5.1 on one sector at p = 5%. Both decoders see errors from the same seed, so the integer program's shots are the first shots of union-find.

| Decoder | L | Shots | Logical failures | Failure rate | ms per shot |
| --- | --- | --- | --- | --- | --- |
| `GUFDecoder`, union-find | 5 | 20,000 | 685 | 3.4% | 0.3 |
| `GUFDecoder`, union-find | 7 | 20,000 | 610 | 3.0% | 0.4 |
| `GUFDecoder`, union-find | 9 | 20,000 | 602 | 3.0% | 1.2 |
| `ILPDecoder`, minimum weight | 5 | 1,000 | 15 | 1.5% | 56.9 |
| `ILPDecoder`, minimum weight | 7 | 1,000 | 6 | 0.6% | 111.0 |
| `ILPDecoder`, minimum weight | 9 | 1,000 | 0 | 0.0% | 183.3 |

Every correction reproduced its syndrome. **qLDPC's union-find barely improves with L at p = 5%**, while the minimum-weight decoder does. A likely reason is that it keeps growing neutral clusters, so they merge into large ones. We did not test that. Times are from one run on a shared machine, so use them only for scale.

## PyMatching cannot decode qutrits directly, but it can be a part

**PyMatching pairs up defects, and qutrit charges do not always cancel in pairs.** Charges 1 and 2 cancel. So do three charges of 1, which no pairing can describe. The minimum-weight problem then covers all neutral groups, which Anwar et al. (Section II) describe as matching on a hypergraph, NP-hard in general. Jing et al. (Section IV) and Bridgeman et al. (Section IV.B) also rule matching out for qutrits. PyMatching has a second problem: it takes one bit per check, so it cannot tell a charge of 1 from a charge of 2.

The same script gives PyMatching the positions of the nonzero charges and drops their values. Shares are of 20,000 shots of one sector at L = 9.

| p | Odd number of charges | Even, but a pair is not neutral | Decoded correctly |
| --- | --- | --- | --- |
| 0.1% | 0.0% | 0.0% | 100.0% |
| 1.0% | 2.5% | 0.5% | 97.0% |
| 5.0% | 32.0% | 14.7% | 53.3% |
| 10.0% | 48.4% | 41.9% | 9.7% |

The first failure is an odd number of charges, which has no perfect matching. The second is a matching that pairs two equal charges, which cannot cancel.

| Way to use matching | Does it work for qutrits? | What it loses |
| --- | --- | --- |
| Match positions once, as above | Only at low p | Most shots near threshold |
| Match, fuse each pair into one charge, and repeat until nothing is left (Hutter et al., Section V) | Yes. Any matching library can do the matching step | Minimum weight. The threshold is 12.3%, against 15.3% for the integer program |
| Split charges into odd and even parts and match twice (Mousa et al., Section IV.C.1) | No. It works when the dimension is a power of two | Not applicable |

So the answer to "Is PyMatching not suitable for this?" is: not as a decoder, and not as the accuracy target. For qubits, PyMatching is that target because it finds a minimum-weight correction. For qutrits, the integer program takes that role.

## No decoder can beat about 15.8%

| Noise, perfect measurement | Best possible threshold | Source |
| --- | --- | --- |
| Independent, one sector | **15.8(2)%**, simulated | Andrist, Wootton and Katzgraber (2015), Section IV and Fig. 3 |
| Independent, one sector | 15.57%, analytical estimate | Mukherjee and Trebst (2026), Table I |
| Independent, one sector | 15.95%, hashing bound | [papers/qutrit_bounds.py](../papers/qutrit_bounds.py). Duclos-Cianci and Poulin (Section IV) and Hutter et al. (Eq. 27) give the formula |
| Depolarizing, both sectors decoded together | 25.52%, hashing bound only | The same script. We found no simulated value |

The simulated value comes from a disordered three-state Potts model whose phase transition marks the threshold of an optimal decoder. The hashing bound is an estimate and, for these codes, not a proven upper limit (Mukherjee and Trebst, Appendix). For qubits it gives 11.00% and 18.93%, close to the simulated 10.9% and 18.9%. Mukherjee and Trebst quote the simulated qutrit value as 15.6(9)%, citing the same Andrist paper, whose arXiv version states 15.8(2)%. We use the original.

Minimum weight, at 15.346(5)%, is therefore about 0.5 points below the optimum. Published clustering and renormalization decoders are 2.8 to 5 points below it.

**Decoding the sectors separately caps the depolarizing threshold at about 21.1%.** Each sector sees an error with probability 3p/4, so the limit is 4/3 of 15.8%. A decoder that uses the link between X and Z errors could go higher.

We found no optimal threshold for the qutrit toric code with noisy measurement. The best value we found for any decoder is 3.2% (Hutter et al.).

## The Python decoder follows this method

We checked [`python/qutric/qutrit/reference.py`](../python/qutric/qutrit/reference.py) at commit 3be5e2f by reading it and by testing it against separate code written from DN's rules. We found no discrepancy.

- **Growth.** The fully grown edges were identical in 3,000 comparisons, for weighted and uniform growth, on tori and space-time graphs, with and without erasures.
- **Guarantee.** None of 9,000 shots with t + 2s = L - 1, the hardest case covered, failed, for L = 6 to 13 and every growth and forest option. Three quarters of the shots packed all errors and erasures into one or two adjacent rows, where loops form most easily.

The test code is not committed. The committed evidence is in [qutrit-decoder.md](qutrit-decoder.md#evidence-that-it-is-correct), and it enumerates every pattern at small L.

## What we could not settle

- How close union-find comes to 15.3% on qutrits. No published number exists. The comparison experiments should answer it.
- Three thresholds are read from plots, because no text gives them. Allow roughly 0.2 points of error on each.
- Whether unpublished or unindexed qutrit union-find code exists.
