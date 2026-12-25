# Qutrit decoding research

**QUTRIC would not be the first union-find decoder for qutrits. We found no fast one, and no published threshold for one on the toric code.** This page says what exists, how union-find changes for qutrits, what to compare with, and how good any decoder can be.

Every error rate below is the total chance p of any error, as [qutrit-conventions.md](qutrit-conventions.md) defines it. Links to papers are in the [bibliography](../papers/README.md#qutrit-and-qudit-decoding). Figure and section numbers refer to the arXiv versions. Searches were last run on 25 December 2026.

## Union-find for qudits has been released, but not a fast one

| Prior work | What it does | What it leaves open |
| --- | --- | --- |
| [qLDPC](https://github.com/qLDPCOrg/qLDPC), `GUFDecoder`, added 9 February 2025 | Generalized union-find for a parity-check matrix over any finite field. Its tests decode a GF(3) surface code | Its docstring calls it "highly unoptimized". It grows every cluster at once, neutral ones included, and solves a linear system instead of peeling. We found no published qutrit threshold for it |
| Bridgeman, Kubica and Vasmer (2024), Section IV.B, with [code](https://github.com/MikeVasmer/qudit-single-shot) | Grows only charged clusters, attaches the smaller to the larger, stops when the charge is 0 modulo d, and moves charges along the cluster's tree | Simulated only on 3D subsystem codes. The paper says the decoder could be adapted to resemble union-find and then run in almost linear time, but the released code does not do this |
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
| Greedy charge fusion | 8.8% to 10.1% by lattice pair | [ttc-simulator](https://github.com/opsforgeconsulting/ttc-simulator) README, not peer reviewed | TypeScript, restrictive license |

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

No fast compiled decoder for the qutrit toric code turned up. A speed claim against these Python packages must therefore say what language each one is written in.
