# Qudit baseline decoders

Published decoders for the qudit toric code that have no public code, written from their papers so that QUTRIC can be compared with them. **Their speed is the speed of this code**, not of the authors' programs.

| Decoder | Paper | Noise |
| --- | --- | --- |
| `ClusteringDecoder` with `Levels::Refined` | Anwar et al., [arXiv:1311.4895](https://arxiv.org/abs/1311.4895) | Perfect measurement |
| `ClusteringDecoder` with `Levels::Doubling` | Watson et al., [arXiv:1411.3028](https://arxiv.org/abs/1411.3028) | Noisy measurement |
| `MatchingDecoder` | Hutter, Loss and Wootton, [arXiv:1410.4478](https://arxiv.org/abs/1410.4478) | Both |

Each decodes the star sector for any qudit dimension up to 127. `docs/qutrit-conventions.md` has the numbering and signs. The crate is its own workspace, so the library never depends on it.
