# Bibliography

Links and citations only; no PDFs are stored here.

- N. Delfosse and N. H. Nickerson, "Almost-linear time decoding algorithm for topological codes", Quantum 5, 595 (2021). [arXiv:1709.06218](https://arxiv.org/abs/1709.06218)
- S. Huang, M. Newman and K. R. Brown, "Fault-tolerant weighted union-find decoding on the toric code", Phys. Rev. A 102, 012419 (2020). [arXiv:2004.04693](https://arxiv.org/abs/2004.04693)

## Data

`1709.06218-thresholds.csv` holds the logical error rates that `read_thresholds.py` read from the vector graphics in the arXiv v3 source of Delfosse and Nickerson, published under CC BY 4.0. Values are in percent. `inside_plotted_range` is 0 for points that the plot file contains but its axes cut off. [docs/research.md](../docs/research.md) says how the data is used.

`infer_choices.csv` holds simulated failure counts, with seeds, for readings of the details that the paper leaves open. `infer_choices.py` writes it by running the decoder in `infer_choices.cpp`, and its `report` command prints the comparison quoted in docs/research.md.
