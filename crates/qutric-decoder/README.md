# qutric-decoder

Union-find decoder for toric codes and other decoding graphs, after Delfosse
and Nickerson ([arXiv:1709.06218](https://arxiv.org/abs/1709.06218)).
`ToricDecoder` decodes both sectors under perfect measurement,
`UnionFindDecoder` one sector on any graph, such as the space-time graph of
repeated measurements, and `LogicalDecoder` only the logical flips. The crate
does not depend on Python, and a decode allocates nothing: all working memory
is in a `Workspace` that is reused across shots.

```rust
use qutric_core::ToricLattice;
use qutric_decoder::{Forest, Growth, ToricDecoder};

let lattice = ToricLattice::new(5)?;
let decoder = ToricDecoder::new(lattice, Growth::Weighted, Forest::Search);
let mut workspace = decoder.workspace();
let mut correction = vec![0; decoder.shape().output_len];

let mut syndrome = vec![0; decoder.shape().syndrome_len];
syndrome[0] = 1; // Stars 0 and 1 share horizontal edge 0,
syndrome[1] = 1; // so a Z error on qubit 0 explains both.
decoder.decode(&mut workspace, &syndrome, None, &mut correction)?;
assert_eq!(correction.iter().position(|&bit| bit == 1), Some(2 * 5 * 5));
# Ok::<(), Box<dyn std::error::Error>>(())
```

The decoders are generic over `Charge`, the type of outcome that checks add
up: `Parity` for qubits and `Trit`, modulo 3, for qutrits. The names above are
the qubit versions. `QutritToricDecoder`, `QutritUnionFindDecoder` and
`QutritLogicalDecoder` are the qutrit ones. For them each edge of the graph runs
from its first endpoint to its second, as `docs/qutrit-conventions.md` defines,
and `Forest::Joining` fails less often than `Forest::Search`.

Corrections equal those of `python/qutric/reference.py`, and for qutrits those
of `python/qutric/qutrit/reference.py`, bit for bit.
`decode_with_metrics` also counts and times the work; the other calls contain
no counting code. With the `tracing` feature, each measured decode emits a
`TRACE` event and each batch runs in a `DEBUG` span.

Every edge counts as equally likely, there are no open boundaries, and the
toric sectors are decoded separately, which ignores the X-Z correlation of Y
errors and of mixed qutrit errors. A decode uses one thread; give each thread its own workspace.
