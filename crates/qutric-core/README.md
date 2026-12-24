# qutric-core

Decoding graphs and the toric code lattice, with no dependencies.

`DecodingGraph` is a general graph with dense `u32` node and edge IDs. Nodes are checks, and edges are
error locations that flip the two checks at their ends. Incident edges sit in one contiguous
compressed-sparse-row array, sorted by edge ID within each node. Parallel edges are allowed, because the
L = 2 toric lattice has them, so an edge is identified by its ID and never by its endpoints.

`ToricLattice` numbers the qubits and checks of the L×L toric code as `docs/conventions.md` defines and
builds the two sector graphs: Z errors on the primal graph (vertices) and X errors on the dual graph
(plaquettes).
