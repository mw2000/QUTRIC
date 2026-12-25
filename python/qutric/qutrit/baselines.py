"""Published qudit decoders to compare with, on the star sector of `docs/qutrit-conventions.md`.

We found no usable public code for the two clustering decoders, so both are our implementations, in
Rust under `benchmarks/baselines`. Their speed reflects our code. `experiments/qutrit/README.md`
checks them against the thresholds that their papers report.

Every decoder maps a `(shots, layers * L²)` batch of charges to `(shots, edges)` powers on the edges
of the space-time graph. All of them take a dimension, because the papers' other dimensions are
further checks of the same code.
"""

import functools
import importlib.machinery
import importlib.util
import subprocess
from pathlib import Path
from types import ModuleType

import numpy as np
import scipy.optimize
import scipy.sparse

_REPOSITORY = Path(__file__).parents[3]


class ClusteringDecoder:
    """The HDRG decoders of Anwar et al. (arXiv:1311.4895) and Watson et al. (arXiv:1411.3028).

    One layer uses the first paper's finely graded distances. More layers use the second paper's
    Manhattan distance, which doubles at each level.

    The papers leave open how the charges of a cluster cancel, which matters when the cluster is at
    least half as wide as the torus. By default they move along the links that joined the cluster.
    With `neighbors=True` each moves to the nearest one left, which reproduces the first paper's
    qubit success rates. The default fails less often on small lattices, so it is the stronger
    decoder to compare with.
    """

    def __init__(
        self, distance: int, layers: int, *, dimension: int = 3, neighbors: bool = False
    ) -> None:
        native = native_module().Baseline
        self._decoder = native.clustering(distance, layers, dimension, layers == 1, neighbors)
        self.decode, self.decode_batch = self._decoder.decode, self._decoder.decode_batch


class MatchingClusteringDecoder:
    """The minimum-weight matching HDRG decoder of Hutter, Loss and Wootton (arXiv:1410.4478).

    Its weights depend on the error rate `p`, so it knows more than the other decoders do.
    """

    def __init__(self, distance: int, layers: int, *, p: float, dimension: int = 3) -> None:
        self._decoder = native_module().Baseline.matching(distance, layers, dimension, p)
        self.decode, self.decode_batch = self._decoder.decode, self._decoder.decode_batch


class MinimumWeightDecoder:
    """An error with the fewest nonzero powers, found exactly by integer programming with HiGHS.

    Slow, and meant as an accuracy reference on small lattices. It is a most likely error, but not
    the most likely class of errors, so an optimal decoder would still do slightly better.
    """

    def __init__(self, matrix: scipy.sparse.csr_array) -> None:
        """`matrix` maps edge powers to charges, with entries 1 and -1."""
        nodes, edges = matrix.shape
        self._edges = edges
        # The variables are whether an edge has power 1, whether it has power 2, and by how many
        # multiples of 3 the integer sum at each node differs from the charge.
        multiples = -3 * scipy.sparse.eye_array(nodes)
        self._constraints = scipy.sparse.hstack([matrix, -matrix, multiples]).tocsc()
        self._cost = np.concatenate([np.ones(2 * edges), np.zeros(nodes)])
        # At most six edges meet at a node, so a sum lies within 6 of zero.
        limit = np.concatenate([np.ones(2 * edges), np.full(nodes, 2)])
        low = np.concatenate([np.zeros(2 * edges), np.full(nodes, -2)])
        self._bounds = scipy.optimize.Bounds(low, limit)

    def decode(self, syndrome: np.ndarray) -> np.ndarray:
        charges = syndrome.astype(float)
        solution = scipy.optimize.milp(
            self._cost,
            integrality=np.ones(len(self._cost)),
            bounds=self._bounds,
            constraints=scipy.optimize.LinearConstraint(self._constraints, charges, charges),
        )
        if not solution.success:
            raise ValueError(f"no minimum-weight correction found: {solution.message}")
        powers = np.rint(solution.x[: 2 * self._edges]).astype(np.uint8)
        return (powers[: self._edges] + 2 * powers[self._edges :]) % 3

    def decode_batch(self, syndromes: np.ndarray) -> np.ndarray:
        return np.stack([self.decode(syndrome) for syndrome in syndromes])


class QldpcUnionFindDecoder:
    """The generalized union-find decoder of qLDPC.

    It is pure Python and its authors call it highly unoptimized. It needs `qldpc`, which is not a
    dependency of this repository: run with `uv run --with qldpc==0.5.1`.
    """

    def __init__(self, matrix: scipy.sparse.csr_array) -> None:
        import galois
        import qldpc.decoders

        self._field = galois.GF(3)
        dense = (matrix.toarray() % 3).astype(np.uint8)
        self._decoder = qldpc.decoders.GUFDecoder(self._field(dense))

    def decode(self, syndrome: np.ndarray) -> np.ndarray:
        return np.asarray(self._decoder.decode(self._field(syndrome)), dtype=np.uint8)

    def decode_batch(self, syndromes: np.ndarray) -> np.ndarray:
        return np.stack([self.decode(syndrome) for syndrome in syndromes])


@functools.cache
def native_module() -> ModuleType:
    """Build `benchmarks/baselines` if it changed, and load it."""
    manifest = _REPOSITORY / "benchmarks" / "baselines" / "Cargo.toml"
    if not manifest.exists():
        raise FileNotFoundError(f"the baselines need a source checkout with {manifest}")
    target = _REPOSITORY / "target" / "baselines"
    command = ["cargo", "build", "--release", "--locked", "--quiet", "--manifest-path", manifest]
    subprocess.run([*command, "--target-dir", target], check=True)
    libraries = [target / "release" / f"libqutric_baselines{end}" for end in (".so", ".dylib")]
    path = next(path for path in libraries if path.exists())
    loader = importlib.machinery.ExtensionFileLoader("qutric_baselines", str(path))
    spec = importlib.util.spec_from_file_location("qutric_baselines", path, loader=loader)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)
    return module
