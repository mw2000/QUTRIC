"""The decoders under test, behind one call shape.

`build(code)` returns an object with `decode(syndrome)` and
`decode_batch(syndromes)`. `module` names the library a decoder needs. The suite
imports it on its own clock, so that time never counts as initialization.
"""

import numpy as np


def sector_block(top, bottom, x_first=False):
    """Stack two sector matrices over the X-then-Z error columns.

    Stars come first in a syndrome but act on Z errors, so `top` takes the Z
    columns unless `x_first`, which is the order of the logical flips.
    """
    from scipy.sparse import block_array

    blocks = [[top, None], [None, bottom]] if x_first else [[None, top], [bottom, None]]
    return block_array(blocks, format="csr", dtype=np.uint8)


class PyMatching:
    """Minimum-weight perfect matching that returns the full correction."""

    module = "pymatching"
    output = "correction"

    def __init__(self, code):
        from pymatching import Matching

        # One graph holds both sectors as separate components, so one call
        # takes a QUTRIC syndrome and returns a QUTRIC correction.
        self._matching = Matching.from_check_matrix(
            sector_block(code.star_matrix, code.plaquette_matrix)
        )
        self.decode = self._matching.decode
        self.decode_batch = self._matching.decode_batch


class PyMatchingLogicals:
    """The same matching, returning only the four predicted logical flips."""

    module = "pymatching"
    output = "logicals"

    def __init__(self, code):
        from pymatching import Matching

        self._matching = Matching.from_check_matrix(
            sector_block(code.star_matrix, code.plaquette_matrix),
            faults_matrix=sector_block(code.logical_z, code.logical_x, x_first=True),
        )
        self.decode = self._matching.decode
        self.decode_batch = self._matching.decode_batch


class Noop:
    """Returns a fresh zero correction. Shows what the harness itself costs."""

    module = "numpy"
    output = "none"

    def __init__(self, code):
        self._qubits = 2 * code.num_qubits

    def decode(self, syndrome):
        return np.zeros(self._qubits, dtype=np.uint8)

    def decode_batch(self, syndromes):
        return np.zeros((len(syndromes), self._qubits), dtype=np.uint8)


DECODERS = {
    "noop": Noop,
    "pymatching": PyMatching,
    "pymatching-logicals": PyMatchingLogicals,
}
