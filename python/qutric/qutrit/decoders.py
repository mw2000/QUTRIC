"""The Rust union-find decoders for qutrits. `qutric/_native.pyi` documents their interface.

Importing this module loads the Rust extension, so `qutric.qutrit` does not import it.
"""

from qutric._native import (
    QutritGraphUnionFindDecoder,
    QutritLogicalUnionFindDecoder,
    QutritUnionFindDecoder,
)

__all__ = [
    "QutritGraphUnionFindDecoder",
    "QutritLogicalUnionFindDecoder",
    "QutritUnionFindDecoder",
]
