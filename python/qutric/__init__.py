"""Union-find decoding for the toric code.

Importing this package does not load the Rust extension, so the pure-Python modules can check it.
The Rust decoders load on first use.
"""

from typing import TYPE_CHECKING

from qutric.lattice import ToricCode

if TYPE_CHECKING:
    from qutric._native import GraphUnionFindDecoder, LogicalUnionFindDecoder, UnionFindDecoder

__all__ = ["GraphUnionFindDecoder", "LogicalUnionFindDecoder", "ToricCode", "UnionFindDecoder"]


def __getattr__(name: str) -> object:
    if name in ("GraphUnionFindDecoder", "LogicalUnionFindDecoder", "UnionFindDecoder"):
        from qutric import _native

        return getattr(_native, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
