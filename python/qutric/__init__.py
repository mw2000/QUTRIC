"""Union-find decoding for the toric code.

Importing this package does not load the Rust extension, so the pure-Python modules can check it.
"""

from qutric.lattice import ToricCode

__all__ = ["ToricCode"]
