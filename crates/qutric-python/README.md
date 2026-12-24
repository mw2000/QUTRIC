# qutric-python

Python bindings for the QUTRIC decoders, built by maturin and imported as
`qutric._native`. It converts and checks `NumPy` arrays, keeps one workspace
per decoder, and releases the GIL while a batch decodes. All decoding is in
`qutric-decoder`. `python/qutric/_native.pyi` documents the Python interface.
