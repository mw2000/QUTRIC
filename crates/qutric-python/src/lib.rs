//! Python bindings for the QUTRIC Rust crates, imported as `qutric._native`.
//!
//! `python/qutric/_native.pyi` documents the Python interface.

use pyo3::prelude::*;

mod arrays;
mod decoder;

#[pymodule]
mod _native {
    use super::*;

    #[pymodule_export]
    use super::decoder::{GraphUnionFindDecoder, LogicalUnionFindDecoder, UnionFindDecoder};

    #[pymodule_init]
    fn init(module: &Bound<'_, PyModule>) -> PyResult<()> {
        module.add("__version__", env!("CARGO_PKG_VERSION"))
    }
}
