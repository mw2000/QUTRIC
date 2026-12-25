#![doc = include_str!("../README.md")]

use pyo3::prelude::*;

mod arguments;
mod decoder;

#[pymodule]
mod _native {
    use super::{Bound, PyModule, PyModuleMethods, PyResult};

    #[pymodule_export]
    use super::decoder::{
        GraphUnionFindDecoder, LogicalUnionFindDecoder, QutritGraphUnionFindDecoder,
        QutritLogicalUnionFindDecoder, QutritUnionFindDecoder, UnionFindDecoder,
    };

    #[pymodule_init]
    fn init(module: &Bound<'_, PyModule>) -> PyResult<()> {
        module.add("__version__", env!("CARGO_PKG_VERSION"))
    }
}
