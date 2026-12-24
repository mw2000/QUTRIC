//! Conversion of `NumPy` arguments. A wrong type or dtype raises `TypeError`, and a wrong shape or value
//! raises `ValueError`.

use std::borrow::Cow;

use numpy::{
    Element, PyArrayDescrMethods, PyReadonlyArrayDyn, PyUntypedArray, PyUntypedArrayMethods,
};
use pyo3::{
    exceptions::{PyOverflowError, PyTypeError, PyValueError},
    prelude::*,
};

/// A borrowed `uint8` array, or a `bool` array converted to bytes.
pub(crate) enum Bits<'py> {
    Bytes(PyReadonlyArrayDyn<'py, u8>),
    Converted(Vec<u8>),
}

impl<'py> Bits<'py> {
    /// Accepts an array of exactly this shape.
    pub(crate) fn extract(
        name: &str,
        value: &Bound<'py, PyAny>,
        shape: &[usize],
    ) -> PyResult<Self> {
        let array = as_array(name, value)?;
        if array.shape() != shape {
            return Err(PyValueError::new_err(format!(
                "{name} must have shape {shape:?}, got {:?}",
                array.shape()
            )));
        }
        if has_dtype::<bool>(array) {
            let bools: PyReadonlyArrayDyn<'py, bool> = value.extract()?;
            Ok(Self::Converted(
                bools.as_array().iter().map(|&bit| u8::from(bit)).collect(),
            ))
        } else if has_dtype::<u8>(array) {
            Ok(Self::Bytes(value.extract()?))
        } else {
            Err(dtype_error(name, "uint8 or bool", array))
        }
    }

    /// The entries in row-major order, copied only when the array is not contiguous.
    pub(crate) fn as_row_major(&self) -> Cow<'_, [u8]> {
        match self {
            // `as_slice` also accepts column-major order, so check the order first.
            Self::Bytes(array) if array.is_c_contiguous() => array.as_slice().map_or_else(
                |_| Cow::Owned(array.as_array().iter().copied().collect()),
                Cow::Borrowed,
            ),
            Self::Bytes(array) => Cow::Owned(array.as_array().iter().copied().collect()),
            Self::Converted(bytes) => Cow::Borrowed(bytes),
        }
    }
}

/// Returns the row count of a two-dimensional array.
pub(crate) fn row_count(name: &str, value: &Bound<'_, PyAny>) -> PyResult<usize> {
    match as_array(name, value)?.shape() {
        &[rows, _] => Ok(rows),
        shape => Err(PyValueError::new_err(format!(
            "{name} must have one row per shot, got shape {shape:?}"
        ))),
    }
}

/// Reads an `int64` array of shape `(edges, 2)`.
pub(crate) fn extract_edges(value: &Bound<'_, PyAny>) -> PyResult<Vec<[u32; 2]>> {
    let array = as_array("edges", value)?;
    if !matches!(array.shape(), [_, 2]) {
        return Err(PyValueError::new_err(format!(
            "edges must have shape (edges, 2), got {:?}",
            array.shape()
        )));
    }
    if !has_dtype::<i64>(array) {
        return Err(dtype_error("edges", "int64", array));
    }
    let edges: PyReadonlyArrayDyn<'_, i64> = value.extract()?;
    let node = |edge: usize, id: i64| {
        u32::try_from(id)
            .map_err(|_| PyValueError::new_err(format!("edge {edge} has invalid node ID {id}")))
    };
    edges
        .as_array()
        .rows()
        .into_iter()
        .enumerate()
        .map(|(edge, row)| Ok([node(edge, row[0])?, node(edge, row[1])?]))
        .collect()
}

/// Reads a count, turning the `OverflowError` of a negative or huge `int` into `ValueError`.
pub(crate) fn extract_count(name: &str, value: &Bound<'_, PyAny>) -> PyResult<usize> {
    value.extract().map_err(|error: PyErr| {
        if error.is_instance_of::<PyOverflowError>(value.py()) {
            PyValueError::new_err(format!("{name} is out of range"))
        } else {
            error
        }
    })
}

fn as_array<'a, 'py>(
    name: &str,
    value: &'a Bound<'py, PyAny>,
) -> PyResult<&'a Bound<'py, PyUntypedArray>> {
    value.cast::<PyUntypedArray>().map_err(|_| {
        PyTypeError::new_err(format!(
            "{name} must be a NumPy array, got {}",
            value.get_type()
        ))
    })
}

fn has_dtype<T: Element>(array: &Bound<'_, PyUntypedArray>) -> bool {
    array.dtype().is_equiv_to(&T::get_dtype(array.py()))
}

fn dtype_error(name: &str, expected: &str, array: &Bound<'_, PyUntypedArray>) -> PyErr {
    PyTypeError::new_err(format!(
        "{name} must have dtype {expected}, got {}",
        array.dtype()
    ))
}
