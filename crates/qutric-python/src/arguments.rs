//! Conversion of Python arguments. A wrong type or dtype raises `TypeError`, and a wrong shape or
//! value raises `ValueError`.

use std::borrow::Cow;

use numpy::{
    Element, PyArrayDescrMethods, PyReadonlyArrayDyn, PyUntypedArray, PyUntypedArrayMethods,
};
use pyo3::exceptions::{PyOverflowError, PyTypeError, PyValueError};
use pyo3::prelude::*;

/// One argument of a Python call, with the name to use in errors.
#[derive(Clone, Copy)]
pub(crate) struct Argument<'a, 'py> {
    name: &'static str,
    value: &'a Bound<'py, PyAny>,
}

/// The bytes of a borrowed `uint8` or `bool` array. The decoder checks their values.
pub(crate) struct Entries<'py>(PyReadonlyArrayDyn<'py, u8>);

impl<'a, 'py> Argument<'a, 'py> {
    pub(crate) fn new(name: &'static str, value: &'a Bound<'py, PyAny>) -> Self {
        Self { name, value }
    }

    /// Accepts a `uint8` or `bool` array of exactly this shape.
    pub(crate) fn entries(self, shape: &[usize]) -> PyResult<Entries<'py>> {
        let array = self.array()?;
        if array.shape() != shape {
            return Err(PyValueError::new_err(format!(
                "{} must have shape {shape:?}, got {:?}",
                self.name,
                array.shape()
            )));
        }
        if Self::has_dtype::<bool>(array) {
            // A `NumPy` bool can hold any byte, but a Rust `bool` other than 0 or 1 is undefined
            // behavior.
            let bytes = self.value.call_method1("view", (u8::get_dtype(self.value.py()),))?;
            Ok(Entries(bytes.extract()?))
        } else if Self::has_dtype::<u8>(array) {
            Ok(Entries(self.value.extract()?))
        } else {
            Err(self.dtype_error("uint8 or bool", array))
        }
    }

    /// The row count of a two-dimensional array.
    pub(crate) fn row_count(self) -> PyResult<usize> {
        match self.array()?.shape() {
            &[rows, _] => Ok(rows),
            shape => Err(PyValueError::new_err(format!(
                "{} must have one row per shot, got shape {shape:?}",
                self.name
            ))),
        }
    }

    /// Reads an `int64` array of shape `(edges, 2)`.
    pub(crate) fn edges(self) -> PyResult<Vec<[u32; 2]>> {
        let array = self.array()?;
        if !matches!(array.shape(), [_, 2]) {
            return Err(PyValueError::new_err(format!(
                "{} must have shape (edges, 2), got {:?}",
                self.name,
                array.shape()
            )));
        }
        if !Self::has_dtype::<i64>(array) {
            return Err(self.dtype_error("int64", array));
        }
        let edges: PyReadonlyArrayDyn<'_, i64> = self.value.extract()?;
        let node = |edge: usize, id: i64| {
            u32::try_from(id)
                .map_err(|_| PyValueError::new_err(format!("edge {edge} has invalid node ID {id}")))
        };
        let rows = edges.as_array();
        let rows = rows.rows().into_iter().enumerate();
        rows.map(|(edge, row)| Ok([node(edge, row[0])?, node(edge, row[1])?])).collect()
    }

    /// Reads a count, turning the `OverflowError` of a negative or huge `int` into `ValueError`.
    pub(crate) fn count(self) -> PyResult<usize> {
        self.value.extract().map_err(|error: PyErr| {
            if error.is_instance_of::<PyOverflowError>(self.value.py()) {
                PyValueError::new_err(format!("{} is out of range", self.name))
            } else {
                error
            }
        })
    }

    fn array(self) -> PyResult<&'a Bound<'py, PyUntypedArray>> {
        self.value.cast::<PyUntypedArray>().map_err(|_| {
            PyTypeError::new_err(format!(
                "{} must be a NumPy array, got {}",
                self.name,
                self.value.get_type()
            ))
        })
    }

    fn has_dtype<T: Element>(array: &Bound<'_, PyUntypedArray>) -> bool {
        array.dtype().is_equiv_to(&T::get_dtype(array.py()))
    }

    fn dtype_error(self, expected: &str, array: &Bound<'_, PyUntypedArray>) -> PyErr {
        let dtype = array.dtype();
        PyTypeError::new_err(format!("{} must have dtype {expected}, got {dtype}", self.name))
    }
}

impl Entries<'_> {
    /// The entries in row-major order, copied only when the array is not contiguous.
    pub(crate) fn as_row_major(&self) -> Cow<'_, [u8]> {
        // `as_slice` also accepts column-major order, so check the order first.
        if self.0.is_c_contiguous()
            && let Ok(bytes) = self.0.as_slice()
        {
            return Cow::Borrowed(bytes);
        }
        Cow::Owned(self.0.as_array().iter().copied().collect())
    }
}
