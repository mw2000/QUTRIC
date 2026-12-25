//! The Python module. `python/qutric/qutrit/baselines.py` builds, loads and documents it.

use numpy::{PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2};
use numpy::{PyUntypedArrayMethods, ndarray::Axis};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::{Annihilation, BaselineError, ClusteringDecoder, Lattice, Levels, MatchingDecoder};

enum Kind {
    Clustering(ClusteringDecoder),
    Matching(MatchingDecoder),
}

impl Kind {
    fn lattice(&self) -> Lattice {
        match self {
            Self::Clustering(decoder) => *decoder.lattice(),
            Self::Matching(decoder) => *decoder.lattice(),
        }
    }

    fn decode(&mut self, syndrome: &[u8], correction: &mut [u8]) -> Result<(), BaselineError> {
        match self {
            Self::Clustering(decoder) => decoder.decode(syndrome, correction),
            Self::Matching(decoder) => decoder.decode(syndrome, correction),
        }
    }
}

/// One baseline decoder for the star sector.
#[pyclass]
struct Baseline(Kind);

#[expect(clippy::needless_pass_by_value, reason = "`map_err` passes the error by value")]
fn invalid(error: BaselineError) -> PyErr {
    PyValueError::new_err(error.to_string())
}

#[pymethods]
impl Baseline {
    /// Anwar et al. with `refined`, else Watson et al. `neighbors` picks `Annihilation`.
    #[staticmethod]
    fn clustering(
        distance: usize,
        layers: usize,
        dimension: usize,
        refined: bool,
        neighbors: bool,
    ) -> PyResult<Self> {
        let lattice = Lattice::new(distance, layers, dimension).map_err(invalid)?;
        let levels = if refined { Levels::Refined } else { Levels::Doubling };
        let annihilation = if neighbors { Annihilation::Neighbors } else { Annihilation::Links };
        let decoder = ClusteringDecoder::new(lattice, levels, annihilation).map_err(invalid)?;
        Ok(Self(Kind::Clustering(decoder)))
    }

    /// Hutter, Loss and Wootton.
    #[staticmethod]
    fn matching(distance: usize, layers: usize, dimension: usize, p: f64) -> PyResult<Self> {
        let lattice = Lattice::new(distance, layers, dimension).map_err(invalid)?;
        Ok(Self(Kind::Matching(MatchingDecoder::new(lattice, p).map_err(invalid)?)))
    }

    /// Decodes one syndrome.
    #[expect(clippy::needless_pass_by_value, reason = "PyO3 extracts arguments by value")]
    fn decode<'py>(
        &mut self,
        py: Python<'py>,
        syndrome: PyReadonlyArray1<'py, u8>,
    ) -> PyResult<Bound<'py, PyArray1<u8>>> {
        let correction = PyArray1::zeros(py, self.0.lattice().edge_count(), false);
        let syndrome = syndrome.as_slice()?;
        self.0.decode(syndrome, correction.readwrite().as_slice_mut()?).map_err(invalid)?;
        Ok(correction)
    }

    /// Decodes one syndrome per row.
    #[expect(clippy::needless_pass_by_value, reason = "PyO3 extracts arguments by value")]
    fn decode_batch<'py>(
        &mut self,
        py: Python<'py>,
        syndromes: PyReadonlyArray2<'py, u8>,
    ) -> PyResult<Bound<'py, PyArray2<u8>>> {
        let lattice = self.0.lattice();
        if !syndromes.is_c_contiguous() {
            return Err(PyValueError::new_err("syndromes must be a C-contiguous array"));
        }
        let shape = [syndromes.shape()[0], lattice.edge_count()];
        let corrections = PyArray2::zeros(py, shape, false);
        let mut output = corrections.readwrite();
        let rows = syndromes.as_array();
        let mut outputs = output.as_array_mut();
        for (row, mut correction) in rows.axis_iter(Axis(0)).zip(outputs.axis_iter_mut(Axis(0))) {
            let row = row.to_slice().expect("the array is C-contiguous");
            let correction = correction.as_slice_mut().expect("a new array is contiguous");
            self.0.decode(row, correction).map_err(invalid)?;
        }
        drop(output);
        Ok(corrections)
    }
}

#[pymodule]
mod qutric_baselines {
    #[pymodule_export]
    use super::Baseline;
}
