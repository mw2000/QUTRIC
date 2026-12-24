//! The decoder classes.

use std::sync::{Mutex, MutexGuard};

use numpy::{PyArray1, PyArray2, PyArrayMethods};
use pyo3::{exceptions::PyValueError, prelude::*, sync::MutexExt, types::PyDict};
use qutric_core::{DecodingGraph, ToricLattice};
use qutric_decoder::{DecodeMetrics, Growth, LogicalDecoder, ToricDecoder, Workspace};

use crate::arrays::{Bits, extract_count, extract_edges, row_count};

/// Dispatches the few methods on which the Rust decoders have the same signature.
macro_rules! dispatch {
    ($session:expr, $decoder:ident => $call:expr) => {
        match &$session.kind {
            Kind::Toric($decoder) => $call,
            Kind::Graph($decoder) => $call,
            Kind::Logical($decoder) => $call,
        }
    };
}

enum Kind {
    Toric(ToricDecoder),
    Graph(qutric_decoder::UnionFindDecoder),
    Logical(LogicalDecoder),
}

/// A decoder and the workspace it reuses. Threads that share one session take turns.
struct Session {
    kind: Kind,
    workspace: Mutex<Workspace>,
    workspace_bytes: usize,
    syndrome_len: usize,
    erasure_len: usize,
    /// Entries in one output row: a correction, or the flips of a logical decoder.
    correction_len: usize,
}

impl Session {
    fn toric(decoder: ToricDecoder) -> Self {
        let lens = [
            decoder.syndrome_len(),
            decoder.lattice().qubit_count(),
            decoder.correction_len(),
        ];
        Self::new(decoder.workspace(), Kind::Toric(decoder), lens)
    }

    fn graph(decoder: qutric_decoder::UnionFindDecoder) -> Self {
        let edges = decoder.graph().edge_count();
        let lens = [decoder.graph().node_count(), edges, edges];
        Self::new(decoder.workspace(), Kind::Graph(decoder), lens)
    }

    fn logical(decoder: LogicalDecoder) -> Self {
        let graph = decoder.graph();
        let lens = [
            graph.node_count(),
            graph.edge_count(),
            decoder.logical_count(),
        ];
        Self::new(decoder.workspace(), Kind::Logical(decoder), lens)
    }

    fn new(
        workspace: Workspace,
        kind: Kind,
        [syndrome_len, erasure_len, correction_len]: [usize; 3],
    ) -> Self {
        let workspace_bytes = workspace.heap_bytes();
        let workspace = Mutex::new(workspace);
        Self {
            kind,
            workspace,
            workspace_bytes,
            syndrome_len,
            erasure_len,
            correction_len,
        }
    }

    /// Waits for the workspace without blocking the interpreter.
    fn lock(&self, py: Python<'_>) -> MutexGuard<'_, Workspace> {
        self.workspace
            .lock_py_attached(py)
            .expect("an earlier decode panicked")
    }

    fn inputs<'py>(
        &self,
        syndrome: &Bound<'py, PyAny>,
        erasure: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<(Bits<'py>, Option<Bits<'py>>)> {
        let syndrome = Bits::extract("syndrome", syndrome, &[self.syndrome_len])?;
        let erasure = erasure
            .map(|erasure| Bits::extract("erasure", erasure, &[self.erasure_len]))
            .transpose()?;
        Ok((syndrome, erasure))
    }

    fn decode<'py>(
        &self,
        syndrome: &Bound<'py, PyAny>,
        erasure: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyArray1<u8>>> {
        let py = syndrome.py();
        let (syndrome, erasure) = self.inputs(syndrome, erasure)?;
        let (syndrome, erasure) = (
            syndrome.as_row_major(),
            erasure.as_ref().map(Bits::as_row_major),
        );
        let correction = PyArray1::zeros(py, self.correction_len, false);
        dispatch!(self, decoder => decoder.decode(
            &mut self.lock(py),
            &syndrome,
            erasure.as_deref(),
            correction.readwrite().as_slice_mut()?,
        ))
        .map_err(value_error)?;
        Ok(correction)
    }

    fn decode_with_metrics<'py>(
        &self,
        syndrome: &Bound<'py, PyAny>,
        erasure: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<(Bound<'py, PyArray1<u8>>, Bound<'py, PyDict>)> {
        let py = syndrome.py();
        let (syndrome, erasure) = self.inputs(syndrome, erasure)?;
        let (syndrome, erasure) = (
            syndrome.as_row_major(),
            erasure.as_ref().map(Bits::as_row_major),
        );
        let correction = PyArray1::zeros(py, self.correction_len, false);
        let metrics = dispatch!(self, decoder => decoder.decode_with_metrics(
            &mut self.lock(py),
            &syndrome,
            erasure.as_deref(),
            correction.readwrite().as_slice_mut()?,
        ))
        .map_err(value_error)?;
        Ok((correction, metrics_dict(py, &metrics)?))
    }

    fn decode_batch<'py>(
        &self,
        syndromes: &Bound<'py, PyAny>,
        erasures: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyArray2<u8>>> {
        let py = syndromes.py();
        let shots = row_count("syndromes", syndromes)?;
        let syndromes = Bits::extract("syndromes", syndromes, &[shots, self.syndrome_len])?;
        let erasures = erasures
            .map(|erasures| Bits::extract("erasures", erasures, &[shots, self.erasure_len]))
            .transpose()?;
        let (syndromes, erasures) = (
            syndromes.as_row_major(),
            erasures.as_ref().map(Bits::as_row_major),
        );
        let corrections = PyArray2::zeros(py, [shots, self.correction_len], false);
        {
            let mut output = corrections.readwrite();
            let output = output.as_slice_mut()?;
            // Other Python threads run while the batch decodes, so they must not write to its inputs.
            py.detach(|| {
                let mut workspace = self.workspace.lock().expect("an earlier decode panicked");
                dispatch!(self, decoder => decoder.decode_batch(
                    &mut workspace,
                    shots,
                    &syndromes,
                    erasures.as_deref(),
                    output,
                ))
            })
            .map_err(value_error)?;
        }
        Ok(corrections)
    }
}

#[pyclass(frozen, module = "qutric")]
pub(crate) struct UnionFindDecoder {
    session: Session,
    #[pyo3(get)]
    distance: usize,
}

#[pymethods]
impl UnionFindDecoder {
    #[new]
    #[pyo3(signature = (distance, *, growth = "weighted"))]
    fn new(distance: &Bound<'_, PyAny>, growth: &str) -> PyResult<Self> {
        let distance = extract_count("distance", distance)?;
        let lattice = ToricLattice::new(distance).map_err(value_error)?;
        let session = Session::toric(ToricDecoder::new(lattice, parse_growth(growth)?));
        Ok(Self { session, distance })
    }

    #[getter]
    const fn workspace_bytes(&self) -> usize {
        self.session.workspace_bytes
    }

    #[pyo3(signature = (syndrome, erasure = None))]
    fn decode<'py>(
        &self,
        syndrome: &Bound<'py, PyAny>,
        erasure: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyArray1<u8>>> {
        self.session.decode(syndrome, erasure)
    }

    #[pyo3(signature = (syndrome, erasure = None))]
    fn decode_with_metrics<'py>(
        &self,
        syndrome: &Bound<'py, PyAny>,
        erasure: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<(Bound<'py, PyArray1<u8>>, Bound<'py, PyDict>)> {
        self.session.decode_with_metrics(syndrome, erasure)
    }

    #[pyo3(signature = (syndromes, erasures = None))]
    fn decode_batch<'py>(
        &self,
        syndromes: &Bound<'py, PyAny>,
        erasures: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyArray2<u8>>> {
        self.session.decode_batch(syndromes, erasures)
    }
}

#[pyclass(frozen, module = "qutric")]
pub(crate) struct GraphUnionFindDecoder {
    session: Session,
}

#[pymethods]
impl GraphUnionFindDecoder {
    #[new]
    #[pyo3(signature = (node_count, edges, *, growth = "weighted"))]
    fn new(
        node_count: &Bound<'_, PyAny>,
        edges: &Bound<'_, PyAny>,
        growth: &str,
    ) -> PyResult<Self> {
        let node_count = extract_count("node_count", node_count)?;
        let growth = parse_growth(growth)?;
        let graph = DecodingGraph::new(node_count, extract_edges(edges)?).map_err(value_error)?;
        Ok(Self {
            session: Session::graph(qutric_decoder::UnionFindDecoder::new(graph, growth)),
        })
    }

    #[getter]
    const fn node_count(&self) -> usize {
        self.session.syndrome_len
    }

    #[getter]
    const fn edge_count(&self) -> usize {
        self.session.correction_len
    }

    #[getter]
    const fn workspace_bytes(&self) -> usize {
        self.session.workspace_bytes
    }

    #[pyo3(signature = (syndrome, erasure = None))]
    fn decode<'py>(
        &self,
        syndrome: &Bound<'py, PyAny>,
        erasure: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyArray1<u8>>> {
        self.session.decode(syndrome, erasure)
    }

    #[pyo3(signature = (syndrome, erasure = None))]
    fn decode_with_metrics<'py>(
        &self,
        syndrome: &Bound<'py, PyAny>,
        erasure: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<(Bound<'py, PyArray1<u8>>, Bound<'py, PyDict>)> {
        self.session.decode_with_metrics(syndrome, erasure)
    }

    #[pyo3(signature = (syndromes, erasures = None))]
    fn decode_batch<'py>(
        &self,
        syndromes: &Bound<'py, PyAny>,
        erasures: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyArray2<u8>>> {
        self.session.decode_batch(syndromes, erasures)
    }
}

#[pyclass(frozen, module = "qutric")]
pub(crate) struct LogicalUnionFindDecoder {
    session: Session,
}

#[pymethods]
impl LogicalUnionFindDecoder {
    #[new]
    #[pyo3(signature = (node_count, edges, logicals, *, growth = "weighted"))]
    fn new(
        node_count: &Bound<'_, PyAny>,
        edges: &Bound<'_, PyAny>,
        logicals: &Bound<'_, PyAny>,
        growth: &str,
    ) -> PyResult<Self> {
        let node_count = extract_count("node_count", node_count)?;
        let growth = parse_growth(growth)?;
        let graph = DecodingGraph::new(node_count, extract_edges(edges)?).map_err(value_error)?;
        let count = row_count("logicals", logicals)?;
        let logicals = Bits::extract("logicals", logicals, &[count, graph.edge_count()])?;
        let decoder = LogicalDecoder::new(graph, growth, count, &logicals.as_row_major())
            .map_err(value_error)?;
        Ok(Self {
            session: Session::logical(decoder),
        })
    }

    #[getter]
    const fn node_count(&self) -> usize {
        self.session.syndrome_len
    }

    #[getter]
    const fn edge_count(&self) -> usize {
        self.session.erasure_len
    }

    #[getter]
    const fn workspace_bytes(&self) -> usize {
        self.session.workspace_bytes
    }

    #[pyo3(signature = (syndrome, erasure = None))]
    fn decode<'py>(
        &self,
        syndrome: &Bound<'py, PyAny>,
        erasure: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyArray1<u8>>> {
        self.session.decode(syndrome, erasure)
    }

    #[pyo3(signature = (syndrome, erasure = None))]
    fn decode_with_metrics<'py>(
        &self,
        syndrome: &Bound<'py, PyAny>,
        erasure: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<(Bound<'py, PyArray1<u8>>, Bound<'py, PyDict>)> {
        self.session.decode_with_metrics(syndrome, erasure)
    }

    #[pyo3(signature = (syndromes, erasures = None))]
    fn decode_batch<'py>(
        &self,
        syndromes: &Bound<'py, PyAny>,
        erasures: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyArray2<u8>>> {
        self.session.decode_batch(syndromes, erasures)
    }
}

fn parse_growth(name: &str) -> PyResult<Growth> {
    match name {
        "weighted" => Ok(Growth::Weighted),
        "weighted-edges" => Ok(Growth::WeightedEdges),
        "uniform" => Ok(Growth::Uniform),
        _ => Err(PyValueError::new_err(format!(
            "growth must be 'weighted', 'weighted-edges' or 'uniform', got {name:?}"
        ))),
    }
}

fn metrics_dict<'py>(py: Python<'py>, metrics: &DecodeMetrics) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("defects", metrics.defects)?;
    dict.set_item("odd_clusters", metrics.odd_clusters)?;
    dict.set_item("final_clusters", metrics.final_clusters)?;
    dict.set_item("growth_iterations", metrics.growth_iterations)?;
    dict.set_item("half_edges_grown", metrics.half_edges_grown)?;
    dict.set_item("merges", metrics.merges)?;
    dict.set_item("max_cluster_size", metrics.max_cluster_size)?;
    dict.set_item("peeled_edges", metrics.peeled_edges)?;
    dict.set_item("decoding_ns", metrics.decoding_ns)?;
    Ok(dict)
}

fn value_error(error: impl std::error::Error) -> PyErr {
    PyValueError::new_err(error.to_string())
}
