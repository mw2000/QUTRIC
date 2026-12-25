//! The decoder classes. `python/qutric/_native.pyi` documents them for Python callers.

use std::sync::{Mutex, MutexGuard};

use numpy::{PyArray1, PyArray2, PyArrayMethods};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::sync::MutexExt;
use pyo3::types::PyDict;
use qutric_core::{DecodingGraph, ToricLattice};
use qutric_decoder::{
    Charge, ChargeWorkspace, DecodeMetrics, FlipDecoder, Forest, GraphDecoder, Growth, Parity,
    SectorsDecoder, ShotShape, Trit,
};

use crate::arguments::{Argument, Entries};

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

enum Kind<C> {
    Toric(SectorsDecoder<C>),
    Graph(GraphDecoder<C>),
    Logical(FlipDecoder<C>),
}

/// A decoder and the workspace it reuses. Threads that share one session take turns.
struct Session<C> {
    kind: Kind<C>,
    shape: ShotShape,
    workspace: Mutex<ChargeWorkspace<C>>,
    workspace_bytes: usize,
}

/// Conversions between Rust values and their Python names.
struct Convert;

impl<C: Charge> Session<C> {
    fn new(kind: Kind<C>) -> Self {
        let (shape, workspace) = match &kind {
            Kind::Toric(decoder) => (decoder.shape(), decoder.workspace()),
            Kind::Graph(decoder) => (decoder.shape(), decoder.workspace()),
            Kind::Logical(decoder) => (decoder.shape(), decoder.workspace()),
        };
        let workspace_bytes = workspace.heap_bytes();
        Self { kind, shape, workspace: Mutex::new(workspace), workspace_bytes }
    }

    fn toric(distance: &Bound<'_, PyAny>, growth: &str, forest: &str) -> PyResult<Self> {
        let distance = Argument::new("distance", distance).count()?;
        let lattice = ToricLattice::new(distance).map_err(Convert::error)?;
        let (growth, forest) = (Convert::growth(growth)?, Convert::forest(forest)?);
        Ok(Self::new(Kind::Toric(SectorsDecoder::new(lattice, growth, forest))))
    }

    fn graph(
        node_count: &Bound<'_, PyAny>,
        edges: &Bound<'_, PyAny>,
        growth: &str,
        forest: &str,
    ) -> PyResult<Self> {
        let node_count = Argument::new("node_count", node_count).count()?;
        let (growth, forest) = (Convert::growth(growth)?, Convert::forest(forest)?);
        let graph = DecodingGraph::new(node_count, Argument::new("edges", edges).edges()?)
            .map_err(Convert::error)?;
        Ok(Self::new(Kind::Graph(GraphDecoder::new(graph, growth, forest))))
    }

    fn logical(
        node_count: &Bound<'_, PyAny>,
        edges: &Bound<'_, PyAny>,
        logicals: &Bound<'_, PyAny>,
        growth: &str,
        forest: &str,
    ) -> PyResult<Self> {
        let node_count = Argument::new("node_count", node_count).count()?;
        let (growth, forest) = (Convert::growth(growth)?, Convert::forest(forest)?);
        let graph = DecodingGraph::new(node_count, Argument::new("edges", edges).edges()?)
            .map_err(Convert::error)?;
        let logicals = Argument::new("logicals", logicals);
        let count = logicals.row_count()?;
        let logicals = logicals.entries(&[count, graph.edge_count()])?;
        let decoder = FlipDecoder::new(graph, growth, forest, count, &logicals.as_row_major())
            .map_err(Convert::error)?;
        Ok(Self::new(Kind::Logical(decoder)))
    }

    /// Waits for the workspace without blocking the interpreter.
    fn lock(&self, py: Python<'_>) -> MutexGuard<'_, ChargeWorkspace<C>> {
        self.workspace.lock_py_attached(py).expect("an earlier decode panicked")
    }

    fn inputs<'py>(
        &self,
        syndrome: &Bound<'py, PyAny>,
        erasure: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<(Entries<'py>, Option<Entries<'py>>)> {
        let syndrome = Argument::new("syndrome", syndrome).entries(&[self.shape.syndrome_len])?;
        let erasure = erasure
            .map(|erasure| Argument::new("erasure", erasure).entries(&[self.shape.erasure_len]))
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
        let (syndrome, erasure) =
            (syndrome.as_row_major(), erasure.as_ref().map(Entries::as_row_major));
        let correction = PyArray1::zeros(py, self.shape.output_len, false);
        dispatch!(self, decoder => decoder.decode(
            &mut self.lock(py),
            &syndrome,
            erasure.as_deref(),
            correction.readwrite().as_slice_mut()?,
        ))
        .map_err(Convert::error)?;
        Ok(correction)
    }

    fn decode_with_metrics<'py>(
        &self,
        syndrome: &Bound<'py, PyAny>,
        erasure: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<(Bound<'py, PyArray1<u8>>, Bound<'py, PyDict>)> {
        let py = syndrome.py();
        let (syndrome, erasure) = self.inputs(syndrome, erasure)?;
        let (syndrome, erasure) =
            (syndrome.as_row_major(), erasure.as_ref().map(Entries::as_row_major));
        let correction = PyArray1::zeros(py, self.shape.output_len, false);
        let metrics = dispatch!(self, decoder => decoder.decode_with_metrics(
            &mut self.lock(py),
            &syndrome,
            erasure.as_deref(),
            correction.readwrite().as_slice_mut()?,
        ))
        .map_err(Convert::error)?;
        Ok((correction, Convert::metrics::<C>(py, &metrics)?))
    }

    fn decode_batch<'py>(
        &self,
        syndromes: &Bound<'py, PyAny>,
        erasures: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyArray2<u8>>> {
        let py = syndromes.py();
        let syndromes = Argument::new("syndromes", syndromes);
        let shots = syndromes.row_count()?;
        let syndromes = syndromes.entries(&[shots, self.shape.syndrome_len])?;
        let erasures = erasures
            .map(|erasures| {
                Argument::new("erasures", erasures).entries(&[shots, self.shape.erasure_len])
            })
            .transpose()?;
        let (syndromes, erasures) =
            (syndromes.as_row_major(), erasures.as_ref().map(Entries::as_row_major));
        let corrections = PyArray2::zeros(py, [shots, self.shape.output_len], false);
        {
            let mut output = corrections.readwrite();
            let output = output.as_slice_mut()?;
            // Other Python threads run while the batch decodes, so they must not write to its
            // inputs.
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
            .map_err(Convert::error)?;
        }
        Ok(corrections)
    }
}

/// Defines the qubit and the qutrit class of one kind of decoder, each with its default forest.
/// Then come the `Session` constructor with its positional arguments, and the getters of this kind.
macro_rules! decoder_classes {
    (
        [$($name:ident: $charge:ty = $forest:literal),+],
        $constructor:ident $arguments:tt, $getters:tt
    ) => {
        $(decoder_classes!(@class $name, $charge, $forest, $constructor $arguments, $getters);)+
    };
    (
        @class $name:ident, $charge:ty, $forest:literal,
        $constructor:ident($($argument:ident),+), { $($getters:tt)* }
    ) => {
        #[pyclass(frozen, module = "qutric")]
        pub(crate) struct $name {
            session: Session<$charge>,
        }

        #[pymethods]
        impl $name {
            #[new]
            #[pyo3(signature = ($($argument,)+ *, growth = "weighted", forest = $forest))]
            fn new(
                $($argument: &Bound<'_, PyAny>,)+
                growth: &str,
                forest: &str,
            ) -> PyResult<Self> {
                Ok(Self { session: Session::$constructor($($argument,)+ growth, forest)? })
            }

            $($getters)*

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
    };
}

decoder_classes!(
    [UnionFindDecoder: Parity = "search", QutritUnionFindDecoder: Trit = "joining"],
    toric(distance),
    {
        #[getter]
        fn distance(&self) -> usize {
            // A syndrome holds L² outcomes per sector.
            (self.session.shape.syndrome_len / 2).isqrt()
        }
    }
);

decoder_classes!(
    [GraphUnionFindDecoder: Parity = "search", QutritGraphUnionFindDecoder: Trit = "joining"],
    graph(node_count, edges),
    {
        #[getter]
        const fn node_count(&self) -> usize {
            self.session.shape.syndrome_len
        }

        #[getter]
        const fn edge_count(&self) -> usize {
            self.session.shape.erasure_len
        }
    }
);

decoder_classes!(
    [LogicalUnionFindDecoder: Parity = "search", QutritLogicalUnionFindDecoder: Trit = "joining"],
    logical(node_count, edges, logicals),
    {
        #[getter]
        const fn node_count(&self) -> usize {
            self.session.shape.syndrome_len
        }

        #[getter]
        const fn edge_count(&self) -> usize {
            self.session.shape.erasure_len
        }
    }
);

impl Convert {
    fn growth(name: &str) -> PyResult<Growth> {
        match name {
            "weighted" => Ok(Growth::Weighted),
            "weighted-edges" => Ok(Growth::WeightedEdges),
            "uniform" => Ok(Growth::Uniform),
            _ => Err(PyValueError::new_err(format!(
                "growth must be 'weighted', 'weighted-edges' or 'uniform', got {name:?}"
            ))),
        }
    }

    fn forest(name: &str) -> PyResult<Forest> {
        match name {
            "search" => Ok(Forest::Search),
            "joining" => Ok(Forest::Joining),
            _ => Err(PyValueError::new_err(format!(
                "forest must be 'search' or 'joining', got {name:?}"
            ))),
        }
    }

    fn metrics<'py, C: Charge>(
        py: Python<'py>,
        metrics: &DecodeMetrics,
    ) -> PyResult<Bound<'py, PyDict>> {
        let dict = PyDict::new(py);
        dict.set_item("defects", metrics.defects)?;
        // Only for qubits is a cluster with a charge one with an odd number of defects.
        let charged = if C::POWER_MAX == 1 { "odd_clusters" } else { "charged_clusters" };
        dict.set_item(charged, metrics.charged_clusters)?;
        dict.set_item("final_clusters", metrics.final_clusters)?;
        dict.set_item("growth_iterations", metrics.growth_iterations)?;
        dict.set_item("half_edges_grown", metrics.half_edges_grown)?;
        dict.set_item("merges", metrics.merges)?;
        dict.set_item("max_cluster_size", metrics.max_cluster_size)?;
        dict.set_item("peeled_edges", metrics.peeled_edges)?;
        dict.set_item("decoding_ns", metrics.decoding_ns)?;
        Ok(dict)
    }

    fn error(error: impl std::error::Error) -> PyErr {
        PyValueError::new_err(error.to_string())
    }
}
