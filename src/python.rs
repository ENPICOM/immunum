use postcard::{from_bytes, to_allocvec};

use pyo3::create_exception;
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict, PyList, PyType};

use crate::annotator::{per_domain, Annotator, NumberingResult, SegmentResult};
use crate::error::SequenceError;
use crate::nucleotide::{self, FrameshiftKind, Strand};
use crate::numbering::{region_spans, SEGMENT_NAMES};
use crate::types::{scheme_supports_chain, Chain, Scheme};

create_exception!(
    immunum,
    Error,
    PyValueError,
    "immunum was set up or called wrongly, such as with an unknown chain name. `kind` names what \
     went wrong: `invalid_chain`, `invalid_scheme`, `unsupported_chain` or \
     `invalid_min_confidence`."
);

// `e` raised as `immunum.Error`, with its message and its `kind`
fn raise(e: crate::Error) -> PyErr {
    Python::with_gil(|py| {
        let err = Error::new_err(e.to_string());
        match err.value(py).setattr("kind", e.kind()) {
            Ok(()) => err,
            Err(setattr_failed) => setattr_failed,
        }
    })
}

// Sets `error` and `error_kind` on a result dict: both None on success
fn set_error(dict: &Bound<'_, PyDict>, error: Option<&SequenceError>) -> PyResult<()> {
    dict.set_item("error", error.map(ToString::to_string))?;
    dict.set_item("error_kind", error.map(SequenceError::kind))
}

// What `Annotator.number` returns for `sequence`: the numbering, or the error with every other field
// None
fn numbering_dict<'py>(
    py: Python<'py>,
    sequence: &str,
    result: crate::Result<NumberingResult, SequenceError>,
) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    match result {
        Ok(result) => {
            let numbering = PyDict::new(py);
            for (pos, ch) in result
                .residues(sequence)
                .expect("`result` numbered `sequence`")
            {
                numbering.set_item(pos.to_string(), ch.to_string())?;
            }
            dict.set_item("chain", result.chain.to_string())?;
            dict.set_item("scheme", result.scheme.to_string())?;
            dict.set_item("confidence", result.confidence)?;
            dict.set_item("numbering", numbering)?;
            dict.set_item("query_start", result.query_start)?;
            dict.set_item("query_end", result.query_end)?;
            set_error(&dict, None)?;
        }
        Err(e) => {
            dict.set_item("chain", py.None())?;
            dict.set_item("scheme", py.None())?;
            dict.set_item("confidence", py.None())?;
            dict.set_item("numbering", py.None())?;
            dict.set_item("query_start", py.None())?;
            dict.set_item("query_end", py.None())?;
            set_error(&dict, Some(&e))?;
        }
    }
    Ok(dict)
}

// What `Annotator.segment` returns: the segments, or the error with every segment None
fn segment_dict(
    py: Python<'_>,
    result: crate::Result<SegmentResult, SequenceError>,
) -> PyResult<Bound<'_, PyDict>> {
    let dict = PyDict::new(py);
    match result {
        Ok(s) => {
            for (name, residues) in s.regions() {
                dict.set_item(name, residues)?;
            }
            set_error(&dict, None)?;
        }
        Err(e) => {
            for name in SEGMENT_NAMES {
                dict.set_item(name, py.None())?;
            }
            set_error(&dict, Some(&e))?;
        }
    }
    Ok(dict)
}

#[pymethods]
impl Annotator {
    // python methods
    #[new]
    #[pyo3(signature = (chains, scheme, min_confidence=None))]
    pub fn init(
        chains: Vec<String>,
        scheme: String,
        min_confidence: Option<f32>,
    ) -> PyResult<Self> {
        Annotator::from_names(chains.iter().map(String::as_str), &scheme, min_confidence)
            .map_err(raise)
    }

    #[pyo3(signature = (sequence), name = "number")]
    pub fn _number<'py>(&self, py: Python<'py>, sequence: &str) -> PyResult<Bound<'py, PyDict>> {
        numbering_dict(py, sequence, self.number(sequence))
    }

    /// One `number` result per domain, or a single error result when `sequence` is invalid
    #[pyo3(signature = (sequence), name = "number_domains")]
    pub fn _number_domains<'py>(
        &self,
        py: Python<'py>,
        sequence: &str,
    ) -> PyResult<Bound<'py, PyList>> {
        let dicts = per_domain(self.number_domains(sequence))
            .into_iter()
            .map(|result| numbering_dict(py, sequence, result))
            .collect::<PyResult<Vec<_>>>()?;
        PyList::new(py, dicts)
    }

    #[pyo3(signature = (sequence), name = "segment")]
    pub fn _segment<'py>(&self, py: Python<'py>, sequence: &str) -> PyResult<Bound<'py, PyDict>> {
        segment_dict(py, self.segment(sequence))
    }

    /// One `segment` result per domain, or a single error result when `sequence` is invalid
    #[pyo3(signature = (sequence), name = "segment_domains")]
    pub fn _segment_domains<'py>(
        &self,
        py: Python<'py>,
        sequence: &str,
    ) -> PyResult<Bound<'py, PyList>> {
        let dicts = per_domain(self.segment_domains(sequence))
            .into_iter()
            .map(|result| segment_dict(py, result))
            .collect::<PyResult<Vec<_>>>()?;
        PyList::new(py, dicts)
    }

    pub fn __setstate__(&mut self, state: &Bound<'_, PyBytes>) -> PyResult<()> {
        let annotator: Annotator = from_bytes(state.as_bytes())
            .map_err(|e| PyValueError::new_err(format!("invalid Annotator state: {e}")))?;
        self.matrices = annotator.matrices;
        self.scheme = annotator.scheme;
        self.chains = annotator.chains;
        self.min_confidence = annotator.min_confidence;
        Ok(())
    }

    pub fn __getstate__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        let state = to_allocvec(&self)
            .map_err(|e| PyRuntimeError::new_err(format!("can't pickle Annotator: {e}")))?;
        Ok(PyBytes::new(py, &state))
    }

    pub fn __getnewargs__(&self) -> pyo3::PyResult<(Vec<String>, String)> {
        Ok((
            self.chains
                .clone()
                .iter()
                .map(move |s| s.to_string())
                .collect(),
            self.scheme.to_string().clone(),
        ))
    }
}

/// [`nucleotide::Annotator`] as Python's `_NucleotideAnnotator`, with the arguments that made it, so
/// pickling makes it again from them
#[pyclass(name = "_NucleotideAnnotator", module = "immunum._internal", frozen)]
struct NucleotideAnnotator {
    annotator: nucleotide::Annotator,
    chains: Vec<Chain>,
    scheme: Scheme,
    min_confidence: Option<f32>,
    repair_frameshifts: bool,
    reverse_complement: bool,
}

/// The constructor arguments `__reduce__` gives pickle
type NucleotideAnnotatorArgs = (Vec<String>, String, Option<f32>, bool, bool);

fn strand_name(strand: Strand) -> &'static str {
    match strand {
        Strand::Forward => "forward",
        Strand::Reverse => "reverse",
    }
}

// What `NucleotideAnnotator.number` returns: the numbering, or the error with every other field None
fn nucleotide_numbering_dict(
    py: Python<'_>,
    result: crate::Result<nucleotide::NumberingResult, SequenceError>,
) -> PyResult<Bound<'_, PyDict>> {
    let dict = PyDict::new(py);
    match result {
        Ok(result) => {
            let numbering = PyDict::new(py);
            let codon_spans = PyDict::new(py);
            for ((pos, aa), span) in result.residues().zip(&result.codon_spans) {
                numbering.set_item(pos.to_string(), aa.to_string())?;
                codon_spans.set_item(pos.to_string(), (span.start, span.end))?;
            }
            let frameshifts = PyList::empty(py);
            for frameshift in &result.frameshifts {
                let (kind, length) = match frameshift.kind {
                    FrameshiftKind::Insertion(length) => ("insertion", length),
                    FrameshiftKind::Deletion(length) => ("deletion", length),
                };
                let item = PyDict::new(py);
                item.set_item("position", result.positions[frameshift.idx].to_string())?;
                item.set_item("kind", kind)?;
                item.set_item("length", length)?;
                item.set_item("imputed", frameshift.imputed)?;
                frameshifts.append(item)?;
            }
            dict.set_item("chain", result.chain.to_string())?;
            dict.set_item("scheme", result.scheme.to_string())?;
            dict.set_item("confidence", result.confidence)?;
            dict.set_item("numbering", numbering)?;
            dict.set_item("query_start", result.query_start)?;
            dict.set_item("query_end", result.query_end)?;
            dict.set_item("strand", strand_name(result.strand))?;
            dict.set_item("codon_spans", codon_spans)?;
            dict.set_item("frameshifts", frameshifts)?;
            dict.set_item("translated", result.translated.as_str())?;
            dict.set_item("is_productive", result.is_productive)?;
            set_error(&dict, None)?;
        }
        Err(e) => {
            for field in [
                "chain",
                "scheme",
                "confidence",
                "numbering",
                "query_start",
                "query_end",
                "strand",
                "codon_spans",
                "frameshifts",
                "translated",
                "is_productive",
            ] {
                dict.set_item(field, py.None())?;
            }
            set_error(&dict, Some(&e))?;
        }
    }
    Ok(dict)
}

/// What `NucleotideAnnotator.segment` returns: the bases and the amino acids, both `segment` dicts,
/// and the strand's name
type NucleotideSegments<'py> = (Bound<'py, PyDict>, Bound<'py, PyDict>, Option<&'static str>);

// What `NucleotideAnnotator.segment` returns: `(bases, amino_acids, strand)`, or the error in both
// dicts and strand None
fn nucleotide_segments(
    py: Python<'_>,
    result: crate::Result<(SegmentResult, SegmentResult, Strand), SequenceError>,
) -> PyResult<NucleotideSegments<'_>> {
    Ok(match result {
        Ok((bases, amino_acids, strand)) => (
            segment_dict(py, Ok(bases))?,
            segment_dict(py, Ok(amino_acids))?,
            Some(strand_name(strand)),
        ),
        Err(e) => {
            let failed = segment_dict(py, Err(e))?;
            (failed.copy()?, failed, None)
        }
    })
}

#[pymethods]
impl NucleotideAnnotator {
    #[new]
    #[pyo3(signature = (chains, scheme, min_confidence=None, repair_frameshifts=true, reverse_complement=true))]
    fn new(
        chains: Vec<String>,
        scheme: &str,
        min_confidence: Option<f32>,
        repair_frameshifts: bool,
        reverse_complement: bool,
    ) -> PyResult<Self> {
        let chains = Chain::parse_names(chains.iter().map(String::as_str)).map_err(raise)?;
        let scheme: Scheme = scheme.parse().map_err(raise)?;
        let annotator = nucleotide::Annotator::new(
            &chains,
            scheme,
            repair_frameshifts,
            reverse_complement,
            min_confidence,
        )
        .map_err(raise)?;
        Ok(Self {
            annotator,
            chains,
            scheme,
            min_confidence,
            repair_frameshifts,
            reverse_complement,
        })
    }

    fn number<'py>(&self, py: Python<'py>, sequence: &str) -> PyResult<Bound<'py, PyDict>> {
        nucleotide_numbering_dict(py, self.annotator.number(sequence))
    }

    /// One `number` result per domain, or a single error result when `sequence` is invalid
    fn number_domains<'py>(&self, py: Python<'py>, sequence: &str) -> PyResult<Bound<'py, PyList>> {
        let dicts = per_domain(self.annotator.number_domains(sequence))
            .into_iter()
            .map(|result| nucleotide_numbering_dict(py, result))
            .collect::<PyResult<Vec<_>>>()?;
        PyList::new(py, dicts)
    }

    fn segment<'py>(&self, py: Python<'py>, sequence: &str) -> PyResult<NucleotideSegments<'py>> {
        nucleotide_segments(py, self.annotator.segment(sequence))
    }

    /// One `segment` result per domain, or a single error result when `sequence` is invalid
    fn segment_domains<'py>(
        &self,
        py: Python<'py>,
        sequence: &str,
    ) -> PyResult<Vec<NucleotideSegments<'py>>> {
        per_domain(self.annotator.segment_domains(sequence))
            .into_iter()
            .map(|result| nucleotide_segments(py, result))
            .collect()
    }

    /// The built annotator as bytes, which the Polars plugin reads back
    fn _state<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        let state = to_allocvec(&self.annotator).map_err(|e| {
            PyRuntimeError::new_err(format!("can't serialize NucleotideAnnotator: {e}"))
        })?;
        Ok(PyBytes::new(py, &state))
    }

    /// Pickled as the class and the arguments that made it
    fn __reduce__<'py>(slf: &Bound<'py, Self>) -> (Bound<'py, PyType>, NucleotideAnnotatorArgs) {
        let this = slf.get();
        (
            slf.get_type(),
            (
                this.chains.iter().map(ToString::to_string).collect(),
                this.scheme.to_string(),
                this.min_confidence,
                this.repair_frameshifts,
                this.reverse_complement,
            ),
        )
    }
}

/// Region boundaries as `{region: (start, end)}`, both ends inclusive, keyed by the region names
/// `segment` uses.
#[pyfunction]
fn _regions_for<'py>(py: Python<'py>, scheme: &str, chain: &str) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    for (region, span) in region_spans(scheme, chain).map_err(raise)? {
        dict.set_item(region, span)?;
    }
    Ok(dict)
}

/// Whether `scheme` numbers `chain`
#[pyfunction]
fn _scheme_supports_chain(scheme: &str, chain: &str) -> PyResult<bool> {
    scheme_supports_chain(scheme, chain).map_err(raise)
}

/// The `immunum` command the Python package installs: runs the CLI on `sys.argv` and returns its
/// exit status, which the console script passes to `sys.exit`.
#[cfg(feature = "cli")]
#[pyfunction]
fn _run_cli(py: Python<'_>) -> PyResult<i32> {
    let argv: Vec<std::ffi::OsString> = py.import("sys")?.getattr("argv")?.extract()?;
    // Python acts on Ctrl-C only once control returns to it, which a run in Rust doesn't do until
    // it ends. The default handler stops the command at once, as it stops the native binary.
    let signal = py.import("signal")?;
    signal.call_method1(
        "signal",
        (signal.getattr("SIGINT")?, signal.getattr("SIG_DFL")?),
    )?;
    Ok(py.allow_threads(|| crate::cli::run(argv)))
}

#[pymodule]
fn _internal(py: Python, m: &Bound<PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add("Error", py.get_type::<Error>())?;
    m.add_class::<Annotator>()?;
    m.add_class::<NucleotideAnnotator>()?;
    m.add_function(wrap_pyfunction!(_regions_for, m)?)?;
    m.add_function(wrap_pyfunction!(_scheme_supports_chain, m)?)?;
    #[cfg(feature = "cli")]
    m.add_function(wrap_pyfunction!(_run_cli, m)?)?;
    Ok(())
}
