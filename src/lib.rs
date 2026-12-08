//! **gbff-toolbox** is a crate for GenBank Flat File (GBFF/`.gb`) parsing.
//!
//! ## Definition
//! The GBFF format is what NCBI's GenBank uses to represent one nucleotide
//! or protein sequence record as plain text: a fixed-order header (`LOCUS`,
//! `DEFINITION`, `ACCESSION`, `VERSION`, optional `DBLINK`/`DBSOURCE`,
//! `KEYWORDS`, `SOURCE`/`ORGANISM`, zero or more `REFERENCE` blocks, an
//! optional `COMMENT`), a `FEATURES` table (genes, CDSs, and other
//! annotated regions, each with a location and `/qualifier` lines), and an
//! optional `ORIGIN` section holding the actual sequence, terminated by
//! `//`.
//!
//! ## Layout
//! - [`api`]: `Result`-based entry points for Rust callers
//!   ([`api::parse_record`], [`api::parse_records`], [`api::parse_header`]),
//!   returning a [`error::GbffError`] with line/column information on
//!   failure.
//! - [`models`]: the plain data structures ([`models::Header`],
//!   [`models::Feature`], [`models::GenbankRecord`], ...) that parsing
//!   produces, each exposed to Python as a `pyclass`.
//! - [`enums`]: small classification enums used by `models`
//!   ([`enums::StrandType`], [`enums::LocationAtomKind`], ...).
//! - [`parser`]: the actual `nom`-based parsers
//!   ([`parser::header`], [`parser::feature`], [`parser::parser`]) and
//!   output writers ([`parser::writer`]).
//! - [`error`]: the error types and the conversion of raw `nom` errors into
//!   readable, located messages.
//!
//! This file is the PyO3 boundary: it wraps the functions above as
//! `#[pyfunction]`s, converts their errors into the exception classes
//! defined in `python/gbff_toolbox/exceptions.py` (`GBFFParseError`,
//! `GBFFWriteError`, ...), and registers everything -- functions and
//! `pyclass` types alike -- on the `_internal` Python extension module. The
//! `gbff_toolbox` Python package (see `python/gbff_toolbox/`) wraps this
//! native module with a friendlier Python-facing API (e.g. `GBFFParser`);
//! nothing here is meant to be imported by Python code directly.

use std::panic::{catch_unwind, AssertUnwindSafe};

use pyo3::exceptions::{PyIndexError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;

pub mod api;
pub mod enums;
pub mod error;
pub mod models;
pub mod parser;

use error::GbffError;

/// Python module holding the exception classes raised from here.
const EXCEPTIONS_MODULE: &str = "gbff_toolbox.exceptions";

/// Instantiates exception class `class_name` from
/// `gbff_toolbox.exceptions` with `message` and keyword arguments
/// `kwargs`. Falls back to a plain `ValueError` if the Python package is
/// not importable (e.g. `_internal` loaded on its own).
fn python_exception(
    py: Python<'_>,
    class_name: &str,
    message: String,
    kwargs: Option<Bound<'_, PyDict>>,
) -> PyErr {
    let build = || -> PyResult<PyErr> {
        let class = py.import(EXCEPTIONS_MODULE)?.getattr(class_name)?;
        let instance = class.call((message.clone(),), kwargs.as_ref())?;
        Ok(PyErr::from_value(instance))
    };
    build().unwrap_or_else(|_| PyValueError::new_err(message.clone()))
}

/// Converts a [`GbffError`] into the matching Python exception, carrying
/// over every structured field (line, column, section, ...) as an
/// attribute.
fn to_py_err(py: Python<'_>, err: GbffError) -> PyErr {
    let message = err.to_string();
    let kwargs = PyDict::new(py);
    let class_name = match &err {
        GbffError::Parse(e) => {
            let fill = || -> PyResult<()> {
                kwargs.set_item("reason", &e.reason)?;
                kwargs.set_item("section", &e.section)?;
                kwargs.set_item("feature", &e.feature)?;
                kwargs.set_item("line", e.line)?;
                kwargs.set_item("column", e.column)?;
                kwargs.set_item("line_text", &e.line_text)?;
                Ok(())
            };
            let _ = fill();
            "GBFFParseError"
        }
        GbffError::Io { path, .. } => {
            let _ = kwargs.set_item("path", path);
            "GBFFWriteError"
        }
        GbffError::UnsupportedFormat { format, supported } => {
            let _ = kwargs.set_item("format", format);
            let _ = kwargs.set_item("supported", supported.clone());
            "GBFFFormatError"
        }
        GbffError::Sequence(_) => "GBFFSequenceError",
        GbffError::Internal(_) => "GBFFError",
    };
    python_exception(py, class_name, message, Some(kwargs))
}

/// Runs `f`, turning a panic inside it into [`GbffError::Internal`] so a
/// bug in the parser surfaces as a Python exception instead of taking the
/// interpreter down.
fn guarded<T>(f: impl FnOnce() -> Result<T, GbffError>) -> Result<T, GbffError> {
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(result) => result,
        Err(payload) => {
            let detail = payload
                .downcast_ref::<&str>()
                .map(|s| s.to_string())
                .or_else(|| payload.downcast_ref::<String>().cloned())
                .unwrap_or_else(|| "unknown panic".to_string());
            Err(GbffError::Internal(format!("the parser panicked ({}); please report this", detail)))
        }
    }
}

fn io_error(path: &str, message: String) -> GbffError {
    GbffError::Io { path: path.to_string(), message }
}

/// Parses just the header (`LOCUS` through `COMMENT`) of a GBFF record,
/// ignoring any `FEATURES`/`ORIGIN` content that follows.
///
/// Useful for a quick metadata scan (e.g. listing accessions/descriptions
/// across many files) without paying for feature/sequence parsing.
///
/// # Errors
/// Raises `GBFFParseError` if the header fails to parse (see
/// [`parser::header::parse_header`] for what's required vs. optional).
#[pyfunction]
fn parse_raw(py: Python<'_>, content: &str) -> PyResult<models::Header> {
    guarded(|| api::parse_header(content)).map_err(|e| to_py_err(py, e))
}

/// Parses a whole GBFF record (header, features, and optionally the
/// sequence) into a [`models::GenbankRecord`].
///
/// Set `seq_parse` to `false` to skip the `ORIGIN` section entirely
/// (leaving `GenbankRecord.origin` as `None`) when only header/feature data
/// is needed -- meaningfully cheaper for large sequences.
///
/// Only the first record is parsed; use [`parse_records`] for multi-record
/// files.
///
/// # Errors
/// Raises `GBFFParseError` if the header or any feature fails to parse.
#[pyfunction]
fn parse_record(py: Python<'_>, content: &str, seq_parse: bool) -> PyResult<models::GenbankRecord> {
    guarded(|| api::parse_record(content, seq_parse)).map_err(|e| to_py_err(py, e))
}

/// Parses every record of a multi-record GBFF file, in file order (see
/// [`api::parse_records`]).
///
/// # Errors
/// Raises `GBFFParseError` for the first record that fails to parse.
#[pyfunction]
fn parse_records(py: Python<'_>, content: &str, seq_parse: bool) -> PyResult<Vec<models::GenbankRecord>> {
    guarded(|| api::parse_records(content, seq_parse)).map_err(|e| to_py_err(py, e))
}

/// Writes a previously-parsed [`models::Header`] to `path`.
///
/// `format` is case-insensitive; supported values are `"json"` (pretty-printed)
/// and `"tsv"` (a flattened summary -- see
/// [`parser::writer::save_header_tsv`] for what gets collapsed).
///
/// # Errors
/// Raises `GBFFFormatError` if `format` isn't recognized, or
/// `GBFFWriteError` if writing to `path` fails (e.g. permissions, missing
/// parent directory).
#[pyfunction]
fn save_header(py: Python<'_>, header: PyRef<'_, models::Header>, path: String, format: String) -> PyResult<()> {
    let result = match format.to_lowercase().as_str() {
        "json" => parser::writer::save_header_json(&header, &path).map_err(|e| io_error(&path, e)),
        "tsv" => parser::writer::save_header_tsv(&header, &path).map_err(|e| io_error(&path, e)),
        _ => Err(GbffError::UnsupportedFormat { format, supported: vec!["json", "tsv"] }),
    };
    result.map_err(|e| to_py_err(py, e))
}

/// Writes a previously-parsed [`models::GenbankRecord`] to `path`.
///
/// `format` is case-insensitive; only `"json"` is currently supported
/// (compact, not pretty-printed -- see
/// [`parser::writer::save_genbank_record_json`]).
///
/// # Errors
/// Raises `GBFFFormatError` if `format` isn't recognized, or
/// `GBFFWriteError` if writing to `path` fails.
#[pyfunction]
fn save_record(py: Python<'_>, record: PyRef<'_, models::GenbankRecord>, path: String, format: String) -> PyResult<()> {
    let result = match format.to_lowercase().as_str() {
        "json" => parser::writer::save_genbank_record_json(&record, &path).map_err(|e| io_error(&path, e)),
        _ => Err(GbffError::UnsupportedFormat { format, supported: vec!["json"] }),
    };
    result.map_err(|e| to_py_err(py, e))
}

/// Extracts and assembles the sequence covered by `locations` out of
/// `origin`, reverse-complementing any `complement(...)`-wrapped parts and
/// concatenating them in the correct order (see
/// [`parser::parser::parse_selected_region`] for the full assembly rules,
/// including the trans-spliced/mixed-strand case).
///
/// This is what backs the "extract feature" and "extract multiple
/// features" API endpoints: `locations` is typically a single feature's
/// `Feature.location` list, and `origin` the record's full sequence.
/// Never raises: returns an empty string if `locations` is empty, and a
/// part that falls outside `origin`'s bounds contributes no bases (the
/// other parts are still assembled). `Between` (`n^m`) and `Within`
/// (`n.m`) atoms and atoms pointing into another record contribute no
/// bases either.
#[pyfunction]
fn parse_selected_feature_region(origin: &str, locations: Vec<PyRef<'_, models::Location>>) -> String {
    let owned: Vec<models::Location> = locations.iter().map(|l| (**l).clone()).collect();
    parser::parser::parse_selected_region(origin, &owned)
}

/// Writes an already-extracted sequence to `path` as a single-entry FASTA
/// file, using `header_name` verbatim as the `>` header.
///
/// Pairs with [`parse_selected_feature_region`]: call that first to get
/// `seq`, then this to persist it. Does not sanitize or validate
/// `header_name` -- callers are expected to have already made it
/// filesystem/FASTA-safe.
///
/// # Errors
/// Raises `GBFFWriteError` if writing to `path` fails.
#[pyfunction]
fn save_selected_fasta(
    py: Python<'_>,
    header_name: String,
    seq: String,
    path: String
) -> PyResult<()> {
    parser::writer::save_feature_location_as_fasta(&header_name, &seq, &path)
        .map_err(|e| to_py_err(py, io_error(&path, e)))
}

/// Builds the NCBI-style FASTA definition line for feature
/// `feature_index` of `record` (see [`parser::writer::ncbi_fasta_header`]).
/// With `protein=True` the line describes the CDS translation (`_prot_`
/// identifier) instead of the nucleotide sequence.
///
/// # Errors
/// Raises `IndexError` if `feature_index` is out of range.
#[pyfunction]
#[pyo3(signature = (record, feature_index, protein = false))]
fn ncbi_fasta_header(record: PyRef<'_, models::GenbankRecord>, feature_index: usize, protein: bool) -> PyResult<String> {
    let kind = if protein {
        parser::writer::FastaSequenceKind::Protein
    } else {
        parser::writer::FastaSequenceKind::Nucleotide
    };
    parser::writer::ncbi_fasta_header(&record, feature_index, kind).ok_or_else(|| {
        PyIndexError::new_err(format!(
            "feature_index {} is out of range (record has {} features)",
            feature_index,
            record.features.len()
        ))
    })
}

/// Formats one FASTA record, wrapping the sequence at `line_width`
/// characters (`0` = no wrapping); see [`parser::writer::format_fasta`].
#[pyfunction]
#[pyo3(signature = (header, sequence, line_width = 70))]
fn format_fasta(header: &str, sequence: &str, line_width: usize) -> String {
    parser::writer::format_fasta(header, sequence, line_width)
}

/// Rebuilds the INSDC location string of a feature's location list (see
/// [`parser::writer::location_to_string`]).
#[pyfunction]
fn location_to_string(locations: Vec<PyRef<'_, models::Location>>) -> String {
    let owned: Vec<models::Location> = locations.iter().map(|l| (**l).clone()).collect();
    parser::writer::location_to_string(&owned)
}

/// Registers this crate's Python-facing functions and `pyclass` types on
/// the `_internal` native extension module (imported by the `gbff_toolbox`
/// Python package -- see `python/gbff_toolbox/`, not meant to be imported
/// directly).
#[pymodule]
#[pyo3(name = "_internal")]
fn gbff_toolbox(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(parse_raw, m)?)?;
    m.add_function(wrap_pyfunction!(save_header, m)?)?;
    m.add_function(wrap_pyfunction!(parse_record, m)?)?;
    m.add_function(wrap_pyfunction!(parse_records, m)?)?;
    m.add_function(wrap_pyfunction!(save_record, m)?)?;
    m.add_function(wrap_pyfunction!(parse_selected_feature_region, m)?)?;
    m.add_function(wrap_pyfunction!(save_selected_fasta, m)?)?;
    m.add_function(wrap_pyfunction!(ncbi_fasta_header, m)?)?;
    m.add_function(wrap_pyfunction!(format_fasta, m)?)?;
    m.add_function(wrap_pyfunction!(location_to_string, m)?)?;
    m.add_class::<models::Locus>()?;
    m.add_class::<models::Source>()?;
    m.add_class::<models::Reference>()?;
    m.add_class::<models::Header>()?;
    m.add_class::<models::Location>()?;
    m.add_class::<models::GenbankRecord>()?;
    m.add_class::<models::Feature>()?;
    m.add_class::<models::Qualifier>()?;
    m.add_class::<enums::StrandType>()?;
    m.add_class::<enums::StrandQual>()?;
    m.add_class::<enums::LocationAtomKind>()?;
    m.add_class::<enums::LocationGroupKind>()?;

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn guarded_turns_panics_into_internal_errors() {
        let err = guarded::<()>(|| panic!("boom")).unwrap_err();
        assert!(matches!(err, GbffError::Internal(ref m) if m.contains("boom")));
        let err = guarded::<()>(|| panic!("{}", String::from("owned"))).unwrap_err();
        assert!(err.to_string().contains("owned"));
        assert_eq!(guarded(|| Ok::<_, GbffError>(5)).unwrap(), 5);
    }

    #[test]
    fn io_error_keeps_path() {
        assert_eq!(
            io_error("/x/y.json", "denied".into()),
            GbffError::Io { path: "/x/y.json".into(), message: "denied".into() }
        );
    }
}
