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
//! - [`models`]: the plain data structures ([`models::Header`],
//!   [`models::Feature`], [`models::GenbankRecord`], ...) that parsing
//!   produces, each exposed to Python as a `pyclass`.
//! - [`enums`]: small classification enums used by `models`
//!   ([`enums::StrandType`], [`enums::LocationAtomKind`], ...).
//! - [`parser`]: the actual `nom`-based parsers
//!   ([`parser::header`], [`parser::feature`], [`parser::parser`]) and
//!   output writers ([`parser::writer`]).
//!
//! This file is the PyO3 boundary: it wraps the pure-Rust parsing/writing
//! functions from [`parser`] as `#[pyfunction]`s, converts their `Result`s
//! into `PyResult`s (mapping any error to `PyValueError`), and registers
//! everything -- functions and `pyclass` types alike -- on the `_internal`
//! Python extension module. The `gbff_toolbox` Python package (see
//! `python/gbff_toolbox/`) wraps this native module with a friendlier
//! Python-facing API (e.g. `GBFFParser`); nothing here is meant to be
//! imported by Python code directly.

use pyo3::prelude::*;
use pyo3::exceptions::PyValueError;

pub mod models;
pub mod parser;
pub mod enums;

/// Parses just the header (`LOCUS` through `COMMENT`) of a GBFF record,
/// ignoring any `FEATURES`/`ORIGIN` content that follows.
///
/// Useful for a quick metadata scan (e.g. listing accessions/descriptions
/// across many files) without paying for feature/sequence parsing.
///
/// # Errors
/// Raises `ValueError` if the header fails to parse (see
/// [`parser::header::parse_header`] for what's required vs. optional).
#[pyfunction]
fn parse_raw(content: String) -> PyResult<models::Header> {
    match parser::header::parse_header(&content) {
        Ok((_remaining, header)) => Ok(header),
        Err(e) => Err(PyValueError::new_err(format!("Failed to parse HEADER: {:?}", e))),
    }
}

/// Parses a whole GBFF record (header, features, and optionally the
/// sequence) into a [`models::GenbankRecord`].
///
/// Set `seq_parse` to `false` to skip the `ORIGIN` section entirely
/// (leaving `GenbankRecord.origin` as `None`) when only header/feature data
/// is needed -- meaningfully cheaper for large sequences.
///
/// Only parses a single record; a multi-record file needs to be split on
/// `//` by the caller first (see
/// [`parser::parser::parse_genbank_record`]).
///
/// # Errors
/// Raises `ValueError` if the header or any feature fails to parse.
#[pyfunction]
fn parse_record(content: String, seq_parse: bool) -> PyResult<models::GenbankRecord> {
    match parser::parser::parse_genbank_record(&content, seq_parse) {
        Ok((_remaining, record)) => Ok(record),
        Err(e) => Err(PyValueError::new_err(format!("Failed to parse RECORD: {:?}", e))),
    }
}

/// Writes a previously-parsed [`models::Header`] to `path`.
///
/// `format` is case-insensitive; supported values are `"json"` (pretty-printed)
/// and `"tsv"` (a flattened summary -- see
/// [`parser::writer::save_header_tsv`] for what gets collapsed).
///
/// # Errors
/// Raises `ValueError` if `format` isn't recognized, or if writing to
/// `path` fails (e.g. permissions, missing parent directory).
#[pyfunction]
fn save_header(header: models::Header, path: String, format: String) -> PyResult<()> {
    let result = match format.to_lowercase().as_str() { 
        "json" => parser::writer::save_header_json(&header, &path),
        "tsv" => parser::writer::save_header_tsv(&header, &path),
        other => Err(format!("Unsupported format: {}. Supported formats are 'json' and 'tsv'.", other)),
    };
    result.map_err(|e| PyValueError::new_err(e))
}

/// Writes a previously-parsed [`models::GenbankRecord`] to `path`.
///
/// `format` is case-insensitive; only `"json"` is currently supported
/// (compact, not pretty-printed -- see
/// [`parser::writer::save_genbank_record_json`]).
///
/// # Errors
/// Raises `ValueError` if `format` isn't recognized, or if writing to
/// `path` fails.
#[pyfunction]
fn save_record(record: models::GenbankRecord, path: String, format: String) -> PyResult<()> {
    let result = match format.to_lowercase().as_str() {
        "json" => parser::writer::save_genbank_record_json(&record, &path),
        other => Err(format!("Unsupported format: {}. Supported formats are 'json'.", other)),
    };
    result.map_err(|e| PyValueError::new_err(e))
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
/// Returns an empty string (rather than raising) if `locations` is empty
/// or a location falls outside `origin`'s bounds.
#[pyfunction]
fn parse_selected_feature_region(origin: String, locations: Vec<models::Location>) -> String {
        parser::parser::parse_selected_region(&origin, &locations)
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
/// Raises `ValueError` if writing to `path` fails.
#[pyfunction]
fn save_selected_fasta(
    header_name: String,
    seq: String,
    path: String
) -> PyResult<()> {
    parser::writer::save_feature_location_as_fasta(&header_name, &seq, &path)
        .map_err(|e| PyValueError::new_err(e))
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
    m.add_function(wrap_pyfunction!(save_record, m)?)?;
    m.add_function(wrap_pyfunction!(parse_selected_feature_region, m)?)?;
    m.add_function(wrap_pyfunction!(save_selected_fasta, m)?)?;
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
