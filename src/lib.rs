//! **gbff-toolbox** is a crate for Genbank Fast File parsing
//!
//! ## Definition
//! The


use pyo3::prelude::*;
use pyo3::exceptions::PyValueError;

pub mod models;
pub mod parser;
pub mod enums;

#[pyfunction]
fn parse_raw(content: String) -> PyResult<models::Header> {
    match parser::header::parse_header(&content) {
        Ok((_remaining, header)) => Ok(header),
        Err(e) => Err(PyValueError::new_err(format!("Failed to parse HEADER: {:?}", e))),
    }
}

#[pyfunction]
fn parse_record(content: String, seq_parse: bool) -> PyResult<models::GenbankRecord> {
    match parser::parser::parse_genbank_record(&content, seq_parse) {
        Ok((_remaining, record)) => Ok(record),
        Err(e) => Err(PyValueError::new_err(format!("Failed to parse RECORD: {:?}", e))),
    }
}

#[pyfunction]
fn save_header(header: models::Header, path: String, format: String) -> PyResult<()> {
    let result = match format.to_lowercase().as_str() { 
        "json" => parser::writer::save_header_json(&header, &path),
        "tsv" => parser::writer::save_header_tsv(&header, &path),
        other => Err(format!("Unsupported format: {}. Supported formats are 'json' and 'tsv'.", other)),
    };
    result.map_err(|e| PyValueError::new_err(e))
}

#[pyfunction]
fn save_record(record: models::GenbankRecord, path: String, format: String) -> PyResult<()> {
    let result = match format.to_lowercase().as_str() {
        "json" => parser::writer::save_genbank_record_json(&record, &path),
        other => Err(format!("Unsupported format: {}. Supported formats are 'json'.", other)),
    };
    result.map_err(|e| PyValueError::new_err(e))
}

#[pyfunction]
fn parse_selected_feature_region(origin: String, locations: Vec<models::Location>) -> String {
        parser::parser::parse_selected_region(&origin, &locations)
}

#[pyfunction]
fn save_selected_fasta(
    header_name: String,
    seq: String,
    path: String
) -> PyResult<()> {
    parser::writer::save_feature_location_as_fasta(&header_name, &seq, &path)
        .map_err(|e| PyValueError::new_err(e))
}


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

