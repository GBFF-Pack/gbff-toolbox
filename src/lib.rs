use pyo3::prelude::*;
use pyo3::exceptions::PyValueError;

mod models;
mod parser;

#[pyfunction]
fn parse_raw(content: String) -> PyResult<models::Header> {
    match parser::header::parse_header(&content) {
        Ok((_remaining, header)) => Ok(header),
        Err(e) => Err(PyValueError::new_err(format!("Failed to parse HEADER: {:?}", e))),
    }
}

#[pymodule]
#[pyo3(name = "_internal")]
fn gbff_toolbox(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(parse_raw, m)?)?;
    m.add_class::<models::Locus>()?;
    m.add_class::<models::Source>()?;
    m.add_class::<models::Reference>()?;
    m.add_class::<models::Header>()?;

    Ok(())
}

