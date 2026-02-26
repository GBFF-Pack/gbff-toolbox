use pyo3::prelude::*;
use pyo3::exceptions::PyValueError;

mod models;
mod parser;

#[pyfunction]
fn parse_raw(_content: String) -> PyResult<models::Locus> {
    match parser::header::parse_locus(&_content) {
        Ok((_remaining, locus)) => Ok(locus),
        Err(e) => Err(PyValueError::new_err(format!("Failed to parse LOCUS: {:?}", e))),
    }
}

#[pymodule]
#[pyo3(name = "_internal")]
fn gbff_toolbox(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(parse_raw, m)?)?;
    m.add_class::<models::Locus>()?;
    Ok(())
}

