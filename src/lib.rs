use pyo3::prelude::*;

/// Formats the sum of two numbers as string.
#[pyfunction]
fn parse_raw(_content: String) -> PyResult<String> {
    Ok("Dummy implementation".to_string())
}

/// A Python module implemented in Rust.
#[pymodule]
#[pyo3(name = "_internal")]
fn gbff_toolbox(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(parse_raw, m)?)?;
    Ok(())
}

