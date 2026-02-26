use pyo3::prelude::*;
use serde::{Deserialize, Serialize};

#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct Locus {
    #[pyo3(get)]
    pub name: String,
    #[pyo3(get)]
    pub length: u64,
    #[pyo3(get)]
    pub unit: String,
    #[pyo3(get)]
    pub molecule_type: String,
    #[pyo3(get)]
    pub topology: String,
    #[pyo3(get)]
    pub division: String,
    #[pyo3(get)]
    pub date: String,
}
