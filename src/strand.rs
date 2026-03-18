use pyo3::prelude::*;
use serde::{Deserialize, Serialize};

#[derive(Debug, Serialize, Deserialize, Clone, Copy, PartialEq, Eq)]
#[pyclass(eq, eq_int)]
pub enum StrandType {
    #[pyo3(name = "complete")]
    Complete,
    #[pyo3(name = "complementary")]
    Complementary,
}


#[derive(Debug, Serialize, Deserialize, Clone, Copy, PartialEq, Eq)]
#[pyclass(eq, eq_int)]
pub enum StrandQual{
    #[pyo3(name = "complete")]
    Complete,
    #[pyo3(name = "partial5")]
    Partial5,
    #[pyo3(name = "partial3")]
    Partial3,
    #[pyo3(name = "partial")]
    Partial
}