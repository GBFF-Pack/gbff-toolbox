use pyo3::prelude::*;
use serde::{Deserialize, Serialize};

#[derive(Debug, Serialize, Deserialize, Clone, Copy, PartialEq, Eq)]
#[pyclass(eq, eq_int)]
pub enum StrandType {
    #[pyo3(name = "original")]
    Original,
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

#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass(eq, eq_int)]
pub enum LocationAtomKind {
    #[pyo3(name = "range")]
    Range,      // n..m
    #[pyo3(name = "single")]
    Single,     // n
    #[pyo3(name = "between")]
    Between,    // n^m
    #[pyo3(name = "within")]
    Within,     // n.m
}

#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass(eq, eq_int)]
pub enum LocationGroupKind {
    #[pyo3(name = "single")]
    Single,
    #[pyo3(name = "join")]
    Join,
    #[pyo3(name = "order")]
    Order,
}