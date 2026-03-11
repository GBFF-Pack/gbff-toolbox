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

#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct Source{
    #[pyo3(get)]
    pub name: String,
    #[pyo3(get)]
    pub organism: String,
    #[pyo3(get)]
    pub organism_taxonomy: Vec<String>,
}

#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct Reference{
    #[pyo3(get)]
    pub number: u32,
    #[pyo3(get)]
    pub range: String,
    #[pyo3(get)]
    pub authors: Vec<String>,
    #[pyo3(get)]
    pub title: String,
    #[pyo3(get)]
    pub journal: String,
    #[pyo3(get)]
    pub pubmed: Option<String>,
}



#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct Header{
    #[pyo3(get)]
    pub locus: Locus,
    #[pyo3(get)]
    pub description: String,
    #[pyo3(get)]
    pub accession: Vec<String>,
    #[pyo3(get)]
    pub version: String,
    #[pyo3(get)]
    pub datasource: Option<String>,
    #[pyo3(get)]
    pub keywords: Vec<String>,
    #[pyo3(get)]
    pub source: Source,
    #[pyo3(get)]
    pub references: Vec<Reference>,
    #[pyo3(get)]
    pub comment: Option<String>,

}
