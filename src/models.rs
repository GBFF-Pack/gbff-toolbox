use pyo3::prelude::*;
use serde::{Deserialize, Serialize};
use crate::enums;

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
    pub authors: String,
    #[pyo3(get)]
    pub title: String,
    #[pyo3(get)]
    pub journal: String,
    #[pyo3(get)]
    pub pubmed: Option<String>,
    #[pyo3(get)]
    pub remark: Option<String>,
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
    pub dblink: Option<Vec<String>>,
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

#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct Qualifier{
    #[pyo3(get)]
    pub key: String,
    #[pyo3(get)]
    pub value: Option<String>,
}

#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct Feature{
    #[pyo3(get)]
    pub key: String,
    #[pyo3(get)]
    pub location: Vec<Location>,
    #[pyo3(get)]
    pub qualifiers: Vec<Qualifier>,
}

#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct Location{
    #[pyo3(get)]
    pub start: u64,
    #[pyo3(get)]
    pub end: u64,
    #[pyo3(get)]
    pub location_atom_kind: enums::LocationAtomKind,
    #[pyo3(get)]
    pub location_group_kind: enums::LocationGroupKind,
    #[pyo3(get)]
    pub strand_type: enums::StrandType,
    #[pyo3(get)]
    pub strand_qual: enums::StrandQual,
}

#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct GenbankRecord{
    #[pyo3(get)]
    pub header: Header,
    #[pyo3(get)]
    pub features: Vec<Feature>,
    #[pyo3(get)]
    pub origin: Option<String>, // For now
}