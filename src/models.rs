//! Plain data structures produced by [`crate::parser`] and returned to Python
//! as `pyclass` instances.
//!
//! These mirror the sections of a GenBank flat file (LOCUS/DEFINITION/...
//! header fields, the `FEATURES` table, and the `ORIGIN` sequence) fairly
//! literally, so the shape here should read alongside a GBFF file without
//! much translation. Every struct derives `Serialize` so a whole
//! [`GenbankRecord`] (or just a [`Header`]) can be written out as JSON via
//! [`crate::parser::writer`] without any bespoke serialization code.
//!
//! All fields are exposed read-only to Python via `#[pyo3(get)]`.

use pyo3::prelude::*;
use serde::Serialize;
use crate::enums;

/// The parsed `LOCUS` line: name, sequence length, molecule type, topology,
/// GenBank division, and last-modified date.
#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct Locus {
    /// Locus/entry name (first token after `LOCUS`).
    #[pyo3(get)]
    pub name: String,
    /// Sequence length, in `unit`s (almost always base pairs).
    #[pyo3(get)]
    pub length: u64,
    /// Length unit as written in the file, e.g. `"bp"`.
    #[pyo3(get)]
    pub unit: String,
    /// Molecule type, e.g. `"DNA"`, `"mRNA"`.
    #[pyo3(get)]
    pub molecule_type: String,
    /// Topology, e.g. `"linear"` or `"circular"`.
    #[pyo3(get)]
    pub topology: String,
    /// GenBank division code, e.g. `"PLN"`, `"BCT"`.
    #[pyo3(get)]
    pub division: String,
    /// Last-modified date as written in the file (not parsed into a date type).
    #[pyo3(get)]
    pub date: String,
}
/// The parsed `SOURCE`/`ORGANISM` block.
#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct Source{
    /// Free-text organism/source description from the `SOURCE` line.
    #[pyo3(get)]
    pub name: String,
    /// Organism name from the `ORGANISM` line (usually the binomial name).
    #[pyo3(get)]
    pub organism: String,
    /// Full taxonomic lineage, split on `;` from the lines following
    /// `ORGANISM` (root-to-species order, as written in the file).
    #[pyo3(get)]
    pub organism_taxonomy: Vec<String>,
}

/// One `REFERENCE` block (a citation) from the header.
#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct Reference{
    /// Reference number as listed in the file (e.g. `1` in `REFERENCE   1  (bases 1 to 1234)`).
    #[pyo3(get)]
    pub number: u32,
    /// The base range this reference covers, e.g. `"(bases 1 to 1234)"`
    /// (empty string if the file didn't include one).
    #[pyo3(get)]
    pub range: String,
    /// `AUTHORS` (or `CONSRTM`) line, whitespace-normalized.
    #[pyo3(get)]
    pub authors: String,
    /// `TITLE` line, whitespace-normalized.
    #[pyo3(get)]
    pub title: String,
    /// `JOURNAL` line, whitespace-normalized.
    #[pyo3(get)]
    pub journal: String,
    /// `PUBMED` id, if present.
    #[pyo3(get)]
    pub pubmed: Option<String>,
    /// `REMARK` text, if present, whitespace-normalized.
    #[pyo3(get)]
    pub remark: Option<String>,
}



/// The whole GenBank header: everything from `LOCUS` up to (but not
/// including) `FEATURES`.
#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct Header{
    /// Parsed `LOCUS` line.
    #[pyo3(get)]
    pub locus: Locus,
    /// `DEFINITION` line, whitespace-normalized. Commonly used as the
    /// record's display title.
    #[pyo3(get)]
    pub description: String,
    /// `ACCESSION` line, split on whitespace (primary accession first,
    /// followed by any secondary accessions).
    #[pyo3(get)]
    pub accession: Vec<String>,
    /// `VERSION` line, verbatim.
    #[pyo3(get)]
    pub version: String,
    /// `DBLINK` entries (one per line under `DBLINK`), if the file has any.
    #[pyo3(get)]
    pub dblink: Option<Vec<String>>,
    /// `DBSOURCE` line, if present (mainly seen on RefSeq protein records).
    #[pyo3(get)]
    pub datasource: Option<String>,
    /// `KEYWORDS` line, split on `;` (empty vec if the file has just `.`).
    #[pyo3(get)]
    pub keywords: Vec<String>,
    /// Parsed `SOURCE`/`ORGANISM` block.
    #[pyo3(get)]
    pub source: Source,
    /// All `REFERENCE` blocks, in file order.
    #[pyo3(get)]
    pub references: Vec<Reference>,
    /// `COMMENT` block, if present, whitespace-normalized.
    #[pyo3(get)]
    pub comment: Option<String>,

}

/// A single `/key=value` feature qualifier line.
#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct Qualifier{
    /// Qualifier name (without the leading `/`), e.g. `"gene"`, `"locus_tag"`.
    #[pyo3(get)]
    pub key: String,
    /// Qualifier value, with surrounding quotes stripped and multi-line
    /// values joined. `None` for flag-style qualifiers with no `=value`
    /// (e.g. `/trans_splicing`, `/pseudo`).
    #[pyo3(get)]
    pub value: Option<String>,
}

/// One entry in the `FEATURES` table (a gene, CDS, tRNA, source range, ...).
#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct Feature{
    /// Feature key, e.g. `"gene"`, `"CDS"`, `"source"`.
    #[pyo3(get)]
    pub key: String,
    /// The feature's location, as one or more atoms. A simple location
    /// (`123..456`) is a single-element vec; a `join(...)`/`order(...)`
    /// location has one element per part, all sharing the same
    /// [`enums::LocationGroupKind`]. Parts are stored in assembly order:
    /// the order written, except that the parts inside a `complement(...)`
    /// are reversed (`complement(join(1..10,20..30))` is stored as
    /// `20..30, 1..10`).
    #[pyo3(get)]
    pub location: Vec<Location>,
    /// All `/key=value` qualifiers attached to this feature, in file order.
    #[pyo3(get)]
    pub qualifiers: Vec<Qualifier>,
    /// This feature's overall strand, derived from `location` by
    /// `crate::parser::feature::classify_strand`: [`enums::StrandType::Original`]
    /// or [`enums::StrandType::Complementary`] if every location part agrees,
    /// [`enums::StrandType::Mixed`] if a `join(...)` spans both strands (e.g.
    /// a trans-spliced gene).
    #[pyo3(get)]
    pub strand_type: enums::StrandType,
}

/// A single location atom -- one coordinate span (or point) making up a
/// feature's location, with its own strand and completeness.
#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct Location{
    /// 1-based start coordinate (inclusive). For [`enums::LocationAtomKind::Single`]
    /// this equals `end`.
    #[pyo3(get)]
    pub start: u64,
    /// 1-based end coordinate (inclusive).
    #[pyo3(get)]
    pub end: u64,
    /// Which of the four GBFF location syntaxes this atom used
    /// (`n..m`, `n`, `n^m`, or `n.m`).
    #[pyo3(get)]
    pub location_atom_kind: enums::LocationAtomKind,
    /// Whether this atom stood alone or was one part of a `join(...)`/`order(...)`.
    #[pyo3(get)]
    pub location_group_kind: enums::LocationGroupKind,
    /// Whether this specific atom was wrapped in `complement(...)`. Note
    /// this is *per-atom*; see [`Feature::strand_type`] for the
    /// feature-level aggregate.
    #[pyo3(get)]
    pub strand_type: enums::StrandType,
    /// Whether this atom's endpoints were marked partial (`<`/`>`) in the source.
    #[pyo3(get)]
    pub strand_qual: enums::StrandQual,
    /// For an atom that refers to *another* record (`AL121804.2:41..610`
    /// inside a multi-entry `join(...)`), that record's accession.version;
    /// `None` for ordinary atoms. Such atoms have no bases in this record's
    /// `origin`, so sequence extraction skips them. Omitted from JSON when
    /// `None`.
    #[pyo3(get)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub remote: Option<String>,
}

/// A fully parsed GenBank record: header, feature table, and (optionally)
/// the raw sequence. This is the top-level type returned by
/// `parse_record`/`GBFFParser.parse_record_string`.
#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass]
pub struct GenbankRecord{
    /// Everything from `LOCUS` through the line before `FEATURES`.
    #[pyo3(get)]
    pub header: Header,
    /// All entries from the `FEATURES` table, in file order.
    #[pyo3(get)]
    pub features: Vec<Feature>,
    /// The `ORIGIN` sequence, concatenated and uppercased with line numbers
    /// and whitespace stripped. `None` if the caller parsed with
    /// `seq_parse=False` or the file has no `ORIGIN` section.
    #[pyo3(get)]
    pub origin: Option<String>, // For now
}
