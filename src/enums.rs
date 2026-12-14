//! Small, `Copy`-able classification enums used throughout [`crate::models`].
//!
//! Every enum here is exposed to Python as a `pyclass` (`eq, eq_int`), so
//! Python code can compare instances with `==` and treat them like C-style
//! enums (e.g. `gbff_toolbox.StrandType.mixed`). The `#[pyo3(name = "...")]`
//! attribute on each variant sets the lowercase name Python sees; it has no
//! effect on `serde` (de)serialization, which uses the Rust variant name
//! (`Original`, `Complementary`, `Mixed`, ...) unless noted otherwise.

use pyo3::prelude::*;
use serde::{Deserialize, Serialize};

/// Which strand a location (or, once aggregated, a whole [`crate::models::Feature`])
/// lives on.
///
/// A single [`crate::models::Location`] is always either [`StrandType::Original`]
/// or [`StrandType::Complementary`] -- it comes directly from whether that
/// location was wrapped in `complement(...)` in the GBFF source. [`StrandType::Mixed`]
/// only ever appears at the *feature* level: it's produced by
/// `crate::parser::feature::classify_strand` when a feature's `join(...)`
/// combines locations from both strands (e.g. a trans-spliced gene such as
/// chloroplast `rps12`, whose exons live on opposite strands).
#[derive(Debug, Serialize, Deserialize, Clone, Copy, PartialEq, Eq)]
#[pyclass(eq, eq_int)]
pub enum StrandType {
    /// The location/feature is on the strand as written in the GBFF file
    /// (i.e. not wrapped in `complement(...)`).
    #[pyo3(name = "original")]
    Original,
    /// The location/feature was wrapped in `complement(...)` in the GBFF
    /// source, so its sequence is the reverse complement of the referenced
    /// range.
    #[pyo3(name = "complementary")]
    Complementary,
    /// Feature-level only: a `join(...)` whose parts aren't all on the same
    /// strand (some `complement(...)`-wrapped, some not).
    #[pyo3(name = "mixed")]
    Mixed
}


/// Whether a location's endpoints are exact or partial (truncated), based on
/// the presence of `<`/`>` markers in the GBFF location string
/// (e.g. `<1..206`, `123..>456`).
#[derive(Debug, Serialize, Deserialize, Clone, Copy, PartialEq, Eq)]
#[pyclass(eq, eq_int)]
pub enum StrandQual{
    /// Neither coordinate is marked partial (no `<` or `>`).
    #[pyo3(name = "complete")]
    Complete,
    /// The lower coordinate is partial (`<`), e.g. `<123..456`.
    #[pyo3(name = "partial_start")]
    PartialStart,
    /// The upper coordinate is partial (`>`), e.g. `123..>456`
    #[pyo3(name = "partial_end")]
    PartialEnd,
    /// Both coordinates are partial, e.g. `<123..>456`.
    #[pyo3(name = "partial")]
    Partial
}

/// The syntactic shape of a single location atom, as written in the GBFF
/// location grammar. Mirrors the four forms GenBank allows for one
/// coordinate span.
#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass(eq, eq_int)]
pub enum LocationAtomKind {
    /// A span, `n..m`.
    #[pyo3(name = "range")]
    Range,      // n..m
    /// A single base, `n`.
    #[pyo3(name = "single")]
    Single,     // n
    /// A site *between* two adjacent bases, `n^m` (used for things like
    /// insertion points; `start`/`end` are stored as written, `n` and `m`,
    /// normally `m = n + 1`).
    #[pyo3(name = "between")]
    Between,    // n^m
    /// A single base known to lie somewhere within a range, `n.m`.
    #[pyo3(name = "within")]
    Within,     // n.m
}

/// Whether a feature's [`crate::models::Location`] list is a single atom, or
/// came from a `join(...)`/`order(...)` wrapper grouping several atoms
/// together. All [`crate::models::Location`] entries belonging to the same
/// `join(...)`/`order(...)` share this kind.
#[derive(Debug, Serialize, Clone, PartialEq)]
#[pyclass(eq, eq_int)]
pub enum LocationGroupKind {
    /// Not part of a `join(...)`/`order(...)` -- just one location atom.
    #[pyo3(name = "single")]
    Single,
    /// One part of a `join(...)` group -- parts are meant to be concatenated
    /// into a single contiguous sequence (see
    /// `crate::parser::parser::parse_selected_region`).
    #[pyo3(name = "join")]
    Join,
    /// One part of an `order(...)` group -- parts are related but, unlike
    /// `join`, are not necessarily meant to be concatenated. Parts of a
    /// `bond(...)` location (protein records) are grouped the same way.
    #[pyo3(name = "order")]
    Order,
}
