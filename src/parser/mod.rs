//! `nom`-based parsers for the individual sections of a GBFF file, plus
//! output writers.
//!
//! - [`header`]: `LOCUS` through `COMMENT` -> [`crate::models::Header`].
//! - [`feature`]: one `FEATURES` table entry -> [`crate::models::Feature`].
//! - [`parser`]: ties [`header`] and [`feature`] together into a whole
//!   [`crate::models::GenbankRecord`], parses `ORIGIN`, and extracts the
//!   sequence for an arbitrary set of locations (used for the "extract
//!   feature" API).
//! - [`writer`]: serializes parsed records/headers back out to disk (JSON,
//!   TSV, FASTA).

pub mod header;
pub mod writer;
pub mod feature;
pub mod parser;