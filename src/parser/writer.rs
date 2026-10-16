//! Serializes parsed [`crate::models`] types out to disk, in the formats the
//! Python-facing API supports (`save_header`, `save_record`,
//! `save_selected_fasta` in `lib.rs`).
//!
//! Every function here takes an already-open destination `path` and returns
//! `Result<(), String>` -- errors are plain strings because they cross the
//! PyO3 boundary as `PyValueError`s (see `lib.rs`), where a `String` is all
//! that's needed.

use crate::models::{GenbankRecord, Header};
use std::fs::{write, File};
use std::io::{BufWriter, Write};

/// Writes a [`Header`] to `path` as pretty-printed JSON.
pub fn save_header_json(header: &Header, path: &str) -> Result<(), String> {
    let file =  File::create(path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::new(file);
    serde_json::to_writer_pretty(&mut writer, &header).map_err(|e| e.to_string())
}

/// Writes a [`Header`] to `path` as a flat two-column (`field\tvalue`) TSV.
///
/// This is a summary view, not a lossless dump: list-valued fields
/// (`accession`, `keywords`, `organism_taxonomy`) are joined with `"; "`
/// into a single cell, and only the reference *count* is written, not each
/// [`crate::models::Reference`]'s fields -- use [`save_header_json`] if you
/// need those.
pub fn save_header_tsv(header: &Header, path: &str) -> Result<(), String> {
    let file =  File::create(path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::new(file);
    
    writeln!(writer, "field\tvalue").map_err(|e| e.to_string())?;
    writeln!(writer, "locus_name\t{}", header.locus.name).map_err(|e| e.to_string())?;
    writeln!(writer, "locus_length\t{}", header.locus.length).map_err(|e| e.to_string())?;
    writeln!(writer, "locus_unit\t{}", header.locus.unit).map_err(|e| e.to_string())?;
    writeln!(writer, "molecule_type\t{}", header.locus.molecule_type).map_err(|e| e.to_string())?;
    writeln!(writer, "topology\t{}", header.locus.topology).map_err(|e| e.to_string())?;
    writeln!(writer, "division\t{}", header.locus.division).map_err(|e| e.to_string())?;
    writeln!(writer, "date\t{}", header.locus.date).map_err(|e| e.to_string())?;
    writeln!(writer, "description\t{}", header.description).map_err(|e| e.to_string())?;
    writeln!(writer, "accession\t{}", header.accession.join("; ")).map_err(|e| e.to_string())?;
    writeln!(writer, "version\t{}", header.version).map_err(|e| e.to_string())?;
    writeln!(writer, "datasource\t{}", header.datasource.as_deref().unwrap_or("")).map_err(|e| e.to_string())?;
    writeln!(writer, "keywords\t{}", header.keywords.join("; ")).map_err(|e| e.to_string())?;
    writeln!(writer, "source_name\t{}", header.source.name).map_err(|e| e.to_string())?;
    writeln!(writer, "organism\t{}", header.source.organism).map_err(|e| e.to_string())?;
    writeln!(writer, "taxonomy\t{}", header.source.organism_taxonomy.join("; ")).map_err(|e| e.to_string())?;
    writeln!(writer, "comment\t{}", header.comment.as_deref().unwrap_or("")).map_err(|e| e.to_string())?;
    writeln!(writer, "reference_count\t{}", header.references.len()).map_err(|e| e.to_string())?;

    Ok(())
    
}

/// Writes a whole [`GenbankRecord`] (header, features, and sequence) to
/// `path` as compact (non-pretty) JSON.
///
/// Used both by `save_record` (the public API) and internally by callers
/// that round-trip a record through JSON on every parse, so this is on a
/// hot path -- hence the larger (256 KiB) `BufWriter` and the explicit
/// `to_writer` (not `to_writer_pretty`).
pub fn save_genbank_record_json(record: &GenbankRecord, path: &str) -> Result<(), String> {
    let file =  File::create(path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::with_capacity(256 * 1024, file);
    serde_json::to_writer(&mut writer, &record).map_err(|e| e.to_string())?;
    writer.flush().map_err(|e| e.to_string())?;
    Ok(())
}

/// Writes a record's whole `origin` sequence to `path` as a single-entry
/// FASTA file, headered with the locus name.
///
/// Writes just the header line with no sequence line if `record.origin` is
/// `None` (i.e. the record was parsed with `seq_parse=False`, or the file
/// had no `ORIGIN` section).
pub fn save_origin_as_fasta(record: &GenbankRecord, path: &str) -> Result<(), String> {
    let file =  File::create(path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::new(file);
    writeln!(writer, ">{}", record.header.locus.name).map_err(|e| e.to_string())?;
    if Some(record.origin.as_ref().unwrap_or(&"".to_string())) != None {
        writeln!(writer, "{}", record.origin.as_ref().unwrap_or(&"".to_string())).map_err(|e| e.to_string())?;
    }
    Ok(())
}

/// Writes an arbitrary already-extracted sequence (e.g. from
/// `parse_selected_region`) to `path` as a single-entry FASTA file, using
/// `header_name` as the `>` header verbatim.
///
/// This backs a single-feature "extract as FASTA" action -- `header_name`
/// is caller-supplied (expected to already be sanitized), not derived here.
pub fn save_feature_location_as_fasta(header_name: &str, seq: &str, path: &str) -> Result<(), String> {
    let file =  File::create(path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::new(file);

    writeln!(writer, ">{}", header_name).map_err(|e| e.to_string())?;
    writeln!(writer, "{}", seq).map_err(|e| e.to_string())?;
    Ok(())
}
