//! Helpers shared by the integration tests.

#![allow(dead_code)]

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

/// The Biopython test files shipped in `tests/dataset_biopython`.
pub fn dataset_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests").join("dataset_biopython")
}

pub fn read(name: &str) -> String {
    fs::read_to_string(dataset_dir().join(name)).unwrap_or_else(|e| panic!("cannot read {name}: {e}"))
}

/// Files in the dataset that hold GenBank records (as opposed to the FASTA
/// / TSV reference files and the compressed copies next to them).
pub fn genbank_files() -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dataset_dir())
        .expect("dataset directory")
        .filter_map(|entry| entry.ok())
        .map(|entry| entry.file_name().to_string_lossy().into_owned())
        .filter(|name| {
            [".gb", ".gbk", ".gbwithparts", ".seq"].iter().any(|ext| name.ends_with(ext))
        })
        .collect();
    names.sort();
    names
}

/// Files in the dataset that are deliberately malformed and must be
/// rejected with a parse error (reason fragment expected in the message).
pub const INVALID_FILES: &[(&str, &str)] = &[
    ("invalid_misc_feature.gb", "without a location"),
    ("invalid_product.gb", "unexpected text after a qualifier"),
    ("negative_location.gb", "negative positions"),
];

/// Parses a FASTA file into `(header line without '>', sequence)` pairs.
pub fn read_fasta(name: &str) -> Vec<(String, String)> {
    let mut out: Vec<(String, String)> = Vec::new();
    for line in read(name).lines() {
        if let Some(header) = line.strip_prefix('>') {
            out.push((header.to_string(), String::new()));
        } else if let Some(last) = out.last_mut() {
            last.1.push_str(line.trim());
        }
    }
    out
}

/// Maps `protein_id` -> sequence for an NCBI `.faa` file whose headers look
/// like `gi|45478712|ref|NP_995567.1| description`.
pub fn proteins_by_id(name: &str) -> HashMap<String, String> {
    read_fasta(name)
        .into_iter()
        .map(|(header, seq)| {
            let id = header.split('|').nth(3).expect("ref|ID| in header").to_string();
            (id, seq)
        })
        .collect()
}
