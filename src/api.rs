//! `Result`-based entry points for Rust callers.
//!
//! These wrap the `nom` parsers from [`crate::parser`] (which return
//! `nom::IResult` and stay unchanged so they can keep being composed) and:
//!
//! - normalise the raw input first (Windows `\r\n` line endings, a UTF-8
//!   byte-order mark, blank lines or a release-file banner before the first
//!   `LOCUS` line), so callers do not have to;
//! - convert any `nom` error into a located [`ParseError`] (line, column,
//!   offending line, section, feature) instead of a raw `nom` error;
//! - add multi-record parsing ([`parse_records`]), which the single-record
//!   parsers deliberately do not do.
//!
//! The Python bindings in `lib.rs` are built on these same functions.

use std::borrow::Cow;

use crate::error::{GbffError, ParseError};
use crate::models::{GenbankRecord, Header};
use crate::parser::{header, parser};

/// Prepares raw GenBank text for the parsers: strips a UTF-8 BOM and turns
/// `\r\n` (and stray `\r`) line endings into `\n`. Borrows the input
/// unchanged in the common case where neither is present.
pub fn normalize_input(input: &str) -> Cow<'_, str> {
    let input = input.strip_prefix('\u{feff}').unwrap_or(input);
    if input.contains('\r') {
        Cow::Owned(input.replace("\r\n", "\n").replace('\r', "\n"))
    } else {
        Cow::Borrowed(input)
    }
}

/// Returns the slice of `input` starting at the first line that begins
/// with `LOCUS`, or `None` if there is no such line.
///
/// Everything before it -- blank lines, or the banner at the top of a
/// GenBank release file (`gbvrl1.seq` and friends) -- is not part of any
/// record and is skipped.
pub fn find_first_record(input: &str) -> Option<&str> {
    if input.starts_with("LOCUS") {
        return Some(input);
    }
    input.find("\nLOCUS").map(|i| &input[i + 1..])
}

fn empty_input_error() -> GbffError {
    GbffError::Parse(ParseError::without_position(
        "input is empty or contains no GenBank record (no line starts with 'LOCUS')",
    ))
}

/// Parses just the header (`LOCUS` through `COMMENT`) of the first record
/// in `input`.
///
/// # Errors
/// [`GbffError::Parse`] if there is no record or the header is malformed.
pub fn parse_header(input: &str) -> Result<Header, GbffError> {
    let normalized = normalize_input(input);
    let full: &str = &normalized;
    let record = find_first_record(full).ok_or_else(empty_input_error)?;
    header::parse_header(record)
        .map(|(_, h)| h)
        .map_err(|e| GbffError::Parse(ParseError::from_nom(full, e)))
}

/// Parses the first record in `input` (header, features and, if
/// `seq_parse` is `true`, the `ORIGIN` sequence). Anything after that
/// record is ignored -- use [`parse_records`] for multi-record files.
///
/// # Errors
/// [`GbffError::Parse`] if there is no record or it is malformed.
pub fn parse_record(input: &str, seq_parse: bool) -> Result<GenbankRecord, GbffError> {
    let normalized = normalize_input(input);
    let full: &str = &normalized;
    let record = find_first_record(full).ok_or_else(empty_input_error)?;
    parser::parse_genbank_record(record, seq_parse)
        .map(|(_, r)| r)
        .map_err(|e| GbffError::Parse(ParseError::from_nom(full, e)))
}

/// Parses every record in `input`, in file order.
///
/// Records are the `LOCUS` ... `//` blocks of a multi-record GenBank file
/// (e.g. an Entrez download of several accessions, or a GenBank release
/// division file). Text before the first `LOCUS` line is skipped.
///
/// # Errors
/// [`GbffError::Parse`] for the first record that fails to parse (its line
/// numbers refer to the whole input), or if the input contains no record.
pub fn parse_records(input: &str, seq_parse: bool) -> Result<Vec<GenbankRecord>, GbffError> {
    let normalized = normalize_input(input);
    let full: &str = &normalized;
    let mut rest = find_first_record(full).ok_or_else(empty_input_error)?;

    let mut records = Vec::new();
    loop {
        let (after, record) = parser::parse_genbank_record(rest, seq_parse)
            .map_err(|e| GbffError::Parse(ParseError::from_nom(full, e)))?;
        records.push(record);

        match find_first_record(after) {
            Some(next) if next.len() < rest.len() => rest = next,
            _ => break,
        }
    }
    Ok(records)
}

#[cfg(test)]
mod tests {
    use super::*;

    const MINIMAL: &str = concat!(
        "LOCUS       TEST1                     12 bp    DNA     linear   BCT 01-JAN-2000\n",
        "DEFINITION  test record.\n",
        "ACCESSION   TEST1\n",
        "VERSION     TEST1.1\n",
        "KEYWORDS    .\n",
        "SOURCE      test organism\n",
        "  ORGANISM  test organism\n",
        "            Bacteria; Testota.\n",
        "FEATURES             Location/Qualifiers\n",
        "     source          1..12\n",
        "                     /organism=\"test organism\"\n",
        "ORIGIN\n",
        "        1 acgtacgtac gt\n",
        "//\n",
    );

    #[test]
    fn normalizes_line_endings_and_bom() {
        assert!(matches!(normalize_input("abc\n"), Cow::Borrowed(_)));
        assert_eq!(normalize_input("\u{feff}a\r\nb\rc"), "a\nb\nc");
    }

    #[test]
    fn finds_first_record() {
        assert_eq!(find_first_record("LOCUS x"), Some("LOCUS x"));
        assert_eq!(find_first_record("banner\n\nLOCUS x"), Some("LOCUS x"));
        assert_eq!(find_first_record("no record here"), None);
    }

    #[test]
    fn parses_crlf_record() {
        let crlf = MINIMAL.replace('\n', "\r\n");
        let record = parse_record(&crlf, true).unwrap();
        assert_eq!(record.header.locus.name, "TEST1");
        assert_eq!(record.origin.as_deref(), Some("ACGTACGTACGT"));
    }

    #[test]
    fn parses_header_only() {
        let header = parse_header(MINIMAL).unwrap();
        assert_eq!(header.accession, vec!["TEST1".to_string()]);
    }

    #[test]
    fn empty_input_is_an_error() {
        let err = parse_record("   \n", true).unwrap_err();
        assert!(err.to_string().contains("no GenBank record"));
        assert!(parse_header("").is_err());
        assert!(parse_records("", true).is_err());
    }

    #[test]
    fn parses_multiple_records() {
        let two = format!("release banner\n\n{}{}", MINIMAL, MINIMAL.replace("TEST1", "TEST2"));
        let records = parse_records(&two, false).unwrap();
        let names: Vec<_> = records.iter().map(|r| r.header.locus.name.as_str()).collect();
        assert_eq!(names, vec!["TEST1", "TEST2"]);
        assert!(records.iter().all(|r| r.origin.is_none()));
    }

    #[test]
    fn error_line_numbers_refer_to_whole_input() {
        let broken = format!("{}{}", MINIMAL, MINIMAL.replace("1..12", "1..x"));
        let err = parse_records(&broken, true).unwrap_err();
        match err {
            GbffError::Parse(e) => {
                assert_eq!(e.line, Some(24));
                assert_eq!(e.feature.as_deref(), Some("source"));
            }
            other => panic!("unexpected error {other:?}"),
        }
    }
}
