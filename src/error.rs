//! Error types returned by the public, `Result`-based API (see
//! [`crate::api`]) and turned into Python exceptions at the PyO3 boundary
//! (see `lib.rs`).
//!
//! The parsers in [`crate::parser`] are plain `nom` parsers and keep
//! returning `nom::IResult` -- that is what lets them be composed. A raw
//! `nom` error, however, only carries "the remaining input at the point of
//! failure" plus an [`ErrorKind`], and its `Debug` output dumps that entire
//! remaining input (which, for a GenBank file, can be hundreds of kilobytes
//! of sequence). [`ParseError::from_nom`] converts such an error into
//! something a person can act on: the line and column it happened at, the
//! offending line itself, which part of the record was being parsed (and,
//! inside the feature table, which feature), and a short explanation.
//!
//! ## ErrorKind conventions
//! A few [`ErrorKind`] values are used by this crate's own parsers to
//! signal specific, recognisable problems; [`describe_kind`] turns them
//! into the matching explanation:
//!
//! | `ErrorKind`  | Meaning in this crate                                   |
//! |--------------|---------------------------------------------------------|
//! | `Digit`      | a location coordinate is not a non-negative integer     |
//! | `NonEmpty`   | a required value is missing (e.g. a feature location)   |
//! | `Escaped`    | a quoted qualifier value has no closing quote           |
//! | `Verify`     | unexpected text after a qualifier on the same line      |
//! | `TakeUntil`  | the keyword expected to end a field was never found     |
//! | `Many0`      | a feature-table entry could not be consumed at all      |

use std::fmt;

use nom::error::{Error as NomError, ErrorKind};

/// Maximum number of characters of the offending line kept in
/// [`ParseError::line_text`] (long sequence/translation lines are cut).
const MAX_LINE_TEXT: usize = 120;

/// A parse failure, located in the original input.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParseError {
    /// Short human-readable explanation of what went wrong.
    pub reason: String,
    /// The part of the record being parsed when the error happened:
    /// the header keyword (`"LOCUS"`, `"SOURCE"`, `"REFERENCE"`, ...),
    /// `"FEATURES"`, or `"ORIGIN"`. `None` if it could not be determined.
    pub section: Option<String>,
    /// Key of the feature-table entry being parsed (e.g. `"CDS"`), when the
    /// error happened inside the `FEATURES` section.
    pub feature: Option<String>,
    /// 1-based line number of the error in the input. `None` if the
    /// position could not be mapped back to the input.
    pub line: Option<usize>,
    /// 1-based column number of the error on that line.
    pub column: Option<usize>,
    /// The offending line (truncated to a reasonable length), without the
    /// trailing newline.
    pub line_text: Option<String>,
}

impl ParseError {
    /// Builds a [`ParseError`] that is not tied to a position in the input
    /// (e.g. "input is empty").
    pub fn without_position(reason: impl Into<String>) -> Self {
        ParseError {
            reason: reason.into(),
            section: None,
            feature: None,
            line: None,
            column: None,
            line_text: None,
        }
    }

    /// Converts a `nom` error produced while parsing `full_input` into a
    /// located [`ParseError`].
    ///
    /// `full_input` must be the string the parser was originally called
    /// with (the error's remaining input is a slice of it); the error
    /// position is recovered from where that slice starts inside
    /// `full_input`.
    pub fn from_nom(full_input: &str, err: nom::Err<NomError<&str>>) -> Self {
        match err {
            nom::Err::Incomplete(_) => {
                ParseError::without_position("unexpected end of input")
            }
            nom::Err::Error(e) | nom::Err::Failure(e) => {
                let offset = offset_in(full_input, e.input);
                let mut out = ParseError::without_position(describe_kind(e.code));
                if let Some(offset) = offset {
                    out.locate(full_input, offset);
                    out.refine_reason(e.code);
                }
                out
            }
        }
    }

    /// Fills in line, column, offending line, section, and feature for the
    /// byte `offset` inside `full_input`.
    fn locate(&mut self, full_input: &str, offset: usize) {
        let before = &full_input[..offset];
        let line_start = before.rfind('\n').map(|i| i + 1).unwrap_or(0);
        let line_end = full_input[offset..]
            .find('\n')
            .map(|i| offset + i)
            .unwrap_or(full_input.len());

        self.line = Some(before.matches('\n').count() + 1);
        self.column = Some(full_input[line_start..offset].chars().count() + 1);

        let text = full_input[line_start..line_end].trim_end();
        self.line_text = Some(truncate_chars(text, MAX_LINE_TEXT));

        let (section, feature) = section_at(full_input, line_start);
        self.section = section;
        self.feature = feature;
    }

    /// Replaces the generic reason with a more specific one when the
    /// offending line makes the cause obvious.
    fn refine_reason(&mut self, kind: ErrorKind) {
        let text = self.line_text.as_deref().unwrap_or("");
        let trimmed = text.trim_start();
        let in_features = self.section.as_deref() == Some("FEATURES");

        if kind == ErrorKind::Digit && trimmed.contains('-') && in_features {
            self.reason = "invalid location: coordinates must be positive integers \
                           (negative positions are not allowed)"
                .to_string();
        } else if self.section.as_deref() == Some("REFERENCE")
            && trimmed.starts_with("REFERENCE")
            && kind == ErrorKind::Tag
        {
            self.reason = "this REFERENCE block could not be parsed".to_string();
        } else if !in_features && kind == ErrorKind::Tag {
            if let Some(word) = trimmed.split_whitespace().next() {
                if is_upper_keyword(word) {
                    self.reason = format!("unexpected '{}' section at this position", word);
                }
            }
        }
    }
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.reason)?;
        let mut location = Vec::new();
        if let Some(line) = self.line {
            location.push(format!("line {}", line));
        }
        if let Some(column) = self.column {
            location.push(format!("column {}", column));
        }
        match (&self.section, &self.feature) {
            (Some(section), Some(feature)) => {
                location.push(format!("in {} (feature '{}')", section, feature))
            }
            (Some(section), None) => location.push(format!("in {}", section)),
            _ => {}
        }
        if !location.is_empty() {
            write!(f, " ({})", location.join(", "))?;
        }
        if let (Some(line), Some(text)) = (self.line, &self.line_text) {
            let gutter = line.to_string();
            write!(f, "\n  {} | {}", gutter, text)?;
            if let Some(column) = self.column {
                let pad = " ".repeat(gutter.len());
                let marker_pad = " ".repeat(column.saturating_sub(1).min(text.chars().count()));
                write!(f, "\n  {} | {}^", pad, marker_pad)?;
            }
        }
        Ok(())
    }
}

impl std::error::Error for ParseError {}

/// Every error the public [`crate::api`] can return.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum GbffError {
    /// The input is not valid (or not supported) GenBank content.
    Parse(ParseError),
    /// Reading or writing a file failed.
    Io {
        /// The file that could not be read or written.
        path: String,
        /// The operating system's description of the failure.
        message: String,
    },
    /// An output format name was not recognised.
    UnsupportedFormat {
        /// The format that was requested.
        format: String,
        /// The formats that are supported for this operation.
        supported: Vec<&'static str>,
    },
    /// A sequence was requested that cannot be produced from the record
    /// (no `ORIGIN`, a location that points into another record, ...).
    Sequence(String),
    /// A bug inside this crate (for example a panic caught at the Python
    /// boundary). Should never happen; please report it.
    Internal(String),
}

impl fmt::Display for GbffError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            GbffError::Parse(e) => write!(f, "{}", e),
            GbffError::Io { path, message } => write!(f, "cannot access '{}': {}", path, message),
            GbffError::UnsupportedFormat { format, supported } => write!(
                f,
                "unsupported format '{}' (supported: {})",
                format,
                supported.join(", ")
            ),
            GbffError::Sequence(message) => write!(f, "{}", message),
            GbffError::Internal(message) => write!(f, "internal error: {}", message),
        }
    }
}

impl std::error::Error for GbffError {}

impl From<ParseError> for GbffError {
    fn from(e: ParseError) -> Self {
        GbffError::Parse(e)
    }
}

/// Explanation shown for each [`ErrorKind`] (see the table in the module
/// documentation for the kinds this crate uses on purpose).
pub fn describe_kind(kind: ErrorKind) -> &'static str {
    match kind {
        ErrorKind::Digit => "invalid location: expected a coordinate (a non-negative integer)",
        ErrorKind::NonEmpty => "missing value (for example a feature without a location)",
        ErrorKind::Escaped => "unterminated quoted qualifier value (missing closing '\"')",
        ErrorKind::Verify => "unexpected text after a qualifier",
        ErrorKind::TakeUntil => "could not find where this field ends (the keyword expected next is missing)",
        ErrorKind::Many0 => "this feature-table entry could not be parsed",
        ErrorKind::Space | ErrorKind::MultiSpace => "missing whitespace or unexpected end of line",
        ErrorKind::TakeWhile1 => "expected a value but found none",
        ErrorKind::Tag => "unexpected content: a required keyword was not found here",
        _ => "unexpected content",
    }
}

/// Byte offset of `sub` inside `full`, if `sub` is a slice of `full`.
///
/// Uses the addresses of the two slices (no dereferencing involved), and
/// falls back to the suffix length when `sub` is a suffix of `full` that
/// happens to live in a different buffer.
fn offset_in(full: &str, sub: &str) -> Option<usize> {
    let full_start = full.as_ptr() as usize;
    let sub_start = sub.as_ptr() as usize;
    if sub_start >= full_start && sub_start <= full_start + full.len() {
        let offset = sub_start - full_start;
        if full.is_char_boundary(offset) {
            return Some(offset);
        }
    }
    if full.ends_with(sub) {
        return Some(full.len() - sub.len());
    }
    None
}

/// Determines which section (and, inside `FEATURES`, which feature) the
/// line starting at byte `line_start` belongs to, by walking back to the
/// nearest top-level keyword line.
fn section_at(full_input: &str, line_start: usize) -> (Option<String>, Option<String>) {
    let mut feature: Option<String> = None;
    let mut end = line_start + full_input[line_start..].find('\n').unwrap_or(full_input.len() - line_start);

    loop {
        let start = full_input[..end.min(full_input.len())]
            .rfind('\n')
            .map(|i| i + 1)
            .unwrap_or(0);
        let start = if start > end { 0 } else { start };
        let line = &full_input[start..end.min(full_input.len())];

        if feature.is_none() && line.len() > 5 && line.starts_with("     ") {
            let key_part = &line[5..];
            if !key_part.starts_with(' ') {
                if let Some(key) = key_part.split_whitespace().next() {
                    feature = Some(key.to_string());
                }
            }
        }

        if let Some(word) = line.split_whitespace().next() {
            if !line.starts_with(char::is_whitespace) && is_upper_keyword(word) {
                let section = word.to_string();
                let feature = if section == "FEATURES" { feature } else { None };
                return (Some(section), feature);
            }
        }

        if start == 0 {
            return (None, None);
        }
        end = start - 1;
    }
}

/// `true` for an all-uppercase GenBank keyword such as `LOCUS` or `FEATURES`.
fn is_upper_keyword(word: &str) -> bool {
    word.len() >= 3 && word.chars().all(|c| c.is_ascii_uppercase() || c == '_')
}

fn truncate_chars(text: &str, max: usize) -> String {
    if text.chars().count() <= max {
        text.to_string()
    } else {
        let cut: String = text.chars().take(max).collect();
        format!("{}...", cut)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn err_at<'a>(input: &'a str, offset: usize, kind: ErrorKind) -> nom::Err<NomError<&'a str>> {
        nom::Err::Error(NomError::new(&input[offset..], kind))
    }

    #[test]
    fn locates_line_and_column() {
        let input = "LOCUS       X 10 bp DNA linear BCT 01-JAN-2000\nDEFINITION  test.\nBROKEN line\n";
        let offset = input.find("BROKEN").unwrap();
        let e = ParseError::from_nom(input, err_at(input, offset, ErrorKind::Tag));
        assert_eq!(e.line, Some(3));
        assert_eq!(e.column, Some(1));
        assert_eq!(e.line_text.as_deref(), Some("BROKEN line"));
        assert_eq!(e.section.as_deref(), Some("BROKEN"));
    }

    #[test]
    fn reports_feature_inside_feature_table() {
        let input = "LOCUS       X\nFEATURES             Location/Qualifiers\n     source          1..10\n     CDS             complement(-2..9)\n";
        let offset = input.find("complement").unwrap();
        let e = ParseError::from_nom(input, err_at(input, offset, ErrorKind::Digit));
        assert_eq!(e.line, Some(4));
        assert_eq!(e.column, Some(22));
        assert_eq!(e.section.as_deref(), Some("FEATURES"));
        assert_eq!(e.feature.as_deref(), Some("CDS"));
        assert!(e.reason.contains("negative"));
        let shown = e.to_string();
        assert!(shown.contains("line 4"));
        assert!(shown.contains("feature 'CDS'"));
        assert!(shown.contains("^"));
    }

    #[test]
    fn foreign_slice_has_no_position() {
        let input = "LOCUS X\n";
        let other = String::from("unrelated");
        let e = ParseError::from_nom(input, nom::Err::Error(NomError::new(other.as_str(), ErrorKind::Tag)));
        assert_eq!(e.line, None);
        assert_eq!(e.reason, describe_kind(ErrorKind::Tag));
    }

    #[test]
    fn incomplete_is_reported() {
        let e = ParseError::from_nom("x", nom::Err::Incomplete(nom::Needed::Unknown));
        assert_eq!(e.reason, "unexpected end of input");
    }

    #[test]
    fn long_lines_are_truncated() {
        let long = "A".repeat(500);
        let input = format!("LOCUS X\n{}\n", long);
        let offset = input.find('A').unwrap();
        let e = ParseError::from_nom(&input, err_at(&input, offset, ErrorKind::Tag));
        assert!(e.line_text.unwrap().ends_with("..."));
    }

    #[test]
    fn unexpected_keyword_reason() {
        let input = "LOCUS X\nWHATEVER    stuff\n";
        let offset = input.find("WHATEVER").unwrap();
        let e = ParseError::from_nom(input, err_at(input, offset, ErrorKind::Tag));
        assert_eq!(e.reason, "unexpected 'WHATEVER' section at this position");
    }

    #[test]
    fn display_variants() {
        assert_eq!(
            GbffError::Io { path: "a.json".into(), message: "denied".into() }.to_string(),
            "cannot access 'a.json': denied"
        );
        assert_eq!(
            GbffError::UnsupportedFormat { format: "xml".into(), supported: vec!["json", "tsv"] }.to_string(),
            "unsupported format 'xml' (supported: json, tsv)"
        );
        assert_eq!(GbffError::Sequence("no sequence".into()).to_string(), "no sequence");
        assert_eq!(GbffError::Internal("boom".into()).to_string(), "internal error: boom");
        let parse: GbffError = ParseError::without_position("empty").into();
        assert_eq!(parse.to_string(), "empty");
    }

    #[test]
    fn every_kind_has_a_description() {
        for kind in [
            ErrorKind::Digit, ErrorKind::NonEmpty, ErrorKind::Escaped, ErrorKind::Verify,
            ErrorKind::TakeUntil, ErrorKind::Many0, ErrorKind::Space, ErrorKind::MultiSpace,
            ErrorKind::TakeWhile1, ErrorKind::Tag, ErrorKind::Alpha,
        ] {
            assert!(!describe_kind(kind).is_empty());
        }
    }
}
