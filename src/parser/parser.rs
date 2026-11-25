//! Top-level record assembly: combines [`crate::parser::header`] and
//! [`crate::parser::feature`] into a whole [`GenbankRecord`], parses the
//! `ORIGIN` sequence block, and extracts the sequence for an arbitrary set
//! of [`Location`]s (the "extract feature" / "extract multiple" API).

use nom::{
    bytes::complete::{tag, take_until, take_till},
    combinator::{opt},
    IResult,
    Parser,
    error::{Error, ErrorKind},
};
use crate::enums::{LocationAtomKind, StrandType};
use crate::models::{GenbankRecord, Feature, Location};
use crate::parser::{header, feature};

/// Post-processes a just-parsed [`Feature`]'s qualifiers in place.
///
/// Currently only touches `/translation`: GenBank wraps long amino-acid
/// translations across multiple indented lines, and this collapses that
/// back into one unbroken string (removing the line-wrap whitespace that
/// would otherwise be embedded in the sequence).
fn normalize_feature_qualifiers(feature: &mut Feature) {
    for q in &mut feature.qualifiers {
        if q.key == "translation" {
            if let Some(v) = &mut q.value {
                *v = v.split_whitespace().collect::<String>();
            }
        }
    }
}

/// Parses a whole GBFF file (or, more precisely, a whole GenBank record --
/// see the multi-record note below) into a [`GenbankRecord`].
///
/// This is the top-level entry point used by `parse_record`/
/// `GBFFParser.parse_record_string`. It:
/// 1. Delegates the header (`LOCUS` through `COMMENT`) to
///    [`header::parse_header`].
/// 2. Consumes the `FEATURES` line, then loops calling
///    [`feature::parse_feature`] once per entry until it hits `ORIGIN`,
///    `//`, or end of input, normalizing each feature's qualifiers as it
///    goes.
/// 3. If `seq_parse` is `true` and the file has an `ORIGIN` section,
///    parses it via [`parse_origin`]; otherwise `origin` is left `None`
///    (skipping this is meaningfully faster for callers that only need the
///    header/features, e.g. a quick metadata scan).
///
/// Note this only parses a *single* record: a multi-record GBFF file (one
/// `LOCUS`...`//` block after another) needs to be split on `//` by the
/// caller first and each chunk parsed separately -- there's no looping over
/// records here.
///
/// # Errors
/// Returns a `nom` parse error if the header or any feature fails to parse,
/// or if a feature parse doesn't consume any input (guards against an
/// infinite loop on malformed input).
pub fn parse_genbank_record(input: &str, seq_parse: bool) -> IResult<&str, GenbankRecord>{
    // Parses whole GBFF file into GenbankRecord struct. It calls the functions from other files
    // At first, parse header
    let (input, header) = header::parse_header(input)?;
    // let (input, _) = space1(input)?;

    // When it starts from FEATURES, run it inside the loop till ORIGIN tag

    let (input, _) = tag("FEATURES")(input)?;
    let (input, _) = take_till(|c| c == '\n')(input)?;
    let (mut rest, _) = opt(tag("\n")).parse(input)?;

    let mut features = Vec::new();
    loop {
        let cursor = rest.trim_start_matches(|c: char| c.is_whitespace());

        if cursor.starts_with("ORIGIN") || cursor.starts_with("//") || cursor.is_empty() {
            rest = cursor;
            break;
        }

        let (next, mut feat) = feature::parse_feature(cursor)?;
        normalize_feature_qualifiers(&mut feat);
        if next.len() == cursor.len() {
            return Err(nom::Err::Error(Error::new(
                cursor,
                ErrorKind::Many0,
            )));
        }

        features.push(feat);
        rest = next;
    }
    let mut origin: Option<String> = None;
    if seq_parse && rest.starts_with("ORIGIN") {
        let (next, seq) = parse_origin(rest)?;
        rest = next;
        origin = Some(seq);
    }

    Ok((
        rest,
        GenbankRecord{
            header,
            features,
            origin,
        }
    ))
}

/// Parses the `ORIGIN` section: strips the `ORIGIN` tag/description line,
/// then reads each numbered sequence line up to `//` (or end of input),
/// keeping only the alphabetic characters (dropping line numbers and
/// whitespace) and upper-casing the result.
fn parse_origin(input: &str) -> IResult<&str, String> {
    let (input, _) = tag("ORIGIN")(input)?;
    let (input, _) = take_till(|c| c == '\n')(input)?;
    let (input, _) = opt(tag("\n")).parse(input)?;

    let mut sequence: Vec<u8> = Vec::with_capacity(input.len());
    let mut rest = input;

    loop {
        let cursor = rest.trim_start_matches(|c: char| c.is_whitespace());

        if cursor.starts_with("//") || cursor.is_empty() {
            rest = cursor;
            break;
        }

        let (next, line) = take_until("\n")(cursor)?;
        sequence.extend(
            line.bytes()
                .filter(|b| b.is_ascii_alphabetic())
                .map(|b| b.to_ascii_uppercase())
        );
        rest = next;
    }

    Ok((rest, String::from_utf8(sequence).unwrap()))
}

/// Reverse-complements a nucleotide sequence (reverses the string, then
/// swaps A<->T and G<->C).
///
/// Any character outside `A`/`T`/`G`/`C` (e.g. an ambiguity code like `N`,
/// or lowercase input) is passed through unchanged rather than complemented
/// -- so mixed-case or IUPAC-ambiguous input will not be fully complemented,
/// only reversed.
fn reverse_complement(seq: &str) -> String {
    let bytes: Vec<u8> = seq
        .bytes()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'G' => b'C',
            b'C' => b'G',
            other => other,
        })
        .collect();
    String::from_utf8(bytes).unwrap()
}

/// Extracts and assembles the sequence for a set of [`Location`]s against a
/// record's `origin` sequence -- the core of the "extract feature" API
/// (`parse_selected_feature_region` in `lib.rs`, used by both single- and
/// multi-feature extraction callers).
///
/// For each location atom, in order:
/// - Slices `origin` according to [`crate::enums::LocationAtomKind`]
///   (`Range` -> `[start-1, end)`, `Single` -> one base, `Between` -> the
///   two bases either side of the insertion point, `Within` -> the base(s)
///   strictly between `start` and `end`). Out-of-bounds slices yield an
///   empty string rather than panicking.
/// - Reverse-complements that slice if the atom's own `strand_type` is
///   [`StrandType::Complementary`].
///
/// The per-atom results are then concatenated in `locations` order -- which
/// is the order they appeared inside `join(...)`, and thus the correct
/// assembly order for split/trans-spliced features (see `rps12`-style
/// genes, where `join(complement(a..b), c..d)` means "reverse-complement
/// the first exon, then append the second exon", not "reverse-complement
/// the whole assembled thing").
///
/// One exception: if *every* atom in a multi-part location is complementary
/// (a plain `complement(join(...))`, as opposed to a mixed-strand join),
/// the parts are reversed before concatenating -- because in that case the
/// parts are listed in *genomic* order but need to be assembled in
/// *transcript* order, which is the reverse.
///
/// Returns an empty string if `locations` is empty.
pub fn parse_selected_region(origin: &str, locations: &[Location]) -> String{
    if locations.is_empty() {
        return String::new();
    }

    let mut parts: Vec<String> = Vec::new();

    for loc in locations {
        let mut seq = match loc.location_atom_kind {
            LocationAtomKind::Range => {
                // n..m -> [n, m]
                origin.get((loc.start.saturating_sub(1)) as usize..loc.end as usize)
                    .unwrap_or("").to_string()
            }
            LocationAtomKind::Single => {
                // n -> {n}
                origin.get((loc.start.saturating_sub(1)) as usize..loc.start as usize)
                    .unwrap_or("").to_string()
            }
            LocationAtomKind::Between => {
                // n^m -> [n, n+1]
                origin.get((loc.start.saturating_sub(1)) as usize..(loc.start + 1) as usize)
                    .unwrap_or("").to_string()
            }
            LocationAtomKind::Within => {
                // n.m -> (n,m)
                if loc.start < loc.end.saturating_sub(1) {
                    origin.get(loc.start as usize..(loc.end - 1) as usize)
                        .unwrap_or("").to_string()
                }
                else{
                    "".to_string()
                }
            }
        };
        if loc.strand_type == StrandType::Complementary {
            seq = reverse_complement(&seq);
        }
        parts.push(seq);
    }

    let all_complementary = locations.len() > 1 &&
        locations.iter().all(|l| l.strand_type == StrandType::Complementary);

    if all_complementary {
        parts.reverse();
    }
    parts.concat()
}
