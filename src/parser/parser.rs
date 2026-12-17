//! Top-level record assembly: combines [`crate::parser::header`] and
//! [`crate::parser::feature`] into a whole [`GenbankRecord`], parses the
//! `ORIGIN` sequence block, and extracts the sequence for an arbitrary set
//! of [`Location`]s (the "extract feature" / "extract multiple" API).

use nom::{
    bytes::complete::{tag, take_till},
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
///    [`feature::parse_feature`] once per entry until it hits a line that
///    is not indented (`ORIGIN`, `//`, `CONTIG`, `BASE COUNT`, ...) or the
///    end of input, normalizing each feature's qualifiers as it goes.
///    Top-level sections other than `ORIGIN` are skipped.
/// 3. If `seq_parse` is `true` and the file has an `ORIGIN` section,
///    parses it via `parse_origin`; otherwise `origin` is left `None`
///    (skipping this is meaningfully faster for callers that only need the
///    header/features, e.g. a quick metadata scan). Records without an
///    `ORIGIN` (e.g. CON-division records, which only have a `CONTIG`
///    line) also get `None`.
///
/// Note this only parses a *single* record and returns the input that
/// follows it; [`crate::api::parse_records`] calls it repeatedly to read a
/// multi-record file (one `LOCUS`...`//` block after another).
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
        // Feature-table entries are always indented (keys start at column
        // 6), so the first line that is not indented starts the next
        // top-level section: ORIGIN, `//`, or one of the sections this
        // parser does not model (CONTIG, BASE COUNT, WGS, TSA, TLS, ...).
        let line = rest.trim_start_matches('\n');
        if line.is_empty() || !line.starts_with(|c: char| c.is_whitespace()) {
            rest = line;
            break;
        }

        let cursor = rest.trim_start_matches(|c: char| c.is_whitespace());
        if cursor.is_empty() {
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

    // Skip top-level sections between the feature table and ORIGIN that
    // are not modelled (BASE COUNT, CONTIG, WGS, TSA, TLS, ...). Records
    // of the CON division have a CONTIG section instead of any sequence.
    while !rest.is_empty()
        && !rest.starts_with("ORIGIN")
        && !rest.starts_with("//")
        && !rest.starts_with("LOCUS")
    {
        rest = match rest.find('\n') {
            Some(nl) => &rest[nl + 1..],
            None => "",
        };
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

        if cursor.starts_with("//") || cursor.starts_with("LOCUS") || cursor.is_empty() {
            rest = cursor;
            break;
        }

        // The last sequence line may lack a trailing newline when the file
        // has no `//` terminator.
        let (next, line) = match cursor.find('\n') {
            Some(nl) => (&cursor[nl..], &cursor[..nl]),
            None => ("", cursor),
        };
        sequence.extend(
            line.bytes()
                .filter(|b| b.is_ascii_alphabetic())
                .map(|b| b.to_ascii_uppercase())
        );
        rest = next;
    }

    // Only ASCII letters were kept above, so this cannot fail; fall back to
    // a lossy conversion rather than panicking all the same.
    let sequence = String::from_utf8(sequence)
        .unwrap_or_else(|e| String::from_utf8_lossy(e.as_bytes()).into_owned());
    Ok((rest, sequence))
}

/// Reverse-complements a nucleotide sequence: reverses the string and
/// complements every base, including IUPAC ambiguity codes
/// (R<->Y, K<->M, B<->V, D<->H; S, W and N map to themselves).
/// Any other character is passed through unchanged.
fn reverse_complement(seq: &str) -> String {
    let bytes: Vec<u8> = seq
        .bytes()
        .rev()
        .map(|b| match b {
            b'A' => b'T', b'T' => b'A', b'G' => b'C', b'C' => b'G',
            b'R' => b'Y', b'Y' => b'R', b'K' => b'M', b'M' => b'K',
            b'B' => b'V', b'V' => b'B', b'D' => b'H', b'H' => b'D',
            other => other, // S, W, N and anything else
        })
        .collect();
    String::from_utf8(bytes).unwrap_or_else(|e| String::from_utf8_lossy(e.as_bytes()).into_owned())
}

/// Extracts and assembles the sequence for a set of [`Location`]s against a
/// record's `origin` sequence -- the core of the "extract feature" API
/// (`parse_selected_feature_region` in `lib.rs`, used by both single- and
/// multi-feature extraction callers).
///
///
/// Remote parts are skipped, and parts beyond the sequence yield an empty or
/// truncated fragment without an error; call [`region_issues`] first to detect
/// these cases.
///
/// For each location atom, in order:
/// - Slices `origin` according to [`crate::enums::LocationAtomKind`]
///   (`Range` -> `[start-1, end)`, or, when `start > end`, the range
///   crossing the origin of a circular sequence: `[start-1, len)` followed
///   by `[0, end)`; `Single` -> one base). `Between`
///   (`n^m`, a site between two adjacent bases) and `Within` (`n.m`, one
///   unspecified base somewhere in the range) do not denote any concrete
///   bases, so they contribute an empty sequence. Atoms that refer to
///   another record (`Location::remote`) contribute nothing either, since
///   those bases are not in `origin`. Out-of-bounds slices yield an empty
///   string rather than panicking.
/// - Reverse-complements that slice if the atom's own `strand_type` is
///   [`StrandType::Complementary`].
///
/// The per-atom results are then concatenated in `locations` order. The
/// parser already stores every location in assembly order (see
/// `crate::parser::feature::parse_location_expression`): parts of a
/// `join(...)` in the order written, and the parts inside a
/// `complement(...)` reversed. So `complement(join(1..10,20..30))` and the
/// equivalent `join(complement(20..30),complement(1..10))` are both stored
/// as `20..30, 1..10` and give the same sequence, and a mixed-strand
/// (trans-spliced, `rps12`-style) `join(complement(a..b),c..d)` gives
/// "reverse complement of the first exon, then the second exon".
///
/// Returns an empty string if `locations` is empty.
pub fn parse_selected_region(origin: &str, locations: &[Location]) -> String{
    if locations.is_empty() {
        return String::new();
    }

    let mut parts: Vec<String> = Vec::new();

    for loc in locations {
        if loc.remote.is_some() {
            continue;
        }
        let mut seq = match loc.location_atom_kind {
            LocationAtomKind::Range if loc.start > loc.end => {
                // n..m with n > m: a range crossing the origin of a circular
                // sequence (e.g. `3922..2` on a 3938 bp plasmid), i.e.
                // [n, len] followed by [1, m].
                let head = origin.get((loc.start.saturating_sub(1)) as usize..).unwrap_or("");
                let tail = origin.get(..(loc.end as usize).min(origin.len())).unwrap_or("");
                if head.is_empty() { String::new() } else { format!("{}{}", head, tail) }
            }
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
                // n^m -> a site between two bases, not a base: no sequence
                String::new()
            }
            LocationAtomKind::Within => {
                // n.m -> one unknown base somewhere in [n, m]: no sequence
                String::new()
            }
        };
        if loc.strand_type == StrandType::Complementary {
            seq = reverse_complement(&seq);
        }
        parts.push(seq);
    }
    
    parts.concat()
}

/// Enum used to warn about incomplete or empty sequence for location.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RegionIssue {
    /// The part lies in another record (accession), so it is skipped.
    Remote(String),
    /// A coordinate lies beyond the end of the sequence.
    OutOfBounds { start: u64, end: u64 },
    /// `n^m` or `n.m`: the part denotes no concrete bases.
    NoBases { start: u64, end: u64 },
}

/// Lists the parts of `locations` that [`parse_selected_region`] would skip,
/// cut or return empty. An empty result means the sequence is complete.
pub fn region_issues(origin_len: usize, locations: &[Location]) -> Vec<RegionIssue> {
    let len = origin_len as u64;
    locations
        .iter()
        .filter_map(|l| {
            if let Some(acc) = &l.remote {
                Some(RegionIssue::Remote(acc.clone()))
            } else if matches!(l.location_atom_kind, LocationAtomKind::Between | LocationAtomKind::Within) {
                Some(RegionIssue::NoBases { start: l.start, end: l.end })
            } else if l.start > len || l.end > len {
                Some(RegionIssue::OutOfBounds { start: l.start, end: l.end })
            } else {
                None
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::enums::{LocationGroupKind, StrandQual};

    fn atom(start: u64, end: u64, kind: LocationAtomKind, strand: StrandType) -> Location {
        Location {
            start,
            end,
            location_atom_kind: kind,
            location_group_kind: LocationGroupKind::Join,
            strand_type: strand,
            strand_qual: StrandQual::Complete,
            remote: None,
        }
    }

    const ORIGIN: &str = "AAAACCCCGGGGTTTT";

    #[test]
    fn extracts_ranges_and_single_bases() {
        let range = [atom(5, 8, LocationAtomKind::Range, StrandType::Original)];
        assert_eq!(parse_selected_region(ORIGIN, &range), "CCCC");
        let single = [atom(9, 9, LocationAtomKind::Single, StrandType::Original)];
        assert_eq!(parse_selected_region(ORIGIN, &single), "G");
        assert_eq!(parse_selected_region(ORIGIN, &[]), "");
        let out_of_bounds = [atom(10, 99, LocationAtomKind::Range, StrandType::Original)];
        assert_eq!(parse_selected_region(ORIGIN, &out_of_bounds), "");
    }

    #[test]
    fn between_and_within_have_no_sequence() {
        let between = [atom(4, 5, LocationAtomKind::Between, StrandType::Original)];
        assert_eq!(parse_selected_region(ORIGIN, &between), "");
        let within = [atom(2, 9, LocationAtomKind::Within, StrandType::Original)];
        assert_eq!(parse_selected_region(ORIGIN, &within), "");
        let within_complement = [atom(2, 9, LocationAtomKind::Within, StrandType::Complementary)];
        assert_eq!(parse_selected_region(ORIGIN, &within_complement), "");
        let joined = [
            atom(1, 2, LocationAtomKind::Range, StrandType::Original),
            atom(5, 6, LocationAtomKind::Between, StrandType::Original),
            atom(9, 10, LocationAtomKind::Range, StrandType::Original),
        ];
        assert_eq!(parse_selected_region(ORIGIN, &joined), "AAGG");
    }

    #[test]
    fn strands_and_join_order() {
        let complement = [atom(1, 4, LocationAtomKind::Range, StrandType::Complementary)];
        assert_eq!(parse_selected_region(ORIGIN, &complement), "TTTT");

        // complement(join(1..2,5..6)) = revcomp(AA + CC) = GGTT; the parser
        // stores its parts in assembly order (5..6 first).
        let all_complement = [
            atom(5, 6, LocationAtomKind::Range, StrandType::Complementary),
            atom(1, 2, LocationAtomKind::Range, StrandType::Complementary),
        ];
        assert_eq!(parse_selected_region(ORIGIN, &all_complement), "GGTT");

        // join(complement(1..2),9..10) = revcomp(AA) + GG (trans-spliced)
        let mixed = [
            atom(1, 2, LocationAtomKind::Range, StrandType::Complementary),
            atom(9, 10, LocationAtomKind::Range, StrandType::Original),
        ];
        assert_eq!(parse_selected_region(ORIGIN, &mixed), "TTGG");
    }

    #[test]
    fn origin_spanning_range() {
        let wrap = [atom(15, 2, LocationAtomKind::Range, StrandType::Original)];
        assert_eq!(parse_selected_region(ORIGIN, &wrap), "TTAA");
        let wrap_out_of_bounds = [atom(99, 2, LocationAtomKind::Range, StrandType::Original)];
        assert_eq!(parse_selected_region(ORIGIN, &wrap_out_of_bounds), "");
    }

    #[test]
    fn remote_atoms_are_skipped() {
        let mut remote = atom(1, 4, LocationAtomKind::Range, StrandType::Original);
        remote.remote = Some("AB000001.1".into());
        let parts = [atom(5, 6, LocationAtomKind::Range, StrandType::Original), remote];
        assert_eq!(parse_selected_region(ORIGIN, &parts), "CC");
    }

  #[test]
    fn reverse_complement_handles_iupac_codes() {
        assert_eq!(reverse_complement("ACGTN"), "NACGT");
        assert_eq!(reverse_complement("RYKMBVDHSW"), "WSDHBVKMRY");
    }

    #[test]
    fn origin_variants() {
        let (rest, seq) = parse_origin("ORIGIN      \n        1 acgt acgt\n       9 nn\n//\n").unwrap();
        assert_eq!(seq, "ACGTACGTNN");
        assert!(rest.starts_with("//"));
        let (rest, seq) = parse_origin("ORIGIN\n        1 acgt").unwrap();
        assert_eq!((rest, seq.as_str()), ("", "ACGT"));
        let (rest, _) = parse_origin("ORIGIN\n        1 acgt\nLOCUS       NEXT").unwrap();
        assert!(rest.starts_with("LOCUS"));
    }

    fn record(body: &str) -> String {
        format!(
            "LOCUS       T 16 bp DNA linear BCT 01-JAN-2000\nDEFINITION  t.\nACCESSION   T\nVERSION     T.1\nKEYWORDS    .\nSOURCE      s\n  ORGANISM  s\n            Bacteria.\n{}",
            body
        )
    }

    #[test]
    fn skips_unmodelled_sections_before_origin() {
        let text = record("FEATURES             Location/Qualifiers\n     source          1..16\n\nBASE COUNT        4 a      4 c      4 g      4 t\nCONTIG      join(X1.1:1..16)\nORIGIN\n        1 aaaaccccgg ggtttt\n//\n");
        let (_, rec) = parse_genbank_record(&text, true).unwrap();
        assert_eq!(rec.features.len(), 1);
        assert_eq!(rec.origin.as_deref(), Some(ORIGIN));

        let (_, no_seq) = parse_genbank_record(&text, false).unwrap();
        assert_eq!(no_seq.origin, None);

        let contig_only = record("FEATURES             Location/Qualifiers\n     source          1..16\nCONTIG      join(X1.1:1..16)\n//\n");
        let (rest, rec) = parse_genbank_record(&contig_only, true).unwrap();
        assert_eq!(rec.origin, None);
        assert!(rest.starts_with("//"));
    }

    #[test]
    fn translation_whitespace_is_removed() {
        let text = record("FEATURES             Location/Qualifiers\n     CDS             1..9\n                     /translation=\"MKV\n                     LLA\"\nORIGIN\n        1 aaaa\n//\n");
        let (_, rec) = parse_genbank_record(&text, true).unwrap();
        assert_eq!(rec.features[0].qualifiers[0].value.as_deref(), Some("MKVLLA"));
    }

    #[test]
    fn empty_feature_table() {
        let text = record("FEATURES             Location/Qualifiers\n//\n");
        let (_, rec) = parse_genbank_record(&text, true).unwrap();
        assert!(rec.features.is_empty());
        let eof = record("FEATURES             Location/Qualifiers\n");
        assert!(parse_genbank_record(&eof, true).unwrap().1.features.is_empty());
        let blank_tail = record("FEATURES             Location/Qualifiers\n     source          1..16\n   \n");
        assert_eq!(parse_genbank_record(&blank_tail, true).unwrap().1.features.len(), 1);
    }

    #[test]
    fn missing_features_section_is_an_error() {
        let text = record("ORIGIN\n        1 aaaa\n//\n");
        assert!(parse_genbank_record(&text, true).is_err());
    }

    #[test]
    fn region_issues_reports_incomplete_parts() {
        let mut remote = atom(1, 4, LocationAtomKind::Range, StrandType::Original);
        remote.remote = Some("AB000001.1".into());
        let parts = [
            atom(5, 6, LocationAtomKind::Range, StrandType::Original),
            remote,
            atom(10, 99, LocationAtomKind::Range, StrandType::Original),
            atom(3, 4, LocationAtomKind::Between, StrandType::Original),
        ];
        assert_eq!(
            region_issues(ORIGIN.len(), &parts),
            vec![
                RegionIssue::Remote("AB000001.1".into()),
                RegionIssue::OutOfBounds { start: 10, end: 99 },
                RegionIssue::NoBases { start: 3, end: 4 },
            ]
        );
        assert!(region_issues(ORIGIN.len(), &parts[..1]).is_empty());
    }
}
