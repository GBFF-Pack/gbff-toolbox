//! Parses the GenBank header: everything from `LOCUS` through `COMMENT`
//! (i.e. up to, but not including, `FEATURES`), into a [`Header`].
//!
//! The parsers here are hand-written with `nom` rather than a single fixed
//! grammar, because the header's optional sections (`DBSOURCE`, `DBLINK`,
//! `REFERENCE`/`PUBMED`/`REMARK`, `COMMENT`) can each be present, absent, or
//! repeated, and their relative order varies between GenBank/RefSeq/EMBL-ish
//! files in the wild. Most of the "optional block" parsing below follows the
//! same pattern: peek at the next tag with `starts_with`, and loop for as
//! long as one of the expected tags keeps showing up.

use nom::{
    bytes::complete::{tag, take_till, take_while1},
    combinator::{opt},
    character::complete::{space0, space1, u64 as parse_u64, multispace0, multispace1},
    error::{Error, ErrorKind},
    IResult,
    Parser
};

use crate::models::{Locus, Source, Reference, Header};

/// Consumes one whitespace-delimited token (used for the fixed-format
/// tokens on the `LOCUS` line: name, unit, molecule type, topology,
/// division, date).
fn parse_word(input: &str) -> IResult<&str, &str>{
    take_while1(|c: char| !c.is_whitespace())(input)
}

/// Consumes everything up to (but not including) the next newline.
fn parse_till_eol(input: &str) -> IResult<&str, &str>{
    take_till(|c| c == '\n')(input)
}

/// Number of leading spaces from which a header line is a continuation
/// line rather than a keyword line: the GenBank keyword field spans
/// columns 1-12 and a field's text starts at column 13.
const CONTINUATION_INDENT: usize = 12;

/// Keywords that may follow each header field, in GenBank order. They are
/// used to find where a field's text ends; keywords this parser does not
/// model (`PID`, `SEGMENT`, `PROJECT`, ...) that sit between two fields are
/// dropped by [`truncate_at_keyword_line`].
const AFTER_DEFINITION: &[&str] = &[
    "ACCESSION", "VERSION", "DBLINK", "DBSOURCE", "KEYWORDS", "SOURCE", "REFERENCE", "COMMENT", "FEATURES",
];
const AFTER_ACCESSION: &[&str] = &[
    "VERSION", "DBLINK", "DBSOURCE", "KEYWORDS", "SOURCE", "REFERENCE", "COMMENT", "FEATURES",
];
const AFTER_DB_FIELD: &[&str] = &[
    "DBLINK", "DBSOURCE", "KEYWORDS", "SOURCE", "REFERENCE", "COMMENT", "FEATURES",
];
const AFTER_KEYWORDS: &[&str] = &["SOURCE", "REFERENCE", "COMMENT", "FEATURES"];
const AFTER_SOURCE_NAME: &[&str] = &["ORGANISM", "REFERENCE", "COMMENT", "FEATURES"];
const AFTER_JOURNAL: &[&str] = &["PUBMED", "REMARK", "MEDLINE", "REFERENCE", "COMMENT", "FEATURES"];
const AFTER_REMARK: &[&str] = &["PUBMED", "MEDLINE", "REFERENCE", "COMMENT", "FEATURES"];
const AFTER_COMMENT: &[&str] = &["COMMENT", "PRIMARY", "FEATURES"];

/// Returns the keyword a header line starts with, or `None` if the line is
/// a continuation line (indented by [`CONTINUATION_INDENT`] or more) or
/// blank. Sub-keywords such as `  ORGANISM` or `   PUBMED` are indented by
/// a few spaces and still count as keyword lines.
fn keyword_of(line: &str) -> Option<&str> {
    let after_indent = line.trim_start_matches(' ');
    let indent = line.len() - after_indent.len();
    if indent >= CONTINUATION_INDENT || after_indent.trim().is_empty() {
        return None;
    }
    let end = after_indent
        .find(|c: char| c.is_whitespace())
        .unwrap_or(after_indent.len());
    Some(&after_indent[..end])
}

/// Consumes everything up to (but not including) the first following
/// keyword line whose keyword is one of `tags`, returning the consumed text
/// and leaving the input positioned on that keyword (after its
/// indentation).
///
/// Only keyword lines are considered (see [`keyword_of`]), and the keyword
/// has to match a whole word -- so a tag name that occurs by chance in
/// free text, for example inside an amino-acid `/translation` (GenBank
/// keywords are made of letters that are also one-letter residue codes) or
/// in the indented body of a `COMMENT`, is not mistaken for the next field.
/// Lines are scanned in order, so the *earliest* matching keyword wins.
fn parse_till_any_line_start<'a>(input: &'a str, tags: &[&str]) -> IResult<&'a str, &'a str> {
    let mut search_from = 0usize;
    loop {
        let nl_offset = input[search_from..]
            .find('\n')
            .ok_or_else(|| nom::Err::Error(Error::new(input, ErrorKind::TakeUntil)))?;
        let line_start = search_from + nl_offset + 1;
        if line_start >= input.len() {
            return Err(nom::Err::Error(Error::new(input, ErrorKind::TakeUntil)));
        }
        let line_end = input[line_start..]
            .find('\n')
            .map(|i| line_start + i)
            .unwrap_or(input.len());
        let line = &input[line_start..line_end];
        if let Some(word) = keyword_of(line) {
            if tags.contains(&word) {
                let tag_pos = line_start + (line.len() - line.trim_start_matches(' ').len());
                return Ok((&input[tag_pos..], &input[..tag_pos]));
            }
        }
        search_from = line_start;
    }
}

/// [`parse_till_any_line_start`] for a single tag.
fn parse_till_line_start<'a>(input: &'a str, tag_name: &str) -> IResult<&'a str, &'a str> {
    parse_till_any_line_start(input, &[tag_name])
}

/// Cuts a captured field's raw text at the first keyword line after its
/// first line, dropping keywords this parser does not model (`PID`,
/// `SEGMENT`, `MEDLINE`, `PRIMARY`, ...) that sit between two known fields.
fn truncate_at_keyword_line(raw: &str) -> &str {
    let mut line_start = match raw.find('\n') {
        Some(i) => i + 1,
        None => return raw,
    };
    while line_start < raw.len() {
        let line_end = raw[line_start..]
            .find('\n')
            .map(|i| line_start + i)
            .unwrap_or(raw.len());
        if keyword_of(&raw[line_start..line_end]).is_some() {
            return &raw[..line_start];
        }
        line_start = line_end + 1;
    }
    raw
}

/// Splits `input` at the start of the first following keyword line,
/// returning the field text (the current line plus its continuation lines)
/// and the rest. The rest is empty if no keyword line follows.
fn split_at_next_keyword_line(input: &str) -> (&str, &str) {
    let mut line_start = match input.find('\n') {
        Some(i) => i + 1,
        None => return (input, ""),
    };
    while line_start < input.len() {
        let line_end = input[line_start..]
            .find('\n')
            .map(|i| line_start + i)
            .unwrap_or(input.len());
        if keyword_of(&input[line_start..line_end]).is_some() {
            return (&input[..line_start], &input[line_start..]);
        }
        line_start = line_end + 1;
    }
    (input, "")
}

/// Collapses a field's raw multi-line text (as captured by
/// [`parse_till_line_start`], which keeps embedded newlines and indentation)
/// down to single-spaced text: splits on any whitespace run and rejoins
/// with single spaces.
fn normalize_ws(s: &str) -> String {
    s.split_whitespace().collect::<Vec<_>>().join(" ")
}

/// `true` for a token that looks like the `LOCUS` date (`01-JAN-1980`, or
/// a placeholder such as `yyyy/mon/dd`).
fn looks_like_locus_date(token: &str) -> bool {
    token.len() >= 9 && (token.contains('-') || token.contains('/'))
}

/// `true` for a molecule-type token (`DNA`, `mRNA`, `ds-DNA`, `NA`, ...).
fn looks_like_molecule_type(token: &str) -> bool {
    let upper = token.to_ascii_uppercase();
    upper.ends_with("DNA") || upper.ends_with("RNA") || upper == "NA" || upper == "AA"
}

/// `true` for a three-letter GenBank division code (`PLN`, `BCT`, `CON`, ...).
fn looks_like_division(token: &str) -> bool {
    token.len() == 3
        && token.chars().all(|c| c.is_ascii_uppercase())
        && !looks_like_molecule_type(token)
}

/// Parses the `LOCUS` line into a [`Locus`].
///
/// Name, length and unit always come first. The remaining fields --
/// molecule type, topology, division, date -- are frequently missing in
/// real files (protein records have no molecule type, older records no
/// topology, some exporters write neither division nor date), so they are
/// recognised by their shape, from the end of the line backwards, and any
/// field that is absent is left as an empty string.
fn parse_locus(input: &str) -> IResult<&str, Locus> {
    let (input, _) = tag("LOCUS")(input)?;
    let (input, _) = space1(input)?;

    let (input, name) = parse_word(input)?;
    let (input, _) = space1(input)?;

    let (input, length) = parse_u64(input)?;
    let (input, _) = space1(input)?;

    let (input, unit) = parse_word(input)?;
    let (input, rest_of_line) = parse_till_eol(input)?;
    let (input, _) = multispace0(input)?;

    let mut tokens: Vec<&str> = rest_of_line.split_whitespace().collect();
    let date = match tokens.last() {
        Some(t) if looks_like_locus_date(t) => tokens.pop().unwrap_or(""),
        _ => "",
    };
    let division = match tokens.last() {
        Some(t) if looks_like_division(t) => tokens.pop().unwrap_or(""),
        _ => "",
    };
    let topology = match tokens.last() {
        Some(t) if t.eq_ignore_ascii_case("linear") || t.eq_ignore_ascii_case("circular") => {
            tokens.pop().unwrap_or("")
        }
        _ => "",
    };
    let molecule_type = tokens.join(" ");

    Ok((input,
        Locus{
            name: name.to_string(),
            length,
            unit: unit.to_string(),
            molecule_type,
            topology: topology.to_string(),
            division: division.to_string(),
            date: date.to_string(),
            }
        )
    )
}

/// Turns the lone `.` that GenBank writes for an unknown value into an
/// empty string.
fn placeholder_to_empty(value: String) -> String {
    if value == "." { String::new() } else { value }
}

/// Single-rank lineages that, unlike every longer lineage, contain no `;`
/// (e.g. a record whose whole lineage line is just `Viruses.`).
const SINGLE_RANK_LINEAGES: &[&str] = &[
    "Bacteria", "Archaea", "Eukaryota", "Viruses", "Viroids", "Unclassified",
    "cellular organisms", "other sequences", "unclassified sequences",
];

/// Parses the `SOURCE`/`ORGANISM` block into a [`Source`].
///
/// Both the `SOURCE` free-text line and the `ORGANISM` scientific name can
/// wrap onto continuation lines in real GenBank/RefSeq files; this reads
/// each one across as many lines as needed instead of assuming it fits on
/// a single physical line. Either may also be empty, and the taxonomy
/// lineage may be missing altogether (synthetic constructs, exported
/// plasmid maps), in which case `organism_taxonomy` is empty.
fn parse_source(input: &str) -> IResult<&str, Source> {
    let (input, _) = tag("SOURCE")(input)?;
    let (input, _) = space0(input)?;
    let (input, source_name_raw) = parse_till_any_line_start(input, AFTER_SOURCE_NAME)?;
    let name = placeholder_to_empty(normalize_ws(truncate_at_keyword_line(source_name_raw)));

    if !input.starts_with("ORGANISM") {
        return Ok((
            input,
            Source { name, organism: String::new(), organism_taxonomy: Vec::new() },
        ));
    }
    let (input, _) = tag("ORGANISM")(input)?;
    let (input, _) = space0(input)?;

    // The block ends at the next keyword line (REFERENCE, COMMENT, ...),
    // so nothing outside it can be mistaken for part of the lineage.
    let (block, input) = split_at_next_keyword_line(input);
    let mut lines = block.lines();

    // The organism's scientific name never contains a ';'; every taxonomy
    // line does (bar the single-rank lineages above). The first such line
    // marks where the name ends and the lineage begins, however many
    // lines the name itself wrapped onto.
    let mut organism_parts: Vec<&str> = vec![lines.next().unwrap_or("").trim()];
    let mut taxonomy_parts: Vec<&str> = Vec::new();
    for line in lines {
        let text = line.trim();
        if text.is_empty() || text == "." {
            continue;
        }
        let single_rank = SINGLE_RANK_LINEAGES.contains(&text.trim_end_matches('.'));
        if !taxonomy_parts.is_empty() || text.contains(';') || single_rank {
            taxonomy_parts.push(text);
        } else {
            organism_parts.push(text);
        }
    }

    let taxonomy_raw = taxonomy_parts.join(" ");
    let taxonomy = taxonomy_raw
        .trim_end_matches('.')
        .split(';')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(ToString::to_string)
        .collect::<Vec<String>>();

    Ok((
        input,
        Source {
            name,
            organism: placeholder_to_empty(normalize_ws(&organism_parts.join(" "))),
            organism_taxonomy: taxonomy,
        },
    ))
}

/// Parses one `REFERENCE` block into a [`Reference`].
///
/// Handles both `AUTHORS` and the consortium-authored `CONSRTM` variant
/// (either may be absent, as may `TITLE`), and loops to pick up an
/// arbitrary number of trailing `PUBMED`/`REMARK` lines (either, both, or
/// neither may be present, in either order) before the next section
/// starts. Obsolete `MEDLINE` lines are skipped.
fn parse_reference(input: &str) -> IResult<&str, Reference> {
    let (input, _) = tag("REFERENCE")(input)?;
    let (input, _) = space0(input)?;
    // The number is occasionally missing (`REFERENCE   .` in some
    // exported files); such a reference gets number 0.
    let (input, number_raw) = opt(parse_u64).parse(input)?;
    let number = number_raw.unwrap_or(0) as u32;
    let (input, _) = opt(space1).parse(input)?;
    let (input, range_candidate) = parse_till_eol(input)?;
    let (input, _) = multispace1(input)?;

    let range = if range_candidate.trim().starts_with('(') {
        range_candidate.trim().to_string()
    } else {
        String::new()
    };

    let input = input.trim_start_matches(|c: char| c.is_whitespace());

    let (input, authors_raw) = if input.starts_with("AUTHORS") || input.starts_with("CONSRTM") {
        let (input, _) = if input.starts_with("AUTHORS") {
            tag("AUTHORS")(input)?
        } else {
            tag("CONSRTM")(input)?
        };
        parse_till_any_line_start(input, &["TITLE", "JOURNAL"])?
    } else {
        (input, "")
    };

    let (input, title_raw) = if input.starts_with("TITLE") {
        let (input, _) = tag("TITLE")(input)?;
        parse_till_line_start(input, "JOURNAL")?
    } else {
        (input, "")
    };

    let (input, _) = tag("JOURNAL")(input)?;
    let (mut input, journal_raw) = parse_till_any_line_start(input, AFTER_JOURNAL)?;

    let mut pubmed: Option<String> = None;
    let mut remark: Option<String> = None;

    loop {
        if input.starts_with("PUBMED") {
            let (next, (_, _, id, _)) =
                (tag("PUBMED"), space1, parse_till_eol, opt(multispace1)).parse(input)?;
            pubmed = Some(id.trim().to_string());
            input = next;
            continue;
        }

        if input.starts_with("REMARK") {
            let (next, (_, _, remark_raw)) = (
                tag("REMARK"),
                space1,
                |i| parse_till_any_line_start(i, AFTER_REMARK),
            )
                .parse(input)?;
            remark = Some(normalize_ws(truncate_at_keyword_line(remark_raw)));
            input = next;
            continue;
        }

        if input.starts_with("MEDLINE") {
            let (next, _) = (tag("MEDLINE"), parse_till_eol, opt(multispace1)).parse(input)?;
            input = next;
            continue;
        }

        break;
    }

    let authors = normalize_ws(truncate_at_keyword_line(authors_raw));
    let title = normalize_ws(truncate_at_keyword_line(title_raw));
    let journal = normalize_ws(truncate_at_keyword_line(journal_raw));

    Ok((
        input,
        Reference {
            number,
            range: range.trim().to_string(),
            authors,
            title,
            journal,
            pubmed,
            remark,
        },
    ))
}

/// Parses the whole header -- `LOCUS` through `COMMENT` -- into a [`Header`].
///
/// This is the entry point used by both the standalone `parse_raw`
/// Python function and [`crate::parser::parser::parse_genbank_record`]
/// (which calls this first, then hands the remaining input off to feature
/// parsing). `LOCUS` must come first; the other sections are expected in
/// GenBank order (`DEFINITION`, `ACCESSION`, `VERSION`, `DBLINK`/`DBSOURCE`,
/// `KEYWORDS`, `SOURCE`/`ORGANISM`, `REFERENCE` (zero or more), `COMMENT`)
/// and are each detected by peeking at the next tag rather than assumed to
/// exist, because files exported by other tools and some older records
/// leave several of them out or leave them empty. A section that is absent
/// gets an empty value.
///
/// # Errors
/// Returns a `nom` parse error if the `LOCUS` line is malformed, or if a
/// section that is present doesn't have the expected structure.
pub fn parse_header(input: &str) -> IResult<&str, Header> {
    let (input, locus) = parse_locus(input)?;

    let (input, description) = if input.starts_with("DEFINITION") {
        let (input, _) = tag("DEFINITION")(input)?;
        let (input, _) = space0(input)?;
        let (input, description_raw) = parse_till_any_line_start(input, AFTER_DEFINITION)?;
        (input, normalize_ws(truncate_at_keyword_line(description_raw)))
    } else {
        (input, String::new())
    };

    let (input, accession) = if input.starts_with("ACCESSION") {
        let (input, _) = tag("ACCESSION")(input)?;
        let (input, _) = space0(input)?;
        let (input, accession_raw) = parse_till_any_line_start(input, AFTER_ACCESSION)?;
        let accession = truncate_at_keyword_line(accession_raw)
            .split_whitespace()
            .map(ToString::to_string)
            .collect::<Vec<String>>();
        (input, accession)
    } else {
        (input, Vec::new())
    };

    let (input, version) = if input.starts_with("VERSION") {
        let (input, _) = tag("VERSION")(input)?;
        let (input, _) = space0(input)?;
        let (input, version_raw) = parse_till_eol(input)?;
        let (input, _) = multispace0(input)?;
        (input, version_raw.trim().to_string())
    } else {
        (input, String::new())
    };

    let mut input = input;
    let mut datasource: Option<String> = None;
    let mut dblink_items: Vec<String> = Vec::new();

    // DBSOURCE and DBLINK are both optional and either order is accepted;
    // loop until neither tag matches next.
    loop {
        if input.starts_with("DBSOURCE") {
            let (next, (_, _, ds_raw)) = (
                tag("DBSOURCE"),
                space0,
                |i| parse_till_any_line_start(i, AFTER_DB_FIELD),
            )
                .parse(input)?;
            datasource = Some(normalize_ws(truncate_at_keyword_line(ds_raw)));
            input = next;
            continue;
        }

        if input.starts_with("DBLINK") {
            let (next, (_, _, db_raw)) = (
                tag("DBLINK"),
                space0,
                |i| parse_till_any_line_start(i, AFTER_DB_FIELD),
            )
                .parse(input)?;

            dblink_items.extend(
                truncate_at_keyword_line(db_raw)
                    .lines()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(ToString::to_string),
            );

            input = next;
            continue;
        }

        break;
    }

    let dblink = if dblink_items.is_empty() {
        None
    } else {
        Some(dblink_items)
    };

    let (input, keywords) = if input.starts_with("KEYWORDS") {
        let (input, _) = tag("KEYWORDS")(input)?;
        let (input, _) = space0(input)?;
        let (input, keywords_raw) = parse_till_any_line_start(input, AFTER_KEYWORDS)?;
        let keywords_raw = truncate_at_keyword_line(keywords_raw);
        let keywords = if keywords_raw.trim() == "." {
            Vec::new()
        } else {
            keywords_raw
                .trim()
                .trim_end_matches('.')
                .split(';')
                .map(normalize_ws)
                .filter(|s| !s.is_empty())
                .collect::<Vec<String>>()
        };
        (input, keywords)
    } else {
        (input, Vec::new())
    };

    let (input, source) = if input.starts_with("SOURCE") {
        parse_source(input)?
    } else {
        (
            input,
            Source { name: String::new(), organism: String::new(), organism_taxonomy: Vec::new() },
        )
    };

    // Zero or more REFERENCE blocks; stop as soon as one fails to parse
    // (which happens naturally once we hit COMMENT/FEATURES instead).
    let mut references = Vec::new();
    let mut rest = input;
    while let Ok((next, reference)) = parse_reference(rest) {
        references.push(reference);
        rest = next;
    }
    if rest.starts_with("REFERENCE") {
        // The loop above only stops on a parse failure; if the next block
        // is still a REFERENCE, report why it failed instead of carrying on
        // and failing later with a less helpful message.
        parse_reference(rest)?;
    }

    // COMMENT is optional and may be repeated (some exporters write one
    // COMMENT keyword per line); repeated blocks are joined with a space.
    let mut comment_parts: Vec<String> = Vec::new();
    while rest.starts_with("COMMENT") {
        let (next, (_, _, comment_raw)) = (
            tag("COMMENT"),
            space0,
            |i| parse_till_any_line_start(i, AFTER_COMMENT),
        )
            .parse(rest)?;
        comment_parts.push(normalize_ws(truncate_at_keyword_line(comment_raw)));
        rest = next;
    }
    let comment = if comment_parts.is_empty() { None } else { Some(comment_parts.join(" ")) };

    // PRIMARY (assembly provenance of TPA/RefSeq records) is not modelled;
    // skip it so the feature table can be found.
    if rest.starts_with("PRIMARY") {
        let (next, _) = parse_till_line_start(rest, "FEATURES")?;
        rest = next;
    }

    Ok((
        rest,
        Header {
            locus,
            description,
            accession,
            version,
            dblink,
            datasource,
            keywords,
            source,
            references,
            comment,
        },
    ))
}


#[cfg(test)]
mod tests {
    use super::*;

    fn lines(parts: &[&str]) -> String {
        let mut s = parts.join("\n");
        s.push('\n');
        s
    }

    #[test]
    fn keyword_lines_are_recognised() {
        assert_eq!(keyword_of("REFERENCE   1"), Some("REFERENCE"));
        assert_eq!(keyword_of("  ORGANISM  Homo sapiens"), Some("ORGANISM"));
        assert_eq!(keyword_of("   PUBMED   123"), Some("PUBMED"));
        assert_eq!(keyword_of("            continuation REFERENCE"), None);
        assert_eq!(keyword_of("   "), None);
    }

    #[test]
    fn line_start_search_ignores_mid_line_and_continuation_matches() {
        let input = "text with REMARK inside\n            REMARK in a continuation\n  REMARK    real\n";
        let (rest, consumed) = parse_till_line_start(input, "REMARK").unwrap();
        assert!(rest.starts_with("REMARK    real"));
        assert!(consumed.contains("continuation"));
        assert!(parse_till_line_start(input, "PUBMED").is_err());
        assert!(parse_till_line_start("no newline", "X").is_err());
        assert!(parse_till_line_start("ends with newline\n", "X").is_err());
    }

    #[test]
    fn earliest_tag_wins() {
        let input = "x\n  JOURNAL   j\nREFERENCE   2\n   PUBMED   1\n";
        let (rest, _) = parse_till_any_line_start(input, &["PUBMED", "REFERENCE"]).unwrap();
        assert!(rest.starts_with("REFERENCE"));
    }

    #[test]
    fn keyword_word_must_match_exactly() {
        let input = "x\nCOMMENTS    not a comment\nCOMMENT     real\n";
        let (rest, _) = parse_till_line_start(input, "COMMENT").unwrap();
        assert!(rest.starts_with("COMMENT     real"));
    }

    #[test]
    fn truncation_drops_unknown_keywords() {
        assert_eq!(truncate_at_keyword_line("NP_1\nPID         g123\n"), "NP_1\n");
        assert_eq!(truncate_at_keyword_line("a\n            b\n"), "a\n            b\n");
        assert_eq!(truncate_at_keyword_line("single"), "single");
        assert_eq!(split_at_next_keyword_line("a\n            b\nNEXT x"), ("a\n            b\n", "NEXT x"));
        assert_eq!(split_at_next_keyword_line("a\n            b"), ("a\n            b", ""));
        assert_eq!(split_at_next_keyword_line("single"), ("single", ""));
    }

    #[test]
    fn locus_line_variants() {
        let (_, full) = parse_locus("LOCUS       NC_005816               9609 bp    DNA     circular BCT 21-JUL-2008\n").unwrap();
        assert_eq!(
            (full.name.as_str(), full.length, full.unit.as_str(), full.molecule_type.as_str(),
             full.topology.as_str(), full.division.as_str(), full.date.as_str()),
            ("NC_005816", 9609, "bp", "DNA", "circular", "BCT", "21-JUL-2008")
        );

        let (_, protein) = parse_locus("LOCUS       NP_034640     182 aa                    ROD       01-NOV-2000\n").unwrap();
        assert_eq!(protein.unit, "aa");
        assert_eq!(protein.molecule_type, "");
        assert_eq!(protein.topology, "");
        assert_eq!(protein.division, "ROD");

        let (_, old) = parse_locus("LOCUS       ATCOR66M      513 bp    mRNA            PLN       02-MAR-1992\n").unwrap();
        assert_eq!((old.molecule_type.as_str(), old.topology.as_str()), ("mRNA", ""));

        let (_, bare) = parse_locus("LOCUS       pBAD30       4923 bp    DNA   circular            \n").unwrap();
        assert_eq!((bare.molecule_type.as_str(), bare.topology.as_str(), bare.division.as_str(), bare.date.as_str()),
                   ("DNA", "circular", "", ""));

        let (_, ds) = parse_locus("LOCUS       Exported                 256 bp ds-DNA     circular SYN 24-AUG-2018\n").unwrap();
        assert_eq!(ds.molecule_type, "ds-DNA");

        let (_, no_div) = parse_locus("LOCUS       X 10 bp DNA 01-JAN-2000\n").unwrap();
        assert_eq!((no_div.molecule_type.as_str(), no_div.division.as_str()), ("DNA", ""));

        assert!(parse_locus("LOCUS       X\n").is_err());
        assert!(parse_locus("LOCUS       X abc bp\n").is_err());
    }

    #[test]
    fn source_with_wrapped_name_and_organism() {
        let input = lines(&[
            "SOURCE      chloroplast Bidens menziesii subsp. filiformis x Bidens micrantha",
            "            subsp. ctenophylla",
            "  ORGANISM  Bidens menziesii subsp. filiformis x Bidens micrantha subsp.",
            "            ctenophylla",
            "            Eukaryota; Viridiplantae; Streptophyta;",
            "            Asterales.",
            "REFERENCE   1",
        ]);
        let (rest, source) = parse_source(&input).unwrap();
        assert!(rest.starts_with("REFERENCE"));
        assert_eq!(source.name, "chloroplast Bidens menziesii subsp. filiformis x Bidens micrantha subsp. ctenophylla");
        assert_eq!(source.organism, "Bidens menziesii subsp. filiformis x Bidens micrantha subsp. ctenophylla");
        assert_eq!(source.organism_taxonomy, vec!["Eukaryota", "Viridiplantae", "Streptophyta", "Asterales"]);
    }

    #[test]
    fn source_without_taxonomy_or_values() {
        let synthetic = lines(&[
            "SOURCE      synthetic DNA construct",
            "  ORGANISM  synthetic DNA construct",
            "REFERENCE   1  (bases 1 to 10)",
        ]);
        let (rest, source) = parse_source(&synthetic).unwrap();
        assert!(rest.starts_with("REFERENCE"));
        assert_eq!(source.organism, "synthetic DNA construct");
        assert!(source.organism_taxonomy.is_empty());

        let (_, empty) = parse_source(&lines(&["SOURCE      ", "  ORGANISM  ", "COMMENT     x"])).unwrap();
        assert_eq!((empty.name.as_str(), empty.organism.as_str()), ("", ""));

        let (_, dots) = parse_source(&lines(&["SOURCE      .", "  ORGANISM  .", "            .", "FEATURES"])).unwrap();
        assert_eq!((dots.name.as_str(), dots.organism.as_str()), ("", ""));
        assert!(dots.organism_taxonomy.is_empty());

        let (_, virus) = parse_source(&lines(&["SOURCE      x", "  ORGANISM  Some virus", "            Viruses.", "FEATURES"])).unwrap();
        assert_eq!(virus.organism_taxonomy, vec!["Viruses"]);

        let name_only = lines(&["SOURCE      only a name", "FEATURES             Location/Qualifiers"]);
        let (rest, no_organism) = parse_source(&name_only).unwrap();
        assert!(rest.starts_with("FEATURES"));
        assert_eq!(no_organism.name, "only a name");
        assert_eq!(no_organism.organism, "");
    }

    #[test]
    fn reference_variants() {
        let consortium_text = lines(&[
            "REFERENCE   2  (bases 1 to 176291)",
            "  CONSRTM   NCBI Genome Project",
            "  TITLE     Direct Submission",
            "  JOURNAL   Submitted (16-JUN-2016) National Center for Biotechnology",
            "            Information, NIH, Bethesda, MD 20894, USA",
            "REFERENCE   3  (bases 1 to 176291)",
        ]);
        let (rest, consortium) = parse_reference(&consortium_text).unwrap();
        assert!(rest.starts_with("REFERENCE   3"));
        assert_eq!(consortium.number, 2);
        assert_eq!(consortium.range, "(bases 1 to 176291)");
        assert_eq!(consortium.authors, "NCBI Genome Project");
        assert_eq!(consortium.journal, "Submitted (16-JUN-2016) National Center for Biotechnology Information, NIH, Bethesda, MD 20894, USA");
        assert_eq!(consortium.pubmed, None);

        let (_, full) = parse_reference(&lines(&[
            "REFERENCE   1  (bases 1 to 180810)",
            "  AUTHORS   M Lyra,G., Iha,C.",
            "  TITLE     Phylogenomics",
            "  JOURNAL   Mol Phylogenet Evol, 107294 (2021) In press",
            "  MEDLINE   99999999",
            "   PUBMED   34419587",
            "  REMARK    Publication Status: Available-Online prior to print",
            "COMMENT     x",
        ])).unwrap();
        assert_eq!(full.journal, "Mol Phylogenet Evol, 107294 (2021) In press");
        assert_eq!(full.pubmed.as_deref(), Some("34419587"));
        assert_eq!(full.remark.as_deref(), Some("Publication Status: Available-Online prior to print"));

        let (_, untitled) = parse_reference(&lines(&[
            "REFERENCE   1",
            "  AUTHORS   Someone,A.",
            "  JOURNAL   Unpublished",
            "FEATURES             Location/Qualifiers",
        ])).unwrap();
        assert_eq!((untitled.title.as_str(), untitled.range.as_str()), ("", ""));

        let (_, unnumbered) = parse_reference(&lines(&["REFERENCE   .", "  AUTHORS   .", "  TITLE     .", "  JOURNAL   .", "FEATURES"])).unwrap();
        assert_eq!(unnumbered.number, 0);

        let (_, remark_then_medline) = parse_reference(&lines(&[
            "REFERENCE   1", "  JOURNAL   J", "  REMARK    r", "  MEDLINE   1", "COMMENT     c",
        ])).unwrap();
        assert_eq!(remark_then_medline.remark.as_deref(), Some("r"));
        assert_eq!(remark_then_medline.authors, "");
    }

    #[test]
    fn journal_does_not_swallow_later_references() {
        // Reference 1 has no PUBMED of its own; reference 2 does. The JOURNAL
        // of reference 1 must still end at REFERENCE 2.
        let input = lines(&[
            "REFERENCE   1", "  AUTHORS   A.", "  TITLE     T", "  JOURNAL   Unpublished",
            "REFERENCE   2", "  AUTHORS   B.", "  TITLE     T2", "  JOURNAL   J2", "   PUBMED   42",
            "FEATURES             Location/Qualifiers",
        ]);
        let (rest, first) = parse_reference(&input).unwrap();
        assert_eq!(first.journal, "Unpublished");
        assert_eq!(first.pubmed, None);
        let (_, second) = parse_reference(rest).unwrap();
        assert_eq!(second.pubmed.as_deref(), Some("42"));
    }

    #[test]
    fn header_with_optional_sections_missing() {
        let input = lines(&[
            "LOCUS       pBAD30       4923 bp    DNA   circular",
            "SOURCE      ",
            "  ORGANISM  ",
            "COMMENT     first comment",
            "COMMENT     second comment",
            "            continued",
            "FEATURES             Location/Qualifiers",
        ]);
        let (rest, header) = parse_header(&input).unwrap();
        assert!(rest.starts_with("FEATURES"));
        assert_eq!(header.description, "");
        assert!(header.accession.is_empty());
        assert_eq!(header.version, "");
        assert!(header.keywords.is_empty());
        assert_eq!(header.comment.as_deref(), Some("first comment second comment continued"));
    }

    #[test]
    fn header_skips_unknown_keywords() {
        let input = lines(&[
            "LOCUS       NP_001832                360 aa            linear   PRI 18-DEC-2001",
            "DEFINITION  cannabinoid receptor 2 (macrophage) [Homo sapiens].",
            "ACCESSION   NP_001832",
            "PID         g4502909",
            "VERSION     NP_001832.1  GI:4502909",
            "DBSOURCE    REFSEQ: accession NM_001841.1",
            "            continued",
            "KEYWORDS    KIN1",
            "            homology; second.",
            "SEGMENT     1 of 2",
            "SOURCE      human.",
            "  ORGANISM  Homo sapiens",
            "            Eukaryota; Metazoa.",
            "COMMENT     c",
            "PRIMARY     TPA_SPAN    PRIMARY_IDENTIFIER",
            "            1-10        X1",
            "FEATURES             Location/Qualifiers",
        ]);
        let (rest, header) = parse_header(&input).unwrap();
        assert!(rest.starts_with("FEATURES"));
        assert_eq!(header.accession, vec!["NP_001832"]);
        assert_eq!(header.version, "NP_001832.1  GI:4502909");
        assert_eq!(header.datasource.as_deref(), Some("REFSEQ: accession NM_001841.1 continued"));
        assert_eq!(header.keywords, vec!["KIN1 homology", "second"]);
        assert_eq!(header.source.name, "human.");
        assert_eq!(header.comment.as_deref(), Some("c"));
    }

    #[test]
    fn header_reports_broken_reference() {
        let input = lines(&[
            "LOCUS       X 10 bp DNA linear BCT 01-JAN-2000",
            "REFERENCE   1",
            "  AUTHORS   nobody",
            "FEATURES             Location/Qualifiers",
        ]);
        assert!(parse_header(&input).is_err());
    }
}
