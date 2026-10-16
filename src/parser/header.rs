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
    bytes::complete::{tag, take_till, take_while1, take_until},
    combinator::{opt},
    character::complete::{space1, u64 as parse_u64, multispace1},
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

/// Consumes everything up to (but not including) the next occurrence of
/// `input_after`. Used throughout to grab a field's raw text by naming
/// whatever tag is expected to follow it (e.g. "everything up to
/// `ACCESSION`" for the `DEFINITION` field).
fn parse_till_content<'a>(input: &'a str, input_after: &str) -> IResult<&'a str, &'a str>{
    take_until(input_after)(input)
}

/// Collapses a field's raw multi-line text (as captured by
/// [`parse_till_content`], which keeps embedded newlines and indentation)
/// down to single-spaced text: splits on any whitespace run and rejoins
/// with single spaces.
fn normalize_ws(s: &str) -> String {
    s.split_whitespace().collect::<Vec<_>>().join(" ")
}

/// Parses the `LOCUS` line into a [`Locus`].
///
/// Expects the fixed GenBank column order: name, length, unit, molecule
/// type, topology, division, date -- each whitespace-separated. This does
/// not tolerate a field being missing (unlike most other header parsers
/// here, which handle optional sections); a `LOCUS` line short a field will
/// fail to parse.
fn parse_locus(input: &str) -> IResult<&str, Locus> {
    let (input, _) = tag("LOCUS")(input)?;
    let (input, _) = space1(input)?;

    let (input, name) = parse_word(input)?;
    let (input, _) = space1(input)?;

    let (input, length) = parse_u64(input)?;
    let (input, _) = space1(input)?;

    let (input, unit) = parse_word(input)?;
    let (input, _) = space1(input)?;

    let (input, molecule_type) = parse_word(input)?;
    let (input, _) = space1(input)?;

    let (input, topology) = parse_word(input)?;
    let (input, _) = space1(input)?;

    let (input, division) = parse_word(input)?;
    let (input, _) = space1(input)?;

    let (input, date) = parse_word(input)?;
    let (input, _) = multispace1(input)?;


    Ok((input,
        Locus{
            name: name.to_string(),
            length,
            unit: unit.to_string(),
            molecule_type: molecule_type.to_string(),
            topology: topology.to_string(),
            division: division.to_string(),
            date: date.to_string(),
            }
        )
    )
}

/// Parses the `SOURCE`/`ORGANISM` block into a [`Source`].
///
/// The taxonomy lines following `ORGANISM` are read up to whichever of
/// `REFERENCE`, `COMMENT`, or `FEATURES` comes next (tried in that order),
/// since a file may have zero `REFERENCE` blocks and/or no `COMMENT`.
fn parse_source(input: &str) -> IResult<&str, Source> {
    let (input, _) = tag("SOURCE")(input)?;
    let (input, _) = space1(input)?;
    let (input, source_name) = parse_till_eol(input)?;
    let (input, _) = multispace1(input)?;

    let (input, _) = tag("ORGANISM")(input)?;
    let (input, _) = space1(input)?;
    let (input, organism) = parse_till_eol(input)?;
    let (input, _) = multispace1(input)?;

    let (input, taxonomy_raw) = parse_till_content(input, "REFERENCE")
        .or_else(|_| parse_till_content(input, "COMMENT"))
        .or_else(|_| parse_till_content(input, "FEATURES"))?;

    let taxonomy = taxonomy_raw
        .split(';')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(ToString::to_string)
        .collect::<Vec<String>>();

    Ok((
        input,
        Source {
            name: source_name.to_string(),
            organism: organism.to_string(),
            organism_taxonomy: taxonomy,
        },
    ))
}

/// Parses one `REFERENCE` block into a [`Reference`].
///
/// Handles both `AUTHORS` and the consortium-authored `CONSRTM` variant,
/// and loops to pick up an arbitrary number of trailing `PUBMED`/`REMARK`
/// lines (either, both, or neither may be present, in either order) before
/// the next section starts.
fn parse_reference(input: &str) -> IResult<&str, Reference> {
    let (input, _) = tag("REFERENCE")(input)?;
    let (input, _) = space1(input)?;
    let (input, number_raw) = parse_u64(input)?;
    let number = number_raw as u32;
    let (input, _) = opt(space1).parse(input)?;
    let (input, range_candidate) = parse_till_eol(input)?;
    let (input, _) = multispace1(input)?;

    let range = if range_candidate.trim().starts_with('(') {
        range_candidate.trim().to_string()
    } else {
        String::new()
    };

    let input = input.trim_start_matches(|c: char| c.is_whitespace());

    let (input, _) = if input.starts_with("AUTHORS") {
        tag("AUTHORS")(input)?
    } else {
        tag("CONSRTM")(input)?
    };
    let (input, authors_raw) = parse_till_content(input, "TITLE")?;

    let (input, _) = tag("TITLE")(input)?;
    let (input, title_raw) = parse_till_content(input, "JOURNAL")?;

    let (input, _) = tag("JOURNAL")(input)?;
    let (mut input, journal_raw) = parse_till_content(input, "PUBMED")
        .or_else(|_| parse_till_content(input, "REMARK"))
        .or_else(|_| parse_till_content(input, "REFERENCE"))
        .or_else(|_| parse_till_content(input, "COMMENT"))
        .or_else(|_| parse_till_content(input, "FEATURES"))?;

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
                |i| parse_till_content(i, "PUBMED")
                    .or_else(|_| parse_till_content(i, "REFERENCE"))
                    .or_else(|_| parse_till_content(i, "COMMENT"))
                    .or_else(|_| parse_till_content(i, "FEATURES")),
            )
                .parse(input)?;
            remark = Some(normalize_ws(remark_raw));
            input = next;
            continue;
        }

        break;
    }

    let authors = normalize_ws(authors_raw);
    let title = normalize_ws(title_raw);
    let journal = normalize_ws(journal_raw);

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
/// parsing). Required sections (`LOCUS`, `DEFINITION`, `ACCESSION`,
/// `VERSION`, `KEYWORDS`, `SOURCE`/`ORGANISM`) must be present in that
/// order; `DBSOURCE`, `DBLINK`, `REFERENCE` (zero or more), and `COMMENT`
/// are all optional and are detected by peeking at the next tag rather than
/// assumed to exist.
///
/// # Errors
/// Returns a `nom` parse error if any *required* section's tag or expected
/// structure isn't found.
pub fn parse_header(input: &str) -> IResult<&str, Header> {
    let (input, locus) = parse_locus(input)?;

    let (input, _) = tag("DEFINITION")(input)?;
    let (input, _) = space1(input)?;
    let (input, description_raw) = parse_till_content(input, "ACCESSION")?;
    let description = normalize_ws(description_raw);

    let (input, _) = tag("ACCESSION")(input)?;
    let (input, _) = space1(input)?;
    let (input, accession_raw) = parse_till_content(input, "VERSION")?;
    let accession = accession_raw
        .split_whitespace()
        .map(ToString::to_string)
        .collect::<Vec<String>>();

    let (input, _) = tag("VERSION")(input)?;
    let (input, _) = space1(input)?;
    let (input, version_raw) = parse_till_eol(input)?;
    let version = version_raw.trim().to_string();
    let (input, _) = multispace1(input)?;

    let mut input = input;
    let mut datasource: Option<String> = None;
    let mut dblink_items: Vec<String> = Vec::new();

    // DBSOURCE and DBLINK are both optional and either order is accepted;
    // loop until neither tag matches next.
    loop {
        if input.starts_with("DBSOURCE") {
            let (next, (_, _, ds_raw)) = (
                tag("DBSOURCE"),
                space1,
                |i| {
                    parse_till_content(i, "DBLINK")
                        .or_else(|_| parse_till_content(i, "KEYWORDS"))
                },
            )
                .parse(input)?;
            datasource = Some(ds_raw.trim().replace('\n', ""));
            input = next;
            continue;
        }

        if input.starts_with("DBLINK") {
            let (next, (_, _, db_raw)) = (
                tag("DBLINK"),
                space1,
                |i| {
                    parse_till_content(i, "DBSOURCE")
                        .or_else(|_| parse_till_content(i, "KEYWORDS"))
                },
            )
                .parse(input)?;

            dblink_items.extend(
                db_raw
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

    let (input, _) = tag("KEYWORDS")(input)?;
    let (input, _) = space1(input)?;
    let (input, keywords_raw) = parse_till_content(input, "SOURCE")?;
    let keywords = if keywords_raw.trim() == "." {
        Vec::new()
    } else {
        keywords_raw
            .trim_end_matches('.')
            .split(';')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToString::to_string)
            .collect::<Vec<String>>()
    };

    let (input, source) = parse_source(input)?;

    // Zero or more REFERENCE blocks; stop as soon as one fails to parse
    // (which happens naturally once we hit COMMENT/FEATURES instead).
    let mut references = Vec::new();
    let mut rest = input;
    while let Ok((next, reference)) = parse_reference(rest) {
        references.push(reference);
        rest = next;
    }

    // COMMENT is fully optional -- `opt` makes a missing COMMENT a non-error.
    let (rest, comment_raw) = opt((
        tag("COMMENT"),
        space1,
        |i| parse_till_content(i, "FEATURES"),
    )).parse(rest)?;
    let comment = comment_raw.map(|(_, _, c)| normalize_ws(c));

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

