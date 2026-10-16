//! Parses one entry of the `FEATURES` table (key, location, and
//! `/qualifiers`) into a [`Feature`].
//!
//! The tricky part of this module is the location grammar:
//! `complement(...)`, `join(...)`, and `order(...)` can nest arbitrarily
//! (e.g. `join(complement(1..10),complement(20..30))` or
//! `complement(join(1..10,20..30))`), and a feature's location can itself
//! span multiple physical lines before the first `/qualifier` starts. The
//! parsing here is hand-rolled (recursive descent for the
//! `complement`/`join`/`order` wrapping, `nom` for token-level parsing)
//! rather than a single `nom` grammar, because tracking paren depth across
//! possibly-multiple lines is awkward to express as pure combinators.

use nom::{
    bytes::complete::{tag, take_while1, take_until},
    branch::alt,
    character::complete::{space1},
    combinator::{opt},
    sequence::{preceded, terminated},
    IResult,
    Parser,
    error::{Error, ErrorKind},
};

use crate::models::{Feature, Qualifier, Location};
use crate::enums::{StrandType, StrandQual, LocationAtomKind, LocationGroupKind};

/// Collapses a qualifier value that was written across multiple indented
/// continuation lines (e.g. a long `/note="..."`) back into one string.
///
/// Single-line values with no double-space run are returned unchanged (the
/// common case, left untouched to avoid any surprise whitespace collapsing
/// on plain values); anything else has each line trimmed and the lines
/// joined with no separator, since GenBank wraps prose by breaking
/// mid-word/mid-space rather than at soft-wrap boundaries a simple `join("
/// ")` would assume.
fn normalize_multiline(input: &str) -> String {
    if input.lines().count() == 1 && !input.contains("  ") {
        input.to_string()
    } else {
        input.lines().map(str::trim).collect::<String>()
    }
}

/// Splits the comma-separated inner content of a `join(...)`/`order(...)`
/// into its top-level parts, respecting nested parentheses (so a comma
/// inside a nested `complement(...)` doesn't split there).
///
/// E.g. `"complement(1..10),20..30"` -> `["complement(1..10)", "20..30"]`.
/// Empty parts (from trailing/stray commas) are dropped.
fn split_location(input: &str) -> Vec<&str> {
    let mut output = Vec::new();
    let mut start = 0usize;
    let mut depth = 0usize;

    for (i, character) in input.char_indices() {
        match character {
            '(' => depth += 1,
            ')' => depth = depth.saturating_sub(1),
            ',' if depth == 0 => {
                output.push(input[start..i].trim());
                start = i+1;
            }
            _ => {}
        }
    }
    output.push(input[start..].trim());
    output.into_iter().filter(|x| !x.is_empty()).collect()
}

/// Parses a bare integer token, mapping a failure to a `nom` error anchored
/// at `err_input` (the outer location string) rather than `token` itself,
/// so parse errors point at something the caller can locate in the
/// original input.
fn parse_int_token<'a>(token: &str, err_input: &'a str) -> Result<u64, nom::Err<Error<&'a str>>> {
    token
        .parse::<u64>()
        .map_err(|_| nom::Err::Error(Error::new(err_input, ErrorKind::Digit)))
}

/// Parses one leaf location atom (not a `complement`/`join`/`order`
/// wrapper) -- a range (`n..m`), a between-site (`n^m`), a within-site
/// (`n.m`), or a single point (`n`) -- and pushes the resulting [`Location`]
/// onto `output`.
///
/// Also derives [`StrandQual`] from whether the atom contains `<` and/or
/// `>` partial-endpoint markers, and strips those markers before parsing
/// the numeric coordinates. The four shapes are tried in order (range,
/// between, within, single) via `split_once` on `".."`, `'^'`, then `'.'` --
/// note a within-site (`n.m`, single dot) is only reached if the range
/// check (`".."`,  two dots) didn't match first, so ranges are correctly
/// preferred over within-sites despite both containing `.`.
fn parse_location_atom<'a>(
    atom: &str,
    strand_type: StrandType,
    group_kind: LocationGroupKind,
    output: &mut Vec<Location>,
    err_input: &'a str,
) -> Result<(), nom::Err<Error<&'a str>>> {
    let has_left = atom.contains('<');
    let has_right = atom.contains('>');

    let strand_qual = match (has_left, has_right) {
        (true, true) => StrandQual::Partial,
        (true, false) => StrandQual::Partial5,
        (false, true) => StrandQual::Partial3,
        _ => StrandQual::Complete,
    };

    // 2. Range (e.g., 9161..>9875)
    if let Some((start_raw, end_raw)) = atom.split_once("..") {
        // Trim AFTER splitting so we catch inner arrows!
        let clean_start = start_raw.trim_matches(|c| c == '<' || c == '>');
        let clean_end = end_raw.trim_matches(|c| c == '<' || c == '>');

        let start = parse_int_token(clean_start, err_input)?;
        let end = parse_int_token(clean_end, err_input)?;
        output.push(Location {
            start,
            end,
            location_atom_kind: LocationAtomKind::Range,
            location_group_kind: group_kind,
            strand_type,
            strand_qual,
        });
        return Ok(());
    }

    // 3. Between (e.g., 123^124)
    if let Some((start_raw, end_raw)) = atom.split_once('^') {
        let clean_start = start_raw.trim_matches(|c| c == '<' || c == '>');
        let clean_end = end_raw.trim_matches(|c| c == '<' || c == '>');

        let start = parse_int_token(clean_start, err_input)?;
        let end = parse_int_token(clean_end, err_input)?;
        output.push(Location {
            start,
            end,
            location_atom_kind: LocationAtomKind::Between,
            location_group_kind: group_kind,
            strand_type,
            strand_qual,
        });
        return Ok(());
    }

    // 4. Within (e.g., 123.125)
    if let Some((start_raw, end_raw)) = atom.split_once('.') {
        let clean_start = start_raw.trim_matches(|c| c == '<' || c == '>');
        let clean_end = end_raw.trim_matches(|c| c == '<' || c == '>');

        let start = parse_int_token(clean_start, err_input)?;
        let end = parse_int_token(clean_end, err_input)?;
        output.push(Location {
            start,
            end,
            location_atom_kind: LocationAtomKind::Within,
            location_group_kind: group_kind,
            strand_type,
            strand_qual,
        });
        return Ok(());
    }

    // 5. Single point (e.g., <123)
    let clean_point = atom.trim_matches(|c| c == '<' || c == '>');
    let point = parse_int_token(clean_point, err_input)?;
    output.push(Location {
        start: point,
        end: point,
        location_atom_kind: LocationAtomKind::Single,
        location_group_kind: group_kind,
        strand_type,
        strand_qual,
    });

    Ok(())
}

/// Recursively resolves `complement(...)`/`join(...)`/`order(...)` wrapping
/// around a location expression, pushing one or more [`Location`]s onto
/// `output` as it bottoms out at leaf atoms.
///
/// - `complement(inner)`: recurses into `inner` with `strand_type` flipped
///   to [`StrandType::Complementary`]. Note this means a `complement(...)`
///   nested *inside* a `join(...)` correctly marks only that one part as
///   complementary (the mixed-strand / trans-spliced case), since
///   `strand_type` is threaded through the recursion rather than fixed at
///   the top.
/// - `join(inner)` / `order(inner)`: splits `inner` on top-level commas via
///   [`split_location`] and recurses into each part with `location_group`
///   set accordingly ([`LocationGroupKind::Join`] /
///   [`LocationGroupKind::Order`]).
/// - Anything else: not a wrapper, so it's a leaf -- delegates to
///   [`parse_location_atom`].
fn parse_location_expression<'a>(
    expr: &str,
    strand_type: StrandType,
    location_group: LocationGroupKind,
    output: &mut Vec<Location>,
    err_input: &'a str,
) -> Result<(), nom::Err<Error<&'a str>>> {
    let loc = expr.trim();

    if loc.starts_with("complement(") && loc.ends_with(')') {
        let inner = &loc["complement(".len()..loc.len() - 1];
        return parse_location_expression(
            inner,
            StrandType::Complementary,
            location_group,
            output,
            err_input,
        );
    }

    if loc.starts_with("join(") && loc.ends_with(')') {
        let inner = &loc["join(".len()..loc.len() - 1];
        for part in split_location(inner) {
            parse_location_expression(
                part,
                strand_type,
                LocationGroupKind::Join,
                output,
                err_input,
            )?;
        }
        return Ok(());
    }

    if loc.starts_with("order(") && loc.ends_with(')') {
        let inner = &loc["order(".len()..loc.len() - 1];
        for part in split_location(inner) {
            parse_location_expression(
                part,
                strand_type,
                LocationGroupKind::Order,
                output,
                err_input,
            )?;
        }
        return Ok(());
    }

    parse_location_atom(loc, strand_type, location_group, output, err_input)
}

/// Reads a feature's location field off the front of `input` -- which may
/// be a single token or may span several physical lines -- and parses it
/// into one or more [`Location`]s.
///
/// GenBank feature locations are usually one whitespace-delimited token,
/// but a long `join(...)` with many parts gets wrapped across multiple
/// indented lines with no `/qualifier` marker distinguishing "still part of
/// the location" from "next qualifier" except paren balance. So this reads
/// the first token, and if its parentheses are already balanced (`depth <=
/// 0`) and it doesn't end in a trailing comma, treats it as the whole
/// location; otherwise it keeps consuming whitespace-delimited tokens
/// (tracking paren depth across all of them) until depth returns to zero
/// and the accumulated text doesn't end in a comma, or a `/` (the next
/// qualifier) is reached.
fn parse_location_from_line(input: &str) -> IResult<&str, Vec<Location>> {
    let (next_input, first_part) = take_while1(|c: char| !c.is_whitespace())(input)?;

    let mut depth: i32 = 0;
    for &b in first_part.as_bytes() {
        if b == b'(' { depth += 1; }
        else if b == b')' { depth -= 1; }
    }

    if depth <= 0 && !first_part.ends_with(',') {
        let mut output = Vec::new();
        parse_location_expression(
            first_part,
            StrandType::Original,
            LocationGroupKind::Single,
            &mut output,
            input,
        )?;
        return Ok((next_input, output));
    }

    let mut rest = next_input;
    let mut loc_raw = String::with_capacity(128);
    loc_raw.push_str(first_part);

    loop {
        let cursor = rest.trim_start_matches(|c: char| c.is_whitespace());

        if cursor.starts_with('/') || cursor.is_empty() {
            break;
        }

        let (next, part) = take_while1(|c: char| !c.is_whitespace())(cursor)?;
        loc_raw.push_str(part);

        for &b in part.as_bytes() {
            if b == b'(' { depth += 1; }
            else if b == b')' { depth -= 1; }
        }

        rest = next;

        if depth <= 0 && !loc_raw.ends_with(',') {
            break;
        }
    }

    let mut output = Vec::new();
    parse_location_expression(
        &loc_raw,
        StrandType::Original,
        LocationGroupKind::Single,
        &mut output,
        rest,
    )?;

    Ok((rest, output))
}

/// Consumes everything up to the matching close-paren for an already-open
/// paren group, tracking nested depth so an inner `(...)` doesn't end the
/// match early. Used for qualifiers like `/anticodon=(pos:1..3,aa:Leu)`
/// whose value itself contains parens/commas that a plain `take_until(")")`
/// would mishandle.
fn parse_paren_content(input: &str) -> IResult<&str, &str> {
    let mut depth = 0i32;

    for (i, ch) in input.char_indices() {
        match ch {
            '(' => depth += 1,
            ')' => {
                if depth == 0 {
                    return Ok((&input[i..], &input[..i]));
                }
                depth -= 1;
            }
            _ => {}
        }
    }

    Err(nom::Err::Error(Error::new(input, ErrorKind::TakeUntil)))
}

/// Parses one `/key=value` (or bare `/key`) qualifier line into a
/// [`Qualifier`].
///
/// `/anticodon=(...)` and `/transl_except=(...)` are special-cased to use
/// [`parse_paren_content`] for their value (since their value is itself a
/// parenthesized, comma-containing expression rather than a plain quoted
/// string or bare token); every other qualifier's value is either a
/// double-quoted string (quotes stripped) or a single unquoted token. A
/// qualifier with no `=value` at all (e.g. `/pseudo`, `/trans_splicing`)
/// gets `value: None`. Multi-line values are collapsed via
/// [`normalize_multiline`].
fn parse_qualifier(input: &str) -> IResult<&str, Qualifier> {
    let (input, _) = tag("/")(input)?;
    let (input, key) = take_while1(|c: char| c != '=' && !c.is_whitespace())(input)?;

    let (input, value) = if key == "anticodon" || key == "transl_except" {
        opt(preceded(
            tag("="),
            preceded(
                tag("("),
                terminated(parse_paren_content, tag(")")),
            ),
        ))
            .parse(input)?
    } else {
        opt(preceded(
            tag("="),
            alt((
                preceded(tag("\""), terminated(take_until("\""), tag("\""))),
                take_while1(|c: char| !c.is_whitespace()),
            )),
        ))
            .parse(input)?
    };

    Ok((
        input,
        Qualifier {
            key: key.to_string(),
            value: value.map(normalize_multiline),
        },
    ))
}

/// Aggregates a feature's per-atom [`StrandType`]s (see
/// [`crate::models::Location::strand_type`]) into one feature-level
/// [`StrandType`] (see [`crate::models::Feature::strand_type`]):
/// [`StrandType::Original`] if none of `locations` is complementary,
/// [`StrandType::Complementary`] if *all* of them are, and
/// [`StrandType::Mixed`] otherwise -- i.e. a `join(...)` whose parts don't
/// all agree on strand, such as a trans-spliced gene split across both
/// strands.
fn classify_strand(locations: &[Location]) -> StrandType {
    let complementary_count = locations.iter()
        .filter(|l| l.strand_type == StrandType::Complementary)
        .count();
    match complementary_count {
        0 => StrandType::Original,
        n if n == locations.len() => StrandType::Complementary,
        _ => StrandType::Mixed,
    }
}

/// Parses one whole `FEATURES` table entry -- key, location, and all
/// `/qualifiers` -- into a [`Feature`].
///
/// Called in a loop by
/// [`crate::parser::parser::parse_genbank_record`], once per entry, until
/// the next thing in the input isn't a feature anymore (`ORIGIN`, `//`, or
/// end of input). Leading whitespace/indentation before the key is
/// trimmed; the key is read as the first whitespace-delimited token, the
/// location via [`parse_location_from_line`], and then qualifiers are
/// read one by one via [`parse_qualifier`] for as long as the remaining
/// input (after trimming) starts with `/`. The feature's overall
/// [`crate::models::Feature::strand_type`] is derived from the parsed
/// locations via [`classify_strand`].
pub fn parse_feature(input: &str) -> IResult<&str, Feature> {
    let input = input.trim_start_matches(|c: char| c.is_whitespace());
    let (input, key) = take_while1(|c: char| !c.is_whitespace())(input)?;
    let (input, _) = space1(input)?;
    let (input, location) = parse_location_from_line(input)?;

    let mut qualifiers = Vec::new();
    let mut rest = input;

    loop {
        let cursor = rest.trim_start_matches(|c: char| c.is_whitespace());
        if !cursor.starts_with('/') {
            rest = cursor;
            break;
        }
        let (next, qualifier) = parse_qualifier(cursor)?;
        qualifiers.push(qualifier);
        rest = next;
    }

    let strand_type = classify_strand(&location);

    Ok((
        rest,
        Feature {
            key: key.to_string(),
            location,
            qualifiers,
            strand_type,
        },
    ))
}
