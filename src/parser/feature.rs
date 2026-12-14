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
    bytes::complete::{tag, take_while1},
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
/// Single-line values are returned unchanged (the common case, left
/// untouched to avoid any surprise whitespace collapsing on plain values).
/// For anything else each line is trimmed and the lines are joined with a
/// single space, because qualifier text is normally wrapped at a blank; a
/// value that was wrapped in the middle of a word therefore gets a space at
/// the break. `/translation` values have their spaces removed afterwards
/// (see `parser::normalize_feature_qualifiers`).
fn normalize_multiline(input: &str) -> String {
    if !input.contains('\n') {
        input.to_string()
    } else {
        input
            .lines()
            .map(str::trim)
            .filter(|line| !line.is_empty())
            .collect::<Vec<_>>()
            .join(" ")
    }
}

/// Reads a quoted qualifier value whose opening `"` has already been
/// consumed, returning the raw text between the quotes (still containing
/// any `""` escapes and line breaks) and the input after the closing quote.
///
/// The value ends on the first line whose last non-blank character is a
/// `"` -- this is how quoted values are wrapped in GenBank flat files.
/// Embedded quotes are written doubled (`""`). Fails with
/// [`ErrorKind::Escaped`] if a new feature or the end of the feature table
/// is reached first; this is a
/// `nom::Err::Failure`, so the caller does not go on to try reading the
/// text as an unquoted value instead.
fn parse_quoted_value(input: &str) -> IResult<&str, &str> {
    let mut line_start = 0usize;
    loop {
        let line_end = input[line_start..]
            .find('\n')
            .map(|i| line_start + i)
            .unwrap_or(input.len());
        let line = &input[line_start..line_end];

        if line_start > 0 && starts_new_entry(line) {
            return Err(nom::Err::Failure(Error::new(input, ErrorKind::Escaped)));
        }

        let trimmed = line.trim_end();
        if trimmed.ends_with('"') {
            let close = line_start + trimmed.len() - 1;
            return Ok((&input[close + 1..], &input[..close]));
        }

        if line_end >= input.len() {
            return Err(nom::Err::Failure(Error::new(input, ErrorKind::Escaped)));
        }
        line_start = line_end + 1;
    }
}

/// `true` if a continuation line of a quoted qualifier value is actually
/// the start of something else: a new feature key (indented 5 spaces) or a
/// top-level section (no indent). A line that merely looks like a new
/// `/qualifier=` is *not* a boundary: free-text values such as
/// `/note="/prediction=(...)"` legitimately contain such lines.
fn starts_new_entry(line: &str) -> bool {
    if line.trim().is_empty() {
        return false;
    }
    let after_indent = line.trim_start_matches(' ');
    let indent = line.len() - after_indent.len();
    indent < 21
}

/// Reads an unquoted qualifier value: everything up to the end of the line
/// (e.g. `/codon_start=1`, `/transl_table=11`, or a free-text
/// `/label=TEF promoter` as written by some exporters). A bare `/note=`
/// gives an empty value.
fn parse_unquoted_value(input: &str) -> IResult<&str, &str> {
    let line_end = input.find('\n').unwrap_or(input.len());
    let value = input[..line_end].trim_end();
    Ok((&input[value.len()..], value))
}

/// Picks a single coordinate out of a legacy `one-of(a,b,...)` position:
/// the smallest choice for a start and the largest for an end, so the
/// resulting range covers every alternative.
fn parse_one_of<'a>(token: &str, is_start: bool, err_input: &'a str) -> Result<u64, nom::Err<Error<&'a str>>> {
    let inner = token
        .trim_start_matches("one-of(")
        .trim_end_matches(')');
    let mut choices = Vec::new();
    for part in inner.split(',') {
        choices.push(parse_int_token(part.trim(), err_input)?);
    }
    let picked = if is_start { choices.iter().min() } else { choices.iter().max() };
    picked
        .copied()
        .ok_or_else(|| nom::Err::Error(Error::new(err_input, ErrorKind::Digit)))
}

/// Parses one endpoint of a location atom, accepting the plain integer
/// form as well as the legacy `one-of(...)` form.
fn parse_endpoint<'a>(token: &str, is_start: bool, err_input: &'a str) -> Result<u64, nom::Err<Error<&'a str>>> {
    if token.starts_with("one-of(") {
        parse_one_of(token, is_start, err_input)
    } else {
        parse_int_token(token, err_input)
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
    // A location that points into another record is written
    // `ACCESSION.VERSION:coordinates` (e.g. `AL121804.2:41..610` inside a
    // `join(...)` that spans several entries). Keep the accession and parse
    // the coordinates as usual; those bases are not part of this record's
    // ORIGIN, so sequence extraction skips such atoms.
    let (remote, atom) = match atom.rsplit_once(':') {
        Some((accession, coordinates)) => (Some(accession.trim().to_string()), coordinates),
        None => (None, atom),
    };

    let has_left = atom.contains('<');
    let has_right = atom.contains('>');

    let strand_qual = match (has_left, has_right) {
        (true, true) => StrandQual::Partial,
        (true, false) => StrandQual::PartialStart,
        (false, true) => StrandQual::PartialEnd,
        _ => StrandQual::Complete,
    };

    // 2. Range (e.g., 9161..>9875)
    if let Some((start_raw, end_raw)) = atom.split_once("..") {
        // Trim AFTER splitting so we catch inner arrows!
        let clean_start = start_raw.trim_matches(|c| c == '<' || c == '>');
        let clean_end = end_raw.trim_matches(|c| c == '<' || c == '>');

        let start = parse_endpoint(clean_start, true, err_input)?;
        let end = parse_endpoint(clean_end, false, err_input)?;
        output.push(Location {
            start,
            end,
            location_atom_kind: LocationAtomKind::Range,
            location_group_kind: group_kind,
            strand_type,
            strand_qual,
            remote,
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
            remote,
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
            remote,
        });
        return Ok(());
    }

    // 5. Single point (e.g., <123)
    let clean_point = atom.trim_matches(|c| c == '<' || c == '>');
    let point = parse_endpoint(clean_point, true, err_input)?;
    output.push(Location {
        start: point,
        end: point,
        location_atom_kind: LocationAtomKind::Single,
        location_group_kind: group_kind,
        strand_type,
        strand_qual,
        remote,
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
///   the top. The parts produced for `inner` are then reversed, because on
///   the complementary strand they are read in the opposite order: after
///   this, `complement(join(1..10,20..30))` is stored as `20..30, 1..10`,
///   exactly like `join(complement(20..30),complement(1..10))`, and every
///   location is stored in the order its parts are assembled.
/// - `join(inner)` / `order(inner)` / `bond(inner)`: splits `inner` on
///   top-level commas via [`split_location`] and recurses into each part
///   with `location_group` set accordingly ([`LocationGroupKind::Join`] /
///   [`LocationGroupKind::Order`]; `bond` is grouped like `order`).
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
        let first_part = output.len();
        
        parse_location_expression(
            inner,
            StrandType::Complementary,
            location_group,
            output,
            err_input,
        )?;
        output[first_part..].reverse();
        return Ok(());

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

    // `bond(...)` (disulfide bonds etc. in protein records) lists related
    // residues the same way `order(...)` does, so it is grouped the same way.
    let group_prefix = if loc.starts_with("order(") {
        Some("order(")
    } else if loc.starts_with("bond(") {
        Some("bond(")
    } else {
        None
    };
    if let (Some(prefix), true) = (group_prefix, loc.ends_with(')')) {
        let inner = &loc[prefix.len()..loc.len() - 1];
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
/// double-quoted string (quotes stripped, doubled `""` turned back into
/// `"`; see [`parse_quoted_value`]) or an unquoted value running to the
/// end of the line. A qualifier with no `=value` at all (e.g. `/pseudo`,
/// `/trans_splicing`) gets `value: None`. Multi-line values are collapsed
/// via [`normalize_multiline`].
///
/// Anything other than whitespace left on the qualifier's last line (e.g.
/// `/product "text"` with the `=` missing) is reported as an error
/// ([`ErrorKind::Verify`]) rather than silently misread as the next entry.
fn parse_qualifier(input: &str) -> IResult<&str, Qualifier> {
    let (input, _) = tag("/")(input)?;
    let (input, key) = take_while1(|c: char| c != '=' && !c.is_whitespace())(input)?;

    let (input, value) = if (key == "anticodon" || key == "transl_except") && input.starts_with("=(") {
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
                preceded(tag("\""), parse_quoted_value),
                parse_unquoted_value,
            )),
        ))
            .parse(input)?
    };

    let line_end = input.find('\n').unwrap_or(input.len());
    if !input[..line_end].trim().is_empty() {
        return Err(nom::Err::Error(Error::new(input, ErrorKind::Verify)));
    }

    Ok((
        input,
        Qualifier {
            key: key.to_string(),
            value: value.map(|v| normalize_multiline(v).replace("\"\"", "\"")),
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
/// the next line isn't indented anymore (`ORIGIN`, `CONTIG`, `//`, ...) or
/// the input ends. Leading whitespace/indentation before the key is
/// trimmed; the key is read as the first whitespace-delimited token, the
/// location via `parse_location_from_line`, and then qualifiers are
/// read one by one via `parse_qualifier` for as long as the remaining
/// input (after trimming) starts with `/`. The feature's overall
/// [`crate::models::Feature::strand_type`] is derived from the parsed
/// locations via `classify_strand`.
pub fn parse_feature(input: &str) -> IResult<&str, Feature> {
    let input = input.trim_start_matches(|c: char| c.is_whitespace());
    let (input, key) = take_while1(|c: char| !c.is_whitespace())(input)?;
    let line_end = input.find('\n').unwrap_or(input.len());
    if input[..line_end].trim().is_empty() {
        // A feature key with nothing after it on the line: the mandatory
        // location is missing.
        return Err(nom::Err::Error(Error::new(input, ErrorKind::NonEmpty)));
    }
    let (input, _) = space1(input)?;
    let (input, location) = parse_location_from_line(input)?;

    let mut qualifiers = Vec::new();
    let mut rest = input;

    loop {
        let cursor = rest.trim_start_matches(|c: char| c.is_whitespace());
        if !cursor.starts_with('/') {
            // Leave the line break and indentation in place: the caller
            // uses them to tell the next feature (indented) apart from the
            // next top-level section (not indented).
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

#[cfg(test)]
mod tests {
    use super::*;

    fn locations(text: &str) -> Vec<Location> {
        let (_, locs) = parse_location_from_line(text).expect("location should parse");
        locs
    }

    #[test]
    fn simple_atoms() {
        let range = locations("<1..>206\n");
        assert_eq!((range[0].start, range[0].end), (1, 206));
        assert_eq!(range[0].location_atom_kind, LocationAtomKind::Range);
        assert_eq!(range[0].strand_qual, StrandQual::Partial);
        assert_eq!(locations("<5..9\n")[0].strand_qual, StrandQual::PartialStart);
        assert_eq!(locations("5..>9\n")[0].strand_qual, StrandQual::PartialEnd);

        let single = locations("42\n");
        assert_eq!((single[0].start, single[0].end, single[0].location_atom_kind.clone()), (42, 42, LocationAtomKind::Single));

        let between = locations("5933^5934\n");
        assert_eq!((between[0].start, between[0].end, between[0].location_atom_kind.clone()), (5933, 5934, LocationAtomKind::Between));

        let within = locations("102.110\n");
        assert_eq!(within[0].location_atom_kind, LocationAtomKind::Within);
    }

    #[test]
    fn compound_locations() {
        let mixed = locations("join(complement(69611..69724),139856..140650)\n");
        assert_eq!(mixed.len(), 2);
        assert_eq!(mixed[0].strand_type, StrandType::Complementary);
        assert_eq!(mixed[1].strand_type, StrandType::Original);
        assert!(mixed.iter().all(|l| l.location_group_kind == LocationGroupKind::Join));
        assert_eq!(classify_strand(&mixed), StrandType::Mixed);

        let reverse = locations("complement(join(1..10,20..30))\n");
        assert!(reverse.iter().all(|l| l.strand_type == StrandType::Complementary));
        assert_eq!(classify_strand(&reverse), StrandType::Complementary);
        assert_eq!(classify_strand(&locations("1..2\n")), StrandType::Original);

        let order = locations("order(1,5,9)\n");
        assert_eq!(order.len(), 3);
        assert!(order.iter().all(|l| l.location_group_kind == LocationGroupKind::Order));

        let bond = locations("bond(23,45)\n");
        assert_eq!(bond.len(), 2);
        assert_eq!(bond[0].location_group_kind, LocationGroupKind::Order);
    }

    #[test]
    fn location_wrapped_over_several_lines() {
        let text = "join(3462..3615,3698..3978,4876..502\n                     8,5141..5332)\n                     /gene=\"x\"\n";
        let (rest, locs) = parse_location_from_line(text).unwrap();
        assert_eq!(locs.len(), 4);
        assert_eq!((locs[2].start, locs[2].end), (4876, 5028));
        assert!(rest.trim_start().starts_with("/gene"));
    }

    #[test]
    fn remote_and_one_of_locations() {
        let remote = locations("join(153490..154269,AL121804.2:41..610)\n");
        assert_eq!(remote[0].remote, None);
        assert_eq!(remote[1].remote.as_deref(), Some("AL121804.2"));
        assert_eq!((remote[1].start, remote[1].end), (41, 610));

        let one_of = locations("one-of(1888,1901)..2200\n");
        assert_eq!((one_of[0].start, one_of[0].end), (1888, 2200));
        let one_of_end = locations("10..one-of(20,30)\n");
        assert_eq!(one_of_end[0].end, 30);
        assert!(parse_location_from_line("one-of(a,b)..5\n").is_err());
    }

    #[test]
    fn invalid_locations_are_errors() {
        assert!(parse_location_from_line("complement(-2..492)\n").is_err());
        assert!(parse_location_from_line("abc\n").is_err());
        assert!(parse_location_from_line("1..x\n").is_err());
    }

    #[test]
    fn split_location_respects_parentheses() {
        assert_eq!(split_location("complement(1..10),20..30,"), vec!["complement(1..10)", "20..30"]);
    }

    #[test]
    fn qualifier_values() {
        let (_, q) = parse_qualifier("/gene=\"rps12\"\n").unwrap();
        assert_eq!((q.key.as_str(), q.value.as_deref()), ("gene", Some("rps12")));

        let (_, flag) = parse_qualifier("/pseudo\n").unwrap();
        assert_eq!(flag.value, None);

        let (_, number) = parse_qualifier("/codon_start=1\n").unwrap();
        assert_eq!(number.value.as_deref(), Some("1"));

        let (_, label) = parse_qualifier("/label=TEF promoter\n").unwrap();
        assert_eq!(label.value.as_deref(), Some("TEF promoter"));

        let (_, empty) = parse_qualifier("/note=\n").unwrap();
        assert_eq!(empty.value.as_deref(), Some(""));

        let (_, empty_quoted) = parse_qualifier("/note=\"\"\n").unwrap();
        assert_eq!(empty_quoted.value.as_deref(), Some(""));

        let (_, escaped) = parse_qualifier("/note=\"\"\"This\"\" is \"\"already\"\" \"\"escaped\"\"\"\n").unwrap();
        assert_eq!(escaped.value.as_deref(), Some("\"This\" is \"already\" \"escaped\""));

        let (_, anticodon) = parse_qualifier("/anticodon=(pos:complement(4251..4253),aa:Leu,seq:caa)\n").unwrap();
        assert_eq!(anticodon.value.as_deref(), Some("pos:complement(4251..4253),aa:Leu,seq:caa"));

        let (_, quoted_anticodon) = parse_qualifier("/anticodon=\"(pos:1..3,aa:Leu)\"\n").unwrap();
        assert_eq!(quoted_anticodon.value.as_deref(), Some("(pos:1..3,aa:Leu)"));
    }

    #[test]
    fn multiline_qualifier_values_join_with_spaces() {
        let text = "/note=\"yeast selectable marker conferring kanamycin \n                     resistance (Wach et al., 1994)\"\n";
        let (_, q) = parse_qualifier(text).unwrap();
        assert_eq!(q.value.as_deref(), Some("yeast selectable marker conferring kanamycin resistance (Wach et al., 1994)"));

        let starts_on_next_line = "/note=\"\n                     text\"\n";
        let (_, q) = parse_qualifier(starts_on_next_line).unwrap();
        assert_eq!(q.value.as_deref(), Some("text"));

        let slash_line = "/note=\"/prediction=(a);\n                     /prediction=(b)\"\n";
        let (_, q) = parse_qualifier(slash_line).unwrap();
        assert_eq!(q.value.as_deref(), Some("/prediction=(a); /prediction=(b)"));
    }

    #[test]
    fn broken_qualifiers_are_errors() {
        let unterminated = "/note=\"no closing quote\n     gene            1..10\n";
        assert!(matches!(parse_qualifier(unterminated), Err(nom::Err::Failure(_))));
        assert!(parse_qualifier("/note=\"never closed").is_err());
        let missing_equals = "/product \"text\"\n";
        assert!(matches!(
            parse_qualifier(missing_equals),
            Err(nom::Err::Error(Error { code: ErrorKind::Verify, .. }))
        ));
        assert!(parse_paren_content("no closing").is_err());
    }

    #[test]
    fn whole_feature() {
        let text = "     CDS             complement(1..9)\n                     /gene=\"x\"\n                     /translation=\"MK\n                     L\"\n     gene            1..9\n";
        let (rest, feature) = parse_feature(text).unwrap();
        assert_eq!(feature.key, "CDS");
        assert_eq!(feature.strand_type, StrandType::Complementary);
        assert_eq!(feature.qualifiers.len(), 2);
        assert!(rest.starts_with('\n'));
        assert!(rest.trim_start().starts_with("gene"));
    }

    #[test]
    fn feature_without_location_is_an_error() {
        let text = "     misc_feature\n                     /note=\"x\"\n";
        assert!(matches!(
            parse_feature(text),
            Err(nom::Err::Error(Error { code: ErrorKind::NonEmpty, .. }))
        ));
    }

    #[test]
    fn normalize_multiline_cases() {
        assert_eq!(normalize_multiline("single  line"), "single  line");
        assert_eq!(normalize_multiline("a \n   b\n\n   c"), "a b c");
    }
}
