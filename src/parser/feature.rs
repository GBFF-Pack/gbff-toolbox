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

fn normalize_multiline(input: &str) -> String {
    if input.lines().count() == 1 && !input.contains("  ") {
        input.to_string()
    } else {
        input.lines().map(str::trim).collect::<String>()
    }
}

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

fn parse_int_token<'a>(token: &str, err_input: &'a str) -> Result<u64, nom::Err<Error<&'a str>>> {
    token
        .parse::<u64>()
        .map_err(|_| nom::Err::Error(Error::new(err_input, ErrorKind::Digit)))
}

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

    Ok((
        rest,
        Feature {
            key: key.to_string(),
            location,
            qualifiers,
        },
    ))
}