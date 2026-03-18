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
use crate::strand::{StrandType, StrandQual};

fn normalize_multiline(input: &str) -> String {
    input.lines().map(str::trim).collect::<String>()
}

fn parse_location_from_line(input: &str) -> IResult<&str, Vec<Location>> {
    // First, it should scan the first words before getting to the location
    // Location in GBFF Feature looks like this:
    // 1. Complete: 1..5028
    // 2. Complement: complement(1..5028)
    // 3. 5' Partial:  <1..206
    // 4. 3' Partial: 4821..>5028
    // 5. 5' Partial and 3' Partial ending: <1..>206
    let (input, loc_raw) = take_while1(|c: char| !c.is_whitespace())(input)?;
    let mut loc_string = loc_raw.to_string();
    let mut loc_type = StrandType::Complete; // As default, let's assume that strand is complete
    let mut loc_qual = StrandQual::Complete;

    // Check for complement at first
    if loc_string.starts_with("complement(") && loc_string.ends_with(')') {
        loc_type = StrandType::Complementary;
        loc_string = loc_string["complement(".len()..loc_string.len() - 1].to_string();
    }

    let parts: Vec<&str> = if loc_string.starts_with("join(") && loc_string.ends_with(')') {
        let inner = &loc_string["join(".len()..loc_string.len() - 1];
        inner
            .split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .collect()
    } else {
        vec![loc_string.as_str()]
    };

    let mut locations = Vec::new();
    
    for part in parts {
        let mut part_string = part.to_string();
        
        if part_string.contains('<') && loc_string.contains('>') {
            loc_qual = StrandQual::Partial;
        } else if part_string.contains('<') {
            loc_qual = StrandQual::Partial5;
        } else if part_string.contains('>') {
            loc_qual = StrandQual::Partial3;
        }
        part_string = part_string.replace(['<', '>'], "");
    
        // After processing, identify the start and the end.
    
        let (start_raw, end_raw) = part_string
            .split_once("..")
            .ok_or_else(|| nom::Err::Error(Error::new(input, ErrorKind::Tag)))?;
    
        let start: u64 = start_raw
            .parse()
            .map_err(|_| nom::Err::Error(Error::new(input, ErrorKind::Digit)))?;
    
        let end: u64 = end_raw
            .parse()
            .map_err(|_| nom::Err::Error(Error::new(input, ErrorKind::Digit)))?;
        
        locations.push(Location {
            start,
            end,
            strand_type: loc_type,
            strand_qual: loc_qual,
        });
    }
    Ok((
        input,
        locations,
    ))
}

fn parse_qualifier(input: &str) -> IResult<&str, Qualifier> {
    // Qualifier form is as follows:
    // 1. /key="value"
    // 2. /key
    // 3. /key=1
    let (input, _) = tag("/")(input)?;
    let (input, key) = take_while1(|c: char| c != '=' && !c.is_whitespace())(input)?;

    let (input, value) = opt(preceded(
        tag("="),
        alt((
            preceded(tag("\""), terminated(take_until("\""), tag("\""))),
            take_while1(|c: char| !c.is_whitespace()),
        )),
    ))
        .parse(input)?;

    Ok((
        input,
        Qualifier {
            key: key.to_string(),
            value: value.map(normalize_multiline),
        },
    ))

}

pub fn parse_feature(input: &str) -> IResult<&str, Feature> {
    // Feature line looks like this:
    // source          1..5028
    //     /organism="Saccharomyces cerevisiae"
    //     /mol_type="genomic DNA"
    //     /db_xref="taxon:4932"
    //     /chromosome="IX"
    // mRNA ...

    // take tag and location first

    let input = input.trim_start_matches(|c: char| c.is_whitespace());
    let (input, key) = take_while1(|c: char| !c.is_whitespace())(input)?;
    let (input, _) = space1(input)?;
    let (input, location) = parse_location_from_line(input)?;

    let mut qualifiers = Vec::new();
    let mut rest = input;

    loop{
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


