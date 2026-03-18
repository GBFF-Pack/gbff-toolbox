use nom::{
    bytes::complete::{tag, take_until, take_till},
    combinator::{opt},
    IResult,
    Parser,
    error::{Error, ErrorKind},
};
use crate::models::{GenbankRecord, Feature};
use crate::parser::{header, feature};

fn normalize_feature_qualifiers(feature: &mut Feature) {
    for q in &mut feature.qualifiers {
        if q.key == "translation" {
            if let Some(v) = &mut q.value {
                *v = v.split_whitespace().collect::<String>();
            }
        }
    }
}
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

fn parse_origin(input: &str) -> IResult<&str, String>{
    let (input, _) = tag("ORIGIN")(input)?;
    let (input, _) = take_till(|c| c == '\n')(input)?;
    let (input, _) = opt(tag("\n")).parse(input)?;

    let mut sequence = String::new();
    let mut rest = input;

    loop {
        let cursor = rest.trim_start_matches(|c: char| c.is_whitespace());

        if cursor.starts_with("//") || cursor.is_empty() {
            rest = cursor;
            break;
        }

        let (next, line) = take_until("\n")(cursor)?;
        let clean_line: String = line.chars().filter(|c| c.is_ascii_alphabetic()).collect();
        sequence.push_str(&clean_line);
        rest = next;
    }

    Ok((rest, sequence.to_uppercase()))
}
