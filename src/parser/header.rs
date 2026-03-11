use nom::{
    bytes::complete::{tag, take_till, take_while1, take_until},
    combinator::{opt},
    character::complete::{space1, u64 as parse_u64, multispace1},
    IResult,
    Parser
};

use crate::models::{Locus, Source, Reference, Header};

fn parse_word(input: &str) -> IResult<&str, &str>{
    take_while1(|c: char| !c.is_whitespace())(input)
}

fn parse_till_eol(input: &str) -> IResult<&str, &str>{
    take_till(|c| c == '\n')(input)
}

fn parse_till_content<'a>(input: &'a str, input_after: &str) -> IResult<&'a str, &'a str>{
    take_until(input_after)(input)
}

pub fn parse_locus(input: &str) -> IResult<&str, Locus> {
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

pub fn parse_source(input: &str) -> IResult<&str, Source> {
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

pub fn parse_reference(input: &str) -> IResult<&str, Reference> {
    let (input, _) = tag("REFERENCE")(input)?;
    let (input, _) = space1(input)?;
    let (input, number_raw) = parse_u64(input)?;
    let number = number_raw as u32;
    let (input, _) = space1(input)?;
    let (input, range) = parse_till_eol(input)?;
    let (input, _) = multispace1(input)?;

    let (input, _) = tag("AUTHORS")(input)?;
    let (input, authors_raw) = parse_till_content(input, "TITLE")?;

    let authors = authors_raw
        .split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(ToString::to_string)
        .collect::<Vec<String>>();

    let (input, _) = tag("TITLE")(input)?;
    let (input, title) = parse_till_content(input, "JOURNAL")?;

    let (input, _) = tag("JOURNAL")(input)?;
    let (input, journal) = parse_till_content(input, "PUBMED")
        .or_else(|_| parse_till_content(input, "REFERENCE"))
        .or_else(|_| parse_till_content(input, "COMMENT"))
        .or_else(|_| parse_till_content(input, "FEATURES"))?;

    let (input, pubmed_raw) =
        opt((tag("PUBMED"), space1, parse_till_eol, opt(multispace1))).parse(input)?;

    let pubmed = pubmed_raw.map(|(_, _, id, _)| id.trim().to_string());

    Ok((
        input,
        Reference {
            number,
            range: range.trim().to_string(),
            authors,
            title: title.trim().replace('\n', " "),
            journal: journal.trim().replace('\n', " "),
            pubmed
        },
    ))
}

pub fn parse_header(input: &str) -> IResult<&str, Header> {
    let (input, locus) = parse_locus(input)?;

    let (input, _) = tag("DEFINITION")(input)?;
    let (input, _) = space1(input)?;
    let (input, description_raw) = parse_till_content(input, "ACCESSION")?;
    let description = description_raw.trim().replace('\n', " ");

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

    let (input, datasource_raw) = opt((
        tag("DBSOURCE"),
        space1,
        |i| parse_till_content(i, "KEYWORDS"),
    )).parse(input)?;
    let datasource = datasource_raw.map(|(_, _, ds)| ds.trim().replace('\n', " "));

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

    let mut references = Vec::new();
    let mut rest = input;
    while let Ok((next, reference)) = parse_reference(rest) {
        references.push(reference);
        rest = next;
    }

    let (rest, comment_raw) = opt((
        tag("COMMENT"),
        space1,
        |i| parse_till_content(i, "FEATURES"),
    )).parse(rest)?;
    let comment = comment_raw.map(|(_, _, id)| id.trim().replace('\n', " "));

    Ok((
        rest,
        Header {
            locus,
            description,
            accession,
            version,
            datasource,
            keywords,
            source,
            references,
            comment,
        },
    ))
}

