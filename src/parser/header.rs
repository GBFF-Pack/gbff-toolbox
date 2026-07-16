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

fn normalize_ws(s: &str) -> String {
    s.split_whitespace().collect::<Vec<_>>().join(" ")
}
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

