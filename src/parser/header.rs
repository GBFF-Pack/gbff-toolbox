use nom::{
    bytes::complete::{tag, take_till, take_while1},
    character::complete::{space1, u64 as parse_u64, multispace1},
    sequence::terminated,
    IResult,
};
use crate::models::Locus;

fn parse_word(input: &str) -> IResult<&str, &str>{
    take_while1(|c: char| !c.is_whitespace())(input)
}

pub fn parse_locus(input: &str) -> IResult<&str, Locus> {
    /// LOCUS EXAMPLE
    /// LOCUS       NC_000913             4641652 bp    DNA     circular BCT 01-JAN-1980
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

