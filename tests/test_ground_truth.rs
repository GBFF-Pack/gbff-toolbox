//! Compares extracted sequences with NCBI's own FASTA files for the same
//! records (`.fna`, `.ffn`, `.faa` in the dataset): nucleotide against
//! nucleotide, protein against protein.

mod common;

use gbff_toolbox::api;
use gbff_toolbox::parser::parser::parse_selected_region;

fn qualifier<'a>(feature: &'a gbff_toolbox::models::Feature, key: &str) -> Option<&'a str> {
    feature.qualifiers.iter().find(|q| q.key == key).and_then(|q| q.value.as_deref())
}

#[test]
fn origin_matches_ncbi_genome_fasta() {
    let rec = api::parse_record(&common::read("NC_005816.gb"), true).unwrap();
    let fna = common::read_fasta("NC_005816.fna");
    assert_eq!(fna.len(), 1);
    assert_eq!(rec.origin.as_deref(), Some(fna[0].1.as_str()));
}

#[test]
fn cds_nucleotides_match_ncbi_ffn() {
    let rec = api::parse_record(&common::read("NC_005816.gb"), true).unwrap();
    let origin = rec.origin.as_deref().unwrap();
    let expected = common::read_fasta("NC_005816.ffn");
    let cds: Vec<_> = rec.features.iter().filter(|f| f.key == "CDS").collect();
    assert_eq!(cds.len(), expected.len());
    for (feature, (header, sequence)) in cds.iter().zip(&expected) {
        let extracted = parse_selected_region(origin, &feature.location);
        assert_eq!(&extracted, sequence, "CDS for {header}");
    }
}

#[test]
fn translations_match_ncbi_faa() {
    for (gb, faa) in [("NC_005816.gb", "NC_005816.faa"), ("NC_000932.gb", "NC_000932.faa")] {
        let rec = api::parse_record(&common::read(gb), false).unwrap();
        let proteins = common::proteins_by_id(faa);
        let mut checked = 0;
        for feature in rec.features.iter().filter(|f| f.key == "CDS") {
            let id = qualifier(feature, "protein_id").expect("protein_id");
            let translation = qualifier(feature, "translation").expect("translation");
            assert_eq!(Some(translation), proteins.get(id).map(String::as_str), "{gb}: {id}");
            checked += 1;
        }
        assert_eq!(checked, proteins.len(), "{gb}: every protein checked");
    }
}

#[test]
fn trans_spliced_and_reverse_strand_cds() {
    // NC_000932 (Arabidopsis chloroplast) has rps12 split across both
    // strands: join(complement(69611..69724),139856..140087,140625..140650).
    let rec = api::parse_record(&common::read("NC_000932.gb"), true).unwrap();
    let origin = rec.origin.as_deref().unwrap();
    let rps12: Vec<_> = rec
        .features
        .iter()
        .filter(|f| f.key == "CDS" && qualifier(f, "gene") == Some("rps12"))
        .collect();
    assert!(!rps12.is_empty());
    for feature in rps12 {
        let nt = parse_selected_region(origin, &feature.location);
        assert_eq!(nt.len() % 3, 0, "rps12 CDS length is a multiple of 3");
        assert!(nt.starts_with("ATG"), "rps12 starts with a start codon");
        assert!(["TAA", "TAG", "TGA"].iter().any(|stop| nt.ends_with(stop)), "rps12 ends with a stop codon");
    }
}

#[test]
fn between_and_within_locations_extract_nothing() {
    let rec = api::parse_record(&common::read("NC_005816.gb"), true).unwrap();
    let origin = rec.origin.as_deref().unwrap();
    let between: Vec<_> = rec
        .features
        .iter()
        .filter(|f| f.location.iter().any(|l| l.location_atom_kind == gbff_toolbox::enums::LocationAtomKind::Between))
        .collect();
    assert!(!between.is_empty());
    for feature in between {
        assert_eq!(parse_selected_region(origin, &feature.location), "");
    }
}
