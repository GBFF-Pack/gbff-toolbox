//! Parses every GenBank file of the Biopython test dataset and checks that
//! valid files parse (with sensible content) and invalid ones are rejected
//! with a located, readable error -- never a panic.

mod common;

use gbff_toolbox::api;
use gbff_toolbox::error::GbffError;

fn is_invalid(name: &str) -> bool {
    common::INVALID_FILES.iter().any(|(file, _)| *file == name)
}

#[test]
fn every_valid_file_parses() {
    let files = common::genbank_files();
    assert!(files.len() >= 40, "dataset looks incomplete: {} files", files.len());
    for name in files.iter().filter(|n| !is_invalid(n)) {
        let text = common::read(name);
        let records = api::parse_records(&text, true)
            .unwrap_or_else(|e| panic!("{name} failed to parse:\n{e}"));
        assert!(!records.is_empty(), "{name}: no records");
        for record in &records {
            assert!(!record.header.locus.name.is_empty(), "{name}: empty LOCUS name");
            if let Some(origin) = &record.origin {
                assert!(origin.chars().all(|c| c.is_ascii_uppercase()), "{name}: origin not uppercase letters");
                if !origin.is_empty() && record.header.locus.unit == "bp" {
                    assert_eq!(origin.len() as u64, record.header.locus.length, "{name}: origin length");
                }
            }
            for feature in &record.features {
                assert!(!feature.key.is_empty(), "{name}: empty feature key");
                assert!(!feature.location.is_empty(), "{name}: feature {} without location", feature.key);
            }
        }
        // The single-record entry point agrees with the first record.
        let first = api::parse_record(&text, true).unwrap();
        assert_eq!(first, records[0], "{name}: parse_record != parse_records[0]");
        // So does the header-only entry point.
        assert_eq!(api::parse_header(&text).unwrap(), records[0].header, "{name}: header mismatch");
    }
}

#[test]
fn invalid_files_are_rejected_with_located_errors() {
    for (name, reason) in common::INVALID_FILES {
        let text = common::read(name);
        match api::parse_record(&text, true) {
            Err(GbffError::Parse(e)) => {
                assert!(e.reason.contains(reason) || e.to_string().contains(reason), "{name}: unexpected message {e}");
                assert!(e.line.is_some() && e.column.is_some(), "{name}: error not located: {e}");
                assert_eq!(e.section.as_deref(), Some("FEATURES"), "{name}");
                assert!(e.feature.is_some(), "{name}: feature not reported");
                assert!(e.line_text.is_some(), "{name}");
                let shown = e.to_string();
                assert!(shown.len() < 1000, "{name}: message too long ({} chars)", shown.len());
            }
            other => panic!("{name}: expected a parse error, got {other:?}"),
        }
    }
}

#[test]
fn multi_record_files() {
    let cor = api::parse_records(&common::read("cor6_6.gb"), true).unwrap();
    let names: Vec<&str> = cor.iter().map(|r| r.header.locus.name.as_str()).collect();
    assert_eq!(names, ["ATCOR66M", "ATKIN2", "BNAKINI", "ARU237582", "BRRBIF72", "AF297471"]);

    // A GenBank release file starts with a banner before the first LOCUS.
    let release = api::parse_records(&common::read("gbvrl1_start.seq"), false).unwrap();
    assert_eq!(release.len(), 3);
    assert!(release.iter().all(|r| r.origin.is_none()));
}

#[test]
fn records_without_sequence() {
    // CON-division records carry a CONTIG line instead of ORIGIN.
    let con = api::parse_record(&common::read("DS830848.gb"), true).unwrap();
    assert_eq!(con.origin, None);
    let tsa = api::parse_record(&common::read("tsa_acropora.gb"), true).unwrap();
    assert_eq!(tsa.origin, None);
    // gbwithparts: CONTIG *and* ORIGIN.
    let parts = api::parse_record(&common::read("NP_416719.gbwithparts"), true).unwrap();
    assert_eq!(parts.origin.as_ref().map(|s| s.len()), Some(367));
}

#[test]
fn header_details_of_a_refseq_record() {
    let rec = api::parse_record(&common::read("NC_005816.gb"), true).unwrap();
    let h = &rec.header;
    assert_eq!(h.locus.name, "NC_005816");
    assert_eq!(h.locus.length, 9609);
    assert_eq!(h.locus.topology, "circular");
    assert_eq!(h.locus.division, "BCT");
    assert_eq!(h.accession, vec!["NC_005816"]);
    assert_eq!(h.version.split_whitespace().next(), Some("NC_005816.1"));
    assert_eq!(h.source.organism, "Yersinia pestis biovar Microtus str. 91001");
    assert_eq!(h.source.organism_taxonomy.first().map(String::as_str), Some("Bacteria"));
    assert_eq!(h.source.organism_taxonomy.last().map(String::as_str), Some("Yersinia"));
    assert!(h.references.len() >= 2);
    assert_eq!(rec.features.iter().filter(|f| f.key == "CDS").count(), 10);
}

#[test]
fn files_from_other_tools() {
    // Vector NTI export: CRLF line endings, no DEFINITION/ACCESSION/VERSION/
    // KEYWORDS, empty SOURCE/ORGANISM, one COMMENT keyword per line.
    let vnti = api::parse_record(&common::read("pBAD30.gb"), true).unwrap();
    assert_eq!(vnti.header.locus.topology, "circular");
    assert!(vnti.header.accession.is_empty());
    assert!(vnti.header.comment.as_deref().unwrap_or("").contains("Vector NTI"));
    assert_eq!(vnti.origin.as_ref().map(|s| s.len()), Some(4923));

    // Addgene/SnapGene export: unquoted multi-word values, origin-spanning ranges.
    let addgene = api::parse_record(&common::read("addgene-plasmid-39296-sequence-49545.gbk"), true).unwrap();
    let label = addgene.features.iter()
        .flat_map(|f| &f.qualifiers)
        .find(|q| q.key == "label")
        .and_then(|q| q.value.clone());
    assert_eq!(label.as_deref(), Some("kanMX"));
    assert!(addgene.features.iter().any(|f| f.location.iter().any(|l| l.start > l.end)));
}
