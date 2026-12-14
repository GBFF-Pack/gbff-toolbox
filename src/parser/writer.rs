//! Serializes parsed [`crate::models`] types out to disk, in the formats the
//! Python-facing API supports (`save_header`, `save_record`,
//! `save_selected_fasta` in `lib.rs`), and formats FASTA output with
//! NCBI-style definition lines ([`ncbi_fasta_header`], [`format_fasta`]).
//!
//! Every function that writes takes a destination `path` and returns
//! `Result<(), String>` -- the string is the operating system's error
//! message, which `lib.rs` turns into a `GBFFWriteError` naming the path.

use crate::enums::{LocationAtomKind, LocationGroupKind, StrandQual, StrandType};
use crate::models::{Feature, GenbankRecord, Header, Location};
use std::fs::File;
use std::io::{BufWriter, Write};

/// Writes a [`Header`] to `path` as pretty-printed JSON.
pub fn save_header_json(header: &Header, path: &str) -> Result<(), String> {
    let file =  File::create(path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::new(file);
    serde_json::to_writer_pretty(&mut writer, &header).map_err(|e| e.to_string())
}

/// Writes a [`Header`] to `path` as a flat two-column (`field\tvalue`) TSV.
///
/// This is a summary view, not a lossless dump: list-valued fields
/// (`accession`, `keywords`, `organism_taxonomy`) are joined with `"; "`
/// into a single cell, and only the reference *count* is written, not each
/// [`crate::models::Reference`]'s fields -- use [`save_header_json`] if you
/// need those.
pub fn save_header_tsv(header: &Header, path: &str) -> Result<(), String> {
    let file =  File::create(path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::new(file);
    
    writeln!(writer, "field\tvalue").map_err(|e| e.to_string())?;
    writeln!(writer, "locus_name\t{}", header.locus.name).map_err(|e| e.to_string())?;
    writeln!(writer, "locus_length\t{}", header.locus.length).map_err(|e| e.to_string())?;
    writeln!(writer, "locus_unit\t{}", header.locus.unit).map_err(|e| e.to_string())?;
    writeln!(writer, "molecule_type\t{}", header.locus.molecule_type).map_err(|e| e.to_string())?;
    writeln!(writer, "topology\t{}", header.locus.topology).map_err(|e| e.to_string())?;
    writeln!(writer, "division\t{}", header.locus.division).map_err(|e| e.to_string())?;
    writeln!(writer, "date\t{}", header.locus.date).map_err(|e| e.to_string())?;
    writeln!(writer, "description\t{}", header.description).map_err(|e| e.to_string())?;
    writeln!(writer, "accession\t{}", header.accession.join("; ")).map_err(|e| e.to_string())?;
    writeln!(writer, "version\t{}", header.version).map_err(|e| e.to_string())?;
    writeln!(writer, "datasource\t{}", header.datasource.as_deref().unwrap_or("")).map_err(|e| e.to_string())?;
    writeln!(writer, "keywords\t{}", header.keywords.join("; ")).map_err(|e| e.to_string())?;
    writeln!(writer, "source_name\t{}", header.source.name).map_err(|e| e.to_string())?;
    writeln!(writer, "organism\t{}", header.source.organism).map_err(|e| e.to_string())?;
    writeln!(writer, "taxonomy\t{}", header.source.organism_taxonomy.join("; ")).map_err(|e| e.to_string())?;
    writeln!(writer, "comment\t{}", header.comment.as_deref().unwrap_or("")).map_err(|e| e.to_string())?;
    writeln!(writer, "reference_count\t{}", header.references.len()).map_err(|e| e.to_string())?;

    Ok(())
    
}

/// Writes a whole [`GenbankRecord`] (header, features, and sequence) to
/// `path` as compact (non-pretty) JSON.
///
/// Used by `save_record` (and so by `GBFFParser.parse_record_file` with
/// `write=True`). Whole records with their sequence can be large, hence the
/// larger (256 KiB) `BufWriter` and the explicit `to_writer` (not
/// `to_writer_pretty`).
pub fn save_genbank_record_json(record: &GenbankRecord, path: &str) -> Result<(), String> {
    let file =  File::create(path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::with_capacity(256 * 1024, file);
    serde_json::to_writer(&mut writer, &record).map_err(|e| e.to_string())?;
    writer.flush().map_err(|e| e.to_string())?;
    Ok(())
}

/// Writes a record's whole `origin` sequence to `path` as a single-entry
/// FASTA file, headered with the locus name.
///
/// Writes just the header line with no sequence line if `record.origin` is
/// `None` (i.e. the record was parsed with `seq_parse=False`, or the file
/// had no `ORIGIN` section).
pub fn save_origin_as_fasta(record: &GenbankRecord, path: &str) -> Result<(), String> {
    let file =  File::create(path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::new(file);
    writeln!(writer, ">{}", record.header.locus.name).map_err(|e| e.to_string())?;
    if let Some(origin) = &record.origin {
        writeln!(writer, "{}", origin).map_err(|e| e.to_string())?;
    }
    writer.flush().map_err(|e| e.to_string())?;
    Ok(())
}

/// Writes an arbitrary already-extracted sequence (e.g. from
/// `parse_selected_region`) to `path` as a single-entry FASTA file, using
/// `header_name` as the `>` header verbatim.
///
/// This backs a single-feature "extract as FASTA" action -- `header_name`
/// is caller-supplied (expected to already be sanitized), not derived here.
pub fn save_feature_location_as_fasta(header_name: &str, seq: &str, path: &str) -> Result<(), String> {
    let file =  File::create(path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::new(file);

    writeln!(writer, ">{}", header_name).map_err(|e| e.to_string())?;
    writeln!(writer, "{}", seq).map_err(|e| e.to_string())?;
    writer.flush().map_err(|e| e.to_string())?;
    Ok(())
}

/// Which sequence a FASTA record built by [`ncbi_fasta_header`] holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FastaSequenceKind {
    /// The feature's nucleotide sequence, extracted from `origin`.
    Nucleotide,
    /// The amino-acid `/translation` of a CDS.
    Protein,
}

/// Renders one location atom in INSDC notation (`<1..>200`, `5`, `5^6`,
/// `5.9`, prefixed with `ACCESSION:` for atoms in another record).
fn atom_to_string(loc: &Location) -> String {
    let left = matches!(loc.strand_qual, StrandQual::PartialStart | StrandQual::Partial);
    let right = matches!(loc.strand_qual, StrandQual::PartialEnd | StrandQual::Partial);
    let start = format!("{}{}", if left { "<" } else { "" }, loc.start);
    let end = format!("{}{}", if right { ">" } else { "" }, loc.end);
    let body = match loc.location_atom_kind {
        LocationAtomKind::Range => format!("{}..{}", start, end),
        LocationAtomKind::Single => {
            if right && !left { format!(">{}", loc.start) } else { start }
        }
        LocationAtomKind::Between => format!("{}^{}", loc.start, loc.end),
        LocationAtomKind::Within => format!("{}.{}", loc.start, loc.end),
    };
    match &loc.remote {
        Some(accession) => format!("{}:{}", accession, body),
        None => body,
    }
}

/// Rebuilds an INSDC location string (`complement(join(1..10,20..30))`,
/// `join(complement(5..9),20..30)`, `order(1,5,9)`, ...) from a feature's
/// parsed [`Location`] list.
///
/// The parsed form does not remember the exact original spelling, so the
/// result uses NCBI's spelling: a multi-part location whose parts are all
/// on the complementary strand is written `complement(join(...))` with the
/// parts in genomic order (the reverse of the stored assembly order), and a mixed-strand one as `join(...)` with each
/// complementary part wrapped individually. `bond(...)` locations are
/// stored as `order(...)` and written back as such. Returns an empty string
/// for an empty list.
pub fn location_to_string(locations: &[Location]) -> String {
    match locations {
        [] => String::new(),
        [single] => {
            let atom = atom_to_string(single);
            if single.strand_type == StrandType::Complementary {
                format!("complement({})", atom)
            } else {
                atom
            }
        }
        many => {
            let operator = match many[0].location_group_kind {
                LocationGroupKind::Order => "order",
                _ => "join",
            };
            let all_complementary = many.iter().all(|l| l.strand_type == StrandType::Complementary);
            if all_complementary {
                let parts: Vec<String> = many.iter().rev().map(atom_to_string).collect();
                format!("complement({}({}))", operator, parts.join(","))
            } else {
                let parts: Vec<String> = many
                    .iter()
                    .map(|l| {
                        let atom = atom_to_string(l);
                        if l.strand_type == StrandType::Complementary {
                            format!("complement({})", atom)
                        } else {
                            atom
                        }
                    })
                    .collect();
                format!("{}({})", operator, parts.join(","))
            }
        }
    }
}

/// All values of qualifier `key` on `feature`, in file order.
fn qualifier_values<'a>(feature: &'a Feature, key: &str) -> Vec<&'a str> {
    feature
        .qualifiers
        .iter()
        .filter(|q| q.key == key)
        .filter_map(|q| q.value.as_deref())
        .filter(|v| !v.is_empty())
        .collect()
}

fn first_qualifier<'a>(feature: &'a Feature, key: &str) -> Option<&'a str> {
    qualifier_values(feature, key).into_iter().next()
}

fn has_flag(feature: &Feature, key: &str) -> bool {
    feature.qualifiers.iter().any(|q| q.key == key)
}

/// The sequence identifier NCBI uses in definition lines: the
/// `accession.version` from `VERSION`, falling back to the first
/// accession, then to the `LOCUS` name.
pub fn record_seq_id(record: &GenbankRecord) -> String {
    let header = &record.header;
    if let Some(version) = header.version.split_whitespace().next() {
        return version.to_string();
    }
    if let Some(accession) = header.accession.first() {
        return accession.clone();
    }
    header.locus.name.clone()
}

/// Builds an NCBI-style FASTA definition line (without the trailing
/// newline) for feature number `feature_index` of `record`, or `None` if
/// the index is out of range.
///
/// For CDS features the format follows the one NCBI uses for
/// `*_cds_from_genomic.fna`, `*_translated_cds.faa` and Entrez
/// `fasta_cds_na`/`fasta_cds_aa` downloads; other features use the same
/// layout:
///
/// ```text
/// >lcl|NC_005816.1_cds_NP_995567.1_1 [gene=...] [locus_tag=YP_pPCP01] [db_xref=GeneID:2767718] [protein=...] [protein_id=NP_995567.1] [location=87..1109] [gbkey=CDS]
/// ```
///
/// - The identifier is `lcl|<accession.version>_<type>_<id>_<n>`, where
///   `<type>` is `cds` for a CDS's nucleotide sequence, `prot` for its
///   translation, and the lowercased feature key otherwise (`trna`,
///   `rrna`, `gene`, ...); `<id>` is the `protein_id` (CDS) or `locus_tag`
///   (other features) when present; and `<n>` numbers features of the same
///   key in file order, starting at 1.
/// - Bracketed attributes are emitted in this order: `gene`, `locus_tag`,
///   `db_xref` (all values, comma-separated), `protein` (CDS `/product`) or
///   `product`, `protein_id` (CDS only), `pseudo` (`/pseudo` or
///   `/pseudogene` present), `partial` (from `<`/`>` in the location),
///   `frame` (CDS `/codon_start` other than 1, nucleotide only),
///   `location`, and `gbkey` (the feature key, always present). Attributes
///   whose qualifier is missing are left out.
pub fn ncbi_fasta_header(
    record: &GenbankRecord,
    feature_index: usize,
    kind: FastaSequenceKind,
) -> Option<String> {
    let feature = record.features.get(feature_index)?;
    let is_cds = feature.key == "CDS";

    let type_token = match (kind, is_cds) {
        (FastaSequenceKind::Protein, _) => "prot".to_string(),
        (FastaSequenceKind::Nucleotide, true) => "cds".to_string(),
        (FastaSequenceKind::Nucleotide, false) => feature.key.to_ascii_lowercase(),
    };
    let id = if is_cds {
        first_qualifier(feature, "protein_id")
    } else {
        first_qualifier(feature, "locus_tag")
    };
    let ordinal = record.features[..=feature_index]
        .iter()
        .filter(|f| f.key == feature.key)
        .count();

    let seq_id = record_seq_id(record);
    let mut line = match id {
        Some(id) => format!(">lcl|{}_{}_{}_{}", seq_id, type_token, id, ordinal),
        None => format!(">lcl|{}_{}_{}", seq_id, type_token, ordinal),
    };

    let mut push = |name: &str, value: &str| {
        line.push_str(&format!(" [{}={}]", name, value));
    };

    if let Some(gene) = first_qualifier(feature, "gene") {
        push("gene", gene);
    }
    if let Some(locus_tag) = first_qualifier(feature, "locus_tag") {
        push("locus_tag", locus_tag);
    }
    let db_xrefs = qualifier_values(feature, "db_xref");
    if !db_xrefs.is_empty() {
        push("db_xref", &db_xrefs.join(","));
    }
    if let Some(product) = first_qualifier(feature, "product") {
        push(if is_cds { "protein" } else { "product" }, product);
    }
    if is_cds {
        if let Some(protein_id) = first_qualifier(feature, "protein_id") {
            push("protein_id", protein_id);
        }
    }
    if has_flag(feature, "pseudo") || has_flag(feature, "pseudogene") {
        push("pseudo", "true");
    }
    // `<` / `>` mark the lower / upper coordinate of a part. On the
    // complementary strand the lower coordinate is the 3' end of the
    // feature, so the flags are swapped to report biological 5'/3' ends.
    let (mut partial5, mut partial3) = (false, false);
    for l in &feature.location {
        let lower = matches!(l.strand_qual, StrandQual::PartialStart | StrandQual::Partial);
        let upper = matches!(l.strand_qual, StrandQual::PartialEnd | StrandQual::Partial);
        let (five, three) = if l.strand_type == StrandType::Complementary {
            (upper, lower)
        } else {
            (lower, upper)
        };
        partial5 |= five;
        partial3 |= three;
    }
    match (partial5, partial3) {
        (true, true) => push("partial", "5',3'"),
        (true, false) => push("partial", "5'"),
        (false, true) => push("partial", "3'"),
        (false, false) => {}
    }
    if is_cds && kind == FastaSequenceKind::Nucleotide {
        if let Some(frame) = first_qualifier(feature, "codon_start") {
            if frame != "1" {
                push("frame", frame);
            }
        }
    }
    let location = location_to_string(&feature.location);
    if !location.is_empty() {
        push("location", &location);
    }
    push("gbkey", &feature.key);

    Some(line)
}

/// Formats one FASTA record: `header` (a leading `>` is added if missing)
/// on the first line, then `sequence` wrapped at `line_width` characters
/// (NCBI uses 70; `0` disables wrapping). Always ends with a newline. An
/// empty sequence produces just the header line.
pub fn format_fasta(header: &str, sequence: &str, line_width: usize) -> String {
    let header = header.trim_end();
    let mut out = String::with_capacity(header.len() + sequence.len() + sequence.len() / 60 + 4);
    if !header.starts_with('>') {
        out.push('>');
    }
    out.push_str(header);
    out.push('\n');
    if sequence.is_empty() {
        return out;
    }
    if line_width == 0 {
        out.push_str(sequence);
        out.push('\n');
        return out;
    }
    let bytes = sequence.as_bytes();
    let mut start = 0;
    while start < bytes.len() {
        let mut end = (start + line_width).min(bytes.len());
        while !sequence.is_char_boundary(end) {
            end += 1;
        }
        out.push_str(&sequence[start..end]);
        out.push('\n');
        start = end;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::models::{Locus, Qualifier, Source};

    fn loc(start: u64, end: u64, kind: LocationAtomKind, group: LocationGroupKind, strand: StrandType, qual: StrandQual) -> Location {
        Location { start, end, location_atom_kind: kind, location_group_kind: group, strand_type: strand, strand_qual: qual, remote: None }
    }

    fn range(start: u64, end: u64, strand: StrandType, group: LocationGroupKind) -> Location {
        loc(start, end, LocationAtomKind::Range, group, strand, StrandQual::Complete)
    }

    fn q(key: &str, value: Option<&str>) -> Qualifier {
        Qualifier { key: key.into(), value: value.map(Into::into) }
    }

    fn record() -> GenbankRecord {
        let header = Header {
            locus: Locus {
                name: "NC_005816".into(), length: 30, unit: "bp".into(), molecule_type: "DNA".into(),
                topology: "circular".into(), division: "BCT".into(), date: "21-JUL-2008".into(),
            },
            description: "test.".into(),
            accession: vec!["NC_005816".into()],
            version: "NC_005816.1  GI:45478711".into(),
            dblink: None,
            datasource: None,
            keywords: vec![],
            source: Source { name: "s".into(), organism: "s".into(), organism_taxonomy: vec![] },
            references: vec![],
            comment: None,
        };
        let cds = Feature {
            key: "CDS".into(),
            location: vec![loc(87, 1109, LocationAtomKind::Range, LocationGroupKind::Single, StrandType::Original, StrandQual::PartialStart)],
            qualifiers: vec![
                q("locus_tag", Some("YP_pPCP01")),
                q("codon_start", Some("2")),
                q("product", Some("putative transposase")),
                q("protein_id", Some("NP_995567.1")),
                q("db_xref", Some("GI:45478712")),
                q("db_xref", Some("GeneID:2767718")),
                q("pseudo", None),
            ],
            strand_type: StrandType::Original,
        };
        let trna = Feature {
            key: "tRNA".into(),
            location: vec![
                range(20, 30, StrandType::Complementary, LocationGroupKind::Join),
                range(1, 10, StrandType::Complementary, LocationGroupKind::Join),
            ],
            qualifiers: vec![q("gene", Some("trnA")), q("product", Some("tRNA-Ala"))],
            strand_type: StrandType::Complementary,
        };
        GenbankRecord { header, features: vec![cds.clone(), trna, cds], origin: None }
    }

    #[test]
    fn location_strings() {
        let o = StrandType::Original;
        let c = StrandType::Complementary;
        assert_eq!(location_to_string(&[]), "");
        assert_eq!(location_to_string(&[range(1, 10, o, LocationGroupKind::Single)]), "1..10");
        assert_eq!(location_to_string(&[range(1, 10, c, LocationGroupKind::Single)]), "complement(1..10)");
        assert_eq!(
            location_to_string(&[range(20, 30, c, LocationGroupKind::Join), range(1, 10, c, LocationGroupKind::Join)]),
            "complement(join(1..10,20..30))"
        );
        assert_eq!(
            location_to_string(&[range(69611, 69724, c, LocationGroupKind::Join), range(139856, 140650, o, LocationGroupKind::Join)]),
            "join(complement(69611..69724),139856..140650)"
        );
        assert_eq!(
            location_to_string(&[
                loc(1, 1, LocationAtomKind::Single, LocationGroupKind::Order, o, StrandQual::Complete),
                loc(5, 5, LocationAtomKind::Single, LocationGroupKind::Order, o, StrandQual::Complete),
            ]),
            "order(1,5)"
        );
        assert_eq!(location_to_string(&[loc(1, 206, LocationAtomKind::Range, LocationGroupKind::Single, o, StrandQual::Partial)]), "<1..>206");
        assert_eq!(location_to_string(&[loc(5, 6, LocationAtomKind::Between, LocationGroupKind::Single, o, StrandQual::Complete)]), "5^6");
        assert_eq!(location_to_string(&[loc(5, 9, LocationAtomKind::Within, LocationGroupKind::Single, o, StrandQual::Complete)]), "5.9");
        assert_eq!(location_to_string(&[loc(7, 7, LocationAtomKind::Single, LocationGroupKind::Single, o, StrandQual::PartialEnd)]), ">7");
        let mut remote = range(41, 610, o, LocationGroupKind::Join);
        remote.remote = Some("AL121804.2".into());
        assert_eq!(location_to_string(&[range(1, 5, o, LocationGroupKind::Join), remote]), "join(1..5,AL121804.2:41..610)");
    }

    #[test]
    fn cds_headers() {
        let rec = record();
        assert_eq!(
            ncbi_fasta_header(&rec, 0, FastaSequenceKind::Nucleotide).unwrap(),
            ">lcl|NC_005816.1_cds_NP_995567.1_1 [locus_tag=YP_pPCP01] [db_xref=GI:45478712,GeneID:2767718] \
             [protein=putative transposase] [protein_id=NP_995567.1] [pseudo=true] [partial=5'] [frame=2] \
             [location=<87..1109] [gbkey=CDS]"
        );
        let protein = ncbi_fasta_header(&rec, 2, FastaSequenceKind::Protein).unwrap();
        assert!(protein.starts_with(">lcl|NC_005816.1_prot_NP_995567.1_2 "));
        assert!(!protein.contains("[frame="));
        assert!(ncbi_fasta_header(&rec, 99, FastaSequenceKind::Nucleotide).is_none());
    }

    #[test]
    fn other_feature_headers_and_seq_id_fallbacks() {
        let mut rec = record();
        assert_eq!(
            ncbi_fasta_header(&rec, 1, FastaSequenceKind::Nucleotide).unwrap(),
            ">lcl|NC_005816.1_trna_1 [gene=trnA] [product=tRNA-Ala] [location=complement(join(1..10,20..30))] [gbkey=tRNA]"
        );
        rec.header.version.clear();
        assert_eq!(record_seq_id(&rec), "NC_005816");
        rec.header.accession.clear();
        assert_eq!(record_seq_id(&rec), "NC_005816");
        rec.header.locus.name = "LOCUSNAME".into();
        assert_eq!(record_seq_id(&rec), "LOCUSNAME");
        rec.features[1].qualifiers.push(q("locus_tag", Some("TAG1")));
        rec.features[1].location[0].strand_qual = StrandQual::PartialEnd;
        let line = ncbi_fasta_header(&rec, 1, FastaSequenceKind::Nucleotide).unwrap();
        assert!(line.starts_with(">lcl|LOCUSNAME_trna_TAG1_1 "));
        assert!(line.contains("[partial=5']"));
        rec.features[1].location[1].strand_qual = StrandQual::PartialStart;
        assert!(ncbi_fasta_header(&rec, 1, FastaSequenceKind::Nucleotide).unwrap().contains("[partial=5',3']"));
    }

    #[test]
    fn partial_flags_follow_the_strand() {
        let mut rec = record();
        let f = &mut rec.features[1];
        f.location.truncate(1);                       // complement(1..10)
        f.location[0].strand_qual = StrandQual::PartialStart;   // complement(<1..10)
        let line = ncbi_fasta_header(&rec, 1, FastaSequenceKind::Nucleotide).unwrap();
        assert!(line.contains("[partial=3']"));
    }

    #[test]
    fn fasta_formatting() {
        assert_eq!(format_fasta(">id", "ACGTACGT", 3), ">id\nACG\nTAC\nGT\n");
        assert_eq!(format_fasta("id", "ACGT", 0), ">id\nACGT\n");
        assert_eq!(format_fasta(">id desc  ", "", 70), ">id desc\n");
        assert_eq!(format_fasta(">id", "ACGTAC", 3), ">id\nACG\nTAC\n");
    }

    #[test]
    fn writers_round_trip_and_report_errors() {
        let dir = std::env::temp_dir().join(format!("gbff_writer_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut rec = record();
        rec.origin = Some("ACGT".into());

        let json = dir.join("header.json");
        save_header_json(&rec.header, json.to_str().unwrap()).unwrap();
        assert!(std::fs::read_to_string(&json).unwrap().contains("\"NC_005816\""));

        let tsv = dir.join("header.tsv");
        save_header_tsv(&rec.header, tsv.to_str().unwrap()).unwrap();
        assert!(std::fs::read_to_string(&tsv).unwrap().starts_with("field\tvalue\nlocus_name\tNC_005816\n"));

        let record_json = dir.join("record.json");
        save_genbank_record_json(&rec, record_json.to_str().unwrap()).unwrap();
        let text = std::fs::read_to_string(&record_json).unwrap();
        assert!(text.contains("\"origin\":\"ACGT\""));
        assert!(!text.contains("\"remote\""));

        let fasta = dir.join("origin.fasta");
        save_origin_as_fasta(&rec, fasta.to_str().unwrap()).unwrap();
        assert_eq!(std::fs::read_to_string(&fasta).unwrap(), ">NC_005816\nACGT\n");
        rec.origin = None;
        save_origin_as_fasta(&rec, fasta.to_str().unwrap()).unwrap();
        assert_eq!(std::fs::read_to_string(&fasta).unwrap(), ">NC_005816\n");

        let feature = dir.join("feature.fasta");
        save_feature_location_as_fasta("x", "AC", feature.to_str().unwrap()).unwrap();
        assert_eq!(std::fs::read_to_string(&feature).unwrap(), ">x\nAC\n");

        let missing = dir.join("no/such/dir/out.json");
        let missing = missing.to_str().unwrap();
        assert!(save_header_json(&rec.header, missing).is_err());
        assert!(save_header_tsv(&rec.header, missing).is_err());
        assert!(save_genbank_record_json(&rec, missing).is_err());
        assert!(save_origin_as_fasta(&rec, missing).is_err());
        assert!(save_feature_location_as_fasta("x", "A", missing).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
