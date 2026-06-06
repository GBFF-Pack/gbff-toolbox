use crate::models::{GenbankRecord, Header};
use std::fs::{write, File};
use std::io::{BufWriter, Write};

pub fn save_header_json(header: &Header, path: &str) -> Result<(), String> {
    let file =  File::create(path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::new(file);
    serde_json::to_writer_pretty(&mut writer, &header).map_err(|e| e.to_string())
}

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

pub fn save_genbank_record_json(record: &GenbankRecord, path: &str) -> Result<(), String> {
    let file =  File::create(path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::with_capacity(256 * 1024, file);
    serde_json::to_writer(&mut writer, &record).map_err(|e| e.to_string())?;
    writer.flush().map_err(|e| e.to_string())?;
    Ok(())
}

pub fn save_origin_as_fasta(record: &GenbankRecord, path: &str) -> Result<(), String> {
    let file =  File::create(path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::new(file);
    writeln!(writer, ">{}", record.header.locus.name).map_err(|e| e.to_string())?;
    if Some(record.origin.as_ref().unwrap_or(&"".to_string())) != None {
        writeln!(writer, "{}", record.origin.as_ref().unwrap_or(&"".to_string())).map_err(|e| e.to_string())?;
    }
    Ok(())
}

pub fn save_feature_location_as_fasta(header_name: &str, seq: &str, path: &str) -> Result<(), String> {
    let file =  File::create(path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::new(file);

    writeln!(writer, ">{}", header_name).map_err(|e| e.to_string())?;
    writeln!(writer, "{}", seq).map_err(|e| e.to_string())?;
    Ok(())
}