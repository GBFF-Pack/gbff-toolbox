"""Sequences compared with NCBI's own FASTA files for the same records:
nucleotide against nucleotide (.fna/.ffn), protein against protein (.faa)."""

from __future__ import annotations

from gbff_toolbox import GBFFParser

from conftest import read_fasta


def _qualifier(feature, key):
    return next((q.value for q in feature.qualifiers if q.key == key), None)


def test_origin_matches_genome_fasta(dataset, nc_005816):
    [(_, sequence)] = read_fasta(dataset / "NC_005816.fna")
    assert nc_005816.origin == sequence


def test_cds_nucleotides_match_ffn(dataset, nc_005816):
    expected = read_fasta(dataset / "NC_005816.ffn")
    cds = [i for i, f in enumerate(nc_005816.features) if f.key == "CDS"]
    assert len(cds) == len(expected) == 10
    for index, (header, sequence) in zip(cds, expected):
        assert GBFFParser.feature_sequence(nc_005816, index) == sequence, header
        # Header coordinates look like "87-1109" or, on the reverse strand, "c5888-5005".
        span = header.split(":")[1].split()[0]
        start, end = span.lstrip("c").split("-")
        location = nc_005816.features[index].location[0]
        assert {location.start, location.end} == {int(start), int(end)}
        assert str(location.strand_type).endswith("complementary") == span.startswith("c")


def test_translations_match_faa(dataset, nc_005816, nc_000932):
    for record, faa in ((nc_005816, "NC_005816.faa"), (nc_000932, "NC_000932.faa")):
        proteins = {header.split("|")[3]: seq for header, seq in read_fasta(dataset / faa)}
        cds = [i for i, f in enumerate(record.features) if f.key == "CDS"]
        assert len(cds) == len(proteins)
        for index in cds:
            protein_id = _qualifier(record.features[index], "protein_id")
            assert GBFFParser.feature_sequence(record, index, protein=True) == proteins[protein_id]


def test_trans_spliced_rps12(nc_000932):
    rps12 = [
        i for i, f in enumerate(nc_000932.features)
        if f.key == "CDS" and _qualifier(f, "gene") == "rps12"
    ]
    # One copy is complement(join(...)), the other join(complement(...), ...)
    # with exons on both strands.
    strands = {str(nc_000932.features[i].strand_type).split(".")[-1] for i in rps12}
    assert strands == {"complementary", "mixed"}
    for index in rps12:
        nt = GBFFParser.feature_sequence(nc_000932, index)
        assert len(nt) % 3 == 0
        assert nt.startswith("ATG")
        assert nt[-3:] in ("TAA", "TAG", "TGA")
