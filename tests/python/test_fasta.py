"""NCBI-style FASTA definition lines and formatting."""

from __future__ import annotations

import pytest

from gbff_toolbox import GBFFParser

from test_api import MINIMAL


def test_cds_header_matches_ncbi_layout(nc_005816):
    index = next(i for i, f in enumerate(nc_005816.features) if f.key == "CDS")
    header = GBFFParser.ncbi_fasta_header(nc_005816, index)
    assert header.startswith(">lcl|NC_005816.1_cds_NP_995567.1_1 ")
    assert "[locus_tag=YP_pPCP01]" in header
    assert "[protein_id=NP_995567.1]" in header
    assert "[location=87..1109]" in header
    assert header.endswith("[gbkey=CDS]")
    # NCBI's attribute order.
    order = [header.index(tag) for tag in ("[locus_tag=", "[db_xref=", "[protein=", "[protein_id=", "[location=", "[gbkey=")]
    assert order == sorted(order)

    protein = GBFFParser.ncbi_fasta_header(nc_005816, index, protein=True)
    assert protein.startswith(">lcl|NC_005816.1_prot_NP_995567.1_1 ")


def test_headers_number_features_per_type(nc_005816):
    cds = [i for i, f in enumerate(nc_005816.features) if f.key == "CDS"]
    ids = [GBFFParser.ncbi_fasta_header(nc_005816, i).split()[0] for i in cds]
    assert [x.rsplit("_", 1)[1] for x in ids] == [str(n) for n in range(1, len(cds) + 1)]
    assert len(set(ids)) == len(ids)


def test_other_feature_headers():
    record = GBFFParser.parse_record_string(MINIMAL)
    assert GBFFParser.ncbi_fasta_header(record, 1) == (
        ">lcl|TEST1.1_gene_T_0001_1 [gene=tst] [locus_tag=T_0001] [location=5..8] [gbkey=gene]"
    )
    assert GBFFParser.ncbi_fasta_header(record, 2) == (
        ">lcl|TEST1.1_cds_XP_1.1_1 [locus_tag=T_0001] [protein=test protein] "
        "[protein_id=XP_1.1] [location=complement(5..8)] [gbkey=CDS]"
    )
    assert "[location=4^5]" in GBFFParser.ncbi_fasta_header(record, 3)
    assert GBFFParser.ncbi_fasta_header(record, 4).startswith(">lcl|TEST1.1_misc_feature_2 ")
    with pytest.raises(IndexError):
        GBFFParser.ncbi_fasta_header(record, 99)


def test_feature_fasta_wraps_at_70(nc_000932):
    index = next(i for i, f in enumerate(nc_000932.features) if f.key == "CDS")
    fasta = GBFFParser.feature_fasta(nc_000932, index)
    lines = fasta.splitlines()
    assert lines[0].startswith(">lcl|NC_000932.1_cds_")
    assert all(len(line) <= 70 for line in lines[1:])
    assert "".join(lines[1:]) == GBFFParser.feature_sequence(nc_000932, index)
    protein = GBFFParser.feature_fasta(nc_000932, index, protein=True, line_width=0)
    assert len(protein.splitlines()) == 2


def test_format_fasta():
    assert GBFFParser.format_fasta(">id", "ACGTACGT", 4) == ">id\nACGT\nACGT\n"
    assert GBFFParser.format_fasta("id", "", 70) == ">id\n"
    with pytest.raises(ValueError):
        GBFFParser.format_fasta("id", "A", -1)


def test_location_strings(nc_000932):
    strings = {GBFFParser.location_to_string(f.location) for f in nc_000932.features}
    assert "join(complement(69611..69724),139856..140087,140625..140650)" in strings
    assert "complement(join(97999..98024,98562..98793,69611..69724))" in strings
