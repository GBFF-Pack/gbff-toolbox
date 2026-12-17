"""Behaviour of the GBFFParser API: inputs, outputs, and every error path."""

from __future__ import annotations

import json
import pickle

import pytest

import gbff_toolbox
from gbff_toolbox import (
    GBFFError,
    GBFFFormatError,
    GBFFParseError,
    GBFFParser,
    GBFFSequenceError,
    GBFFWriteError,
)

MINIMAL = (
    "LOCUS       TEST1                     16 bp    DNA     circular BCT 01-JAN-2000\n"
    "DEFINITION  test record.\n"
    "ACCESSION   TEST1\n"
    "VERSION     TEST1.1\n"
    "KEYWORDS    .\n"
    "SOURCE      test organism\n"
    "  ORGANISM  test organism\n"
    "            Bacteria; Testota.\n"
    "FEATURES             Location/Qualifiers\n"
    "     source          1..16\n"
    "                     /organism=\"test organism\"\n"
    "     gene            5..8\n"
    "                     /gene=\"tst\"\n"
    "                     /locus_tag=\"T_0001\"\n"
    "     CDS             complement(5..8)\n"
    "                     /locus_tag=\"T_0001\"\n"
    "                     /protein_id=\"XP_1.1\"\n"
    "                     /product=\"test protein\"\n"
    "                     /translation=\"MK\"\n"
    "     misc_feature    4^5\n"
    "     misc_feature    2.9\n"
    "     misc_feature    join(1..2,ZZ999.1:1..5)\n"
    "     misc_feature    15..2\n"
    "ORIGIN\n"
    "        1 aaaaccccgg ggtttt\n"
    "//\n"
)


def test_package_exports():
    assert gbff_toolbox.__version__
    for name in ("GBFFParser", "GBFFError", "GBFFParseError", "GBFFFormatError", "GBFFWriteError", "GBFFSequenceError"):
        assert name in gbff_toolbox.__all__


def test_exception_hierarchy():
    assert issubclass(GBFFParseError, GBFFError) and issubclass(GBFFParseError, ValueError)
    assert issubclass(GBFFFormatError, ValueError)
    assert issubclass(GBFFWriteError, OSError)
    assert issubclass(GBFFSequenceError, ValueError)


def test_parse_string_and_records():
    record = GBFFParser.parse_record_string(MINIMAL)
    assert record.header.locus.name == "TEST1"
    assert record.origin == "AAAACCCCGGGGTTTT"
    assert [f.key for f in record.features][:3] == ["source", "gene", "CDS"]
    assert GBFFParser.parse_record_string(MINIMAL, seq_parse=False).origin is None
    header = GBFFParser.parse_header_string(MINIMAL)
    assert header.source.organism_taxonomy == ["Bacteria", "Testota"]
    two = GBFFParser.parse_records_string(MINIMAL + MINIMAL.replace("TEST1", "TEST2"))
    assert [r.header.locus.name for r in two] == ["TEST1", "TEST2"]


def test_crlf_and_bom_input():
    record = GBFFParser.parse_record_string("\ufeff" + MINIMAL.replace("\n", "\r\n"))
    assert record.origin == "AAAACCCCGGGGTTTT"


@pytest.mark.parametrize("content", ["", "   \n\t"])
def test_empty_content(content):
    with pytest.raises(GBFFParseError, match="empty"):
        GBFFParser.parse_record_string(content)
    with pytest.raises(GBFFParseError):
        GBFFParser.parse_header_string(content)
    with pytest.raises(GBFFParseError):
        GBFFParser.parse_records_string(content)


def test_non_string_content():
    with pytest.raises(TypeError):
        GBFFParser.parse_record_string(b"LOCUS")  # type: ignore[arg-type]


def test_no_record_in_content():
    with pytest.raises(GBFFParseError, match="no GenBank record"):
        GBFFParser.parse_record_string("just some text\n")


def test_parse_error_attributes():
    broken = MINIMAL.replace("complement(5..8)", "complement(5..x)")
    with pytest.raises(GBFFParseError) as info:
        GBFFParser.parse_record_string(broken)
    error = info.value
    assert error.line == 15
    assert error.column == 22
    assert error.section == "FEATURES"
    assert error.feature == "CDS"
    assert error.line_text.strip() == "CDS             complement(5..x)"
    assert "coordinate" in error.reason
    assert "line 15" in str(error) and "^" in str(error)
    assert len(str(error)) < 500
    as_dict = error.to_dict()
    assert as_dict["line"] == 15 and as_dict["message"] == error.message
    json.dumps(as_dict)
    clone = pickle.loads(pickle.dumps(error))
    assert isinstance(clone, GBFFParseError) and clone.line == 15 and str(clone) == str(error)


def test_header_error_attributes():
    broken = MINIMAL.replace("LOCUS       TEST1                     16 bp", "LOCUS       TEST1 sixteen bp")
    with pytest.raises(GBFFParseError) as info:
        GBFFParser.parse_header_string(broken)
    assert info.value.line == 1
    assert info.value.section == "LOCUS"


def test_file_errors(tmp_path):
    with pytest.raises(FileNotFoundError):
        GBFFParser.parse_record_file(tmp_path / "missing.gb")
    with pytest.raises(FileNotFoundError):
        GBFFParser.parse_header_file(tmp_path / "missing.gb")
    with pytest.raises(FileNotFoundError):
        GBFFParser.parse_records_file(tmp_path / "missing.gb")
    with pytest.raises(IsADirectoryError):
        GBFFParser.parse_record_file(tmp_path)

    binary = tmp_path / "binary.gb"
    binary.write_bytes(b"\x1f\x8b\x08\x00\xff\xfe")
    with pytest.raises(GBFFParseError, match="UTF-8") as info:
        GBFFParser.parse_record_file(binary)
    assert info.value.path == str(binary)

    broken = tmp_path / "broken.gb"
    broken.write_text(MINIMAL.replace("5..8", "5..x"), encoding="utf-8")
    for parse in (GBFFParser.parse_record_file, GBFFParser.parse_records_file):
        with pytest.raises(GBFFParseError) as info:
            parse(broken)
        assert info.value.path == str(broken)
        assert str(info.value).startswith(str(broken))
    header_broken = tmp_path / "header.gb"
    header_broken.write_text("LOCUS       X\n", encoding="utf-8")
    with pytest.raises(GBFFParseError) as info:
        GBFFParser.parse_header_file(header_broken)
    assert info.value.path == str(header_broken)


def test_parse_record_file_reads_once_and_writes(tmp_path):
    path = tmp_path / "rec.gb"
    path.write_text(MINIMAL, encoding="utf-8")
    record = GBFFParser.parse_record_file(path, seq_parse=True, write=True)
    assert record.origin == "AAAACCCCGGGGTTTT"
    written = json.loads((tmp_path / "rec.json").read_text(encoding="utf-8"))
    assert written["header"]["locus"]["name"] == "TEST1"
    assert GBFFParser.parse_header_file(path).locus.name == "TEST1"
    assert len(GBFFParser.parse_records_file(path)) == 1
    assert GBFFParser.parse_record_file(path, write=False).origin is None


def test_save_functions(tmp_path):
    record = GBFFParser.parse_record_string(MINIMAL)
    GBFFParser.save_record(record, tmp_path / "r.json")
    assert json.loads((tmp_path / "r.json").read_text())["origin"] == "AAAACCCCGGGGTTTT"
    GBFFParser.save_header(record.header, tmp_path / "h.json")
    assert json.loads((tmp_path / "h.json").read_text())["locus"]["topology"] == "circular"
    GBFFParser.save_header(record.header, tmp_path / "h.tsv", format="TSV")
    assert (tmp_path / "h.tsv").read_text().startswith("field\tvalue\n")
    GBFFParser.save_selected_fasta("x", "ACGT", tmp_path / "x.fasta")
    assert (tmp_path / "x.fasta").read_text() == ">x\nACGT\n"


def test_save_errors(tmp_path):
    record = GBFFParser.parse_record_string(MINIMAL)
    with pytest.raises(GBFFFormatError) as info:
        GBFFParser.save_record(record, tmp_path / "r.xml", format="xml")
    assert info.value.format == "xml" and info.value.supported == ["json"]
    assert pickle.loads(pickle.dumps(info.value)).supported == ["json"]
    with pytest.raises(GBFFFormatError):
        GBFFParser.save_header(record.header, tmp_path / "h.xml", format="xml")

    missing_dir = tmp_path / "no" / "such" / "dir"
    for call in (
        lambda: GBFFParser.save_record(record, missing_dir / "r.json"),
        lambda: GBFFParser.save_header(record.header, missing_dir / "h.json"),
        lambda: GBFFParser.save_header(record.header, missing_dir / "h.tsv", "tsv"),
        lambda: GBFFParser.save_selected_fasta("x", "A", missing_dir / "x.fasta"),
    ):
        with pytest.raises(GBFFWriteError) as info:
            call()
        assert str(missing_dir) in info.value.path
        assert str(missing_dir) in str(info.value)
        assert isinstance(info.value, OSError)
        assert pickle.loads(pickle.dumps(info.value)).path == info.value.path


def test_feature_sequences():
    record = GBFFParser.parse_record_string(MINIMAL)
    assert GBFFParser.feature_sequence(record, 1) == "CCCC"
    assert GBFFParser.feature_sequence(record, 2) == "GGGG"
    assert GBFFParser.feature_sequence(record, 2, protein=True) == "MK"
    # n^m (between two bases) and n.m (one base within a range): no bases.
    assert GBFFParser.feature_sequence(record, 3) == ""
    assert GBFFParser.feature_sequence(record, 4) == ""
    # A range crossing the origin of a circular sequence.
    assert GBFFParser.feature_sequence(record, 6) == "TTAA"


def test_feature_sequence_errors():
    record = GBFFParser.parse_record_string(MINIMAL)
    with pytest.raises(GBFFSequenceError, match="ZZ999.1"):
        GBFFParser.feature_sequence(record, 5)
    with pytest.raises(GBFFSequenceError, match="translation"):
        GBFFParser.feature_sequence(record, 1, protein=True)
    with pytest.raises(IndexError):
        GBFFParser.feature_sequence(record, 99)
    with pytest.raises(IndexError):
        GBFFParser.feature_sequence(record, -1)
    with pytest.raises(TypeError):
        GBFFParser.feature_sequence(record, "1")  # type: ignore[arg-type]
    without_sequence = GBFFParser.parse_record_string(MINIMAL, seq_parse=False)
    with pytest.raises(GBFFSequenceError, match="no sequence"):
        GBFFParser.feature_sequence(without_sequence, 1)
    with pytest.raises(GBFFSequenceError):
        GBFFParser.parse_selected_feature_region(None, record.features[1].location)


def test_remote_location_attribute():
    record = GBFFParser.parse_record_string(MINIMAL)
    remote = [loc.remote for loc in record.features[5].location]
    assert remote == [None, "ZZ999.1"]
    assert GBFFParser.location_to_string(record.features[5].location) == "join(1..2,ZZ999.1:1..5)"

def test_feature_beyond_sequence_raises():
    rec = GBFFParser.parse_record_string(
        "LOCUS       T1                        20 bp    DNA     linear   BCT 01-JAN-2000\n"
        "FEATURES             Location/Qualifiers\n"
        "     gene            5..30\n"
        "ORIGIN\n"
        "        1 acgtacgtac acgtacgtac\n"
        "//\n"
    )
    with pytest.raises(GBFFSequenceError, match="beyond the sequence of 20 bp: 5..30"):
        GBFFParser.feature_sequence(rec, 0)