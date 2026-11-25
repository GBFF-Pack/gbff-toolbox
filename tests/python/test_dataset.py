"""Every GenBank file of the test dataset: valid files parse into records
that are consistent with the file's own text, features can be extracted,
and the deliberately malformed files are rejected with a located error."""

from __future__ import annotations

import re
from pathlib import Path
from typing import List

import pytest

from gbff_toolbox import GBFFParseError, GBFFParser

from conftest import INVALID_FILES, genbank_files, valid_files

# A record starts at a line beginning with LOCUS; a feature entry starts at a
# line whose key begins in column 6 of the feature table.
_RECORD_START = re.compile(r"^LOCUS", re.MULTILINE)
_FEATURE_KEY_LINE = re.compile(r"^ {5}\S")


def _record_texts(path: Path) -> List[str]:
    """The text of each record in ``path``, split at its LOCUS lines."""
    text = path.read_text(encoding="utf-8").lstrip("﻿").replace("\r\n", "\n")
    starts = [m.start() for m in _RECORD_START.finditer(text)]
    return [text[a:b] for a, b in zip(starts, starts[1:] + [len(text)])]


def _feature_key_lines(record_text: str) -> int:
    """Number of feature entries written in a record's feature table."""
    count = 0
    in_table = False
    for line in record_text.splitlines():
        if line.startswith("FEATURES"):
            in_table = True
            continue
        if in_table:
            if line and not line[0].isspace():
                break
            if _FEATURE_KEY_LINE.match(line):
                count += 1
    return count


def _kind(location) -> str:
    return str(location.location_atom_kind).split(".")[-1].lower()


def _expected_length(locations, origin_length: int) -> int:
    """Length of a feature's sequence, computed from its location alone."""
    total = 0
    for loc in locations:
        kind = _kind(loc)
        if kind == "range":
            if loc.start <= loc.end:
                total += loc.end - loc.start + 1
            elif loc.start <= origin_length:
                total += origin_length - loc.start + 1 + loc.end
        elif kind == "single":
            total += 1
    return total


@pytest.mark.parametrize("path", valid_files(), ids=lambda p: p.name)
def test_file_parses(path):
    records = GBFFParser.parse_records_file(path, seq_parse=True)
    assert records
    first = GBFFParser.parse_record_file(path, seq_parse=True, write=False)
    assert first.header.locus.name == records[0].header.locus.name


@pytest.mark.parametrize("path", [p for p in genbank_files() if p.name in INVALID_FILES], ids=lambda p: p.name)
def test_invalid_file_is_rejected(path):
    with pytest.raises(GBFFParseError) as info:
        GBFFParser.parse_record_file(path, seq_parse=True, write=False)
    error = info.value
    assert INVALID_FILES[path.name] in str(error)
    assert error.line is not None and error.column is not None
    assert error.section == "FEATURES"
    assert error.feature
    assert error.path == str(path)


@pytest.mark.parametrize("path", valid_files(), ids=lambda p: p.name)
def test_records_match_file_text(path):
    """Record and feature counts, LOCUS name and sequence length agree with
    what is written in the file."""
    records = GBFFParser.parse_records_file(path, seq_parse=True)
    texts = _record_texts(path)
    assert len(records) == len(texts)
    for record, text in zip(records, texts):
        locus = record.header.locus
        assert locus.name and locus.name in text.splitlines()[0]
        assert len(record.features) == _feature_key_lines(text)
        for feature in record.features:
            assert feature.key
            assert feature.location
        if record.origin:
            assert record.origin.isalpha() and record.origin.isupper()
            if locus.unit == "bp":
                assert len(record.origin) == locus.length


@pytest.mark.parametrize("path", valid_files(), ids=lambda p: p.name)
def test_every_feature_can_be_extracted(path):
    """Each feature's sequence has the length its location describes, and a
    single forward-strand range equals the matching slice of ORIGIN.

    Features in other records, or with coordinates beyond the end of the
    sequence (qualifier_escaping_read.gb has such a feature), are skipped.
    """
    for record in GBFFParser.parse_records_file(path, seq_parse=True):
        if not record.origin:
            continue
        for feature in record.features:
            if any(loc.remote for loc in feature.location):
                continue
            if any(max(loc.start, loc.end) > len(record.origin) for loc in feature.location):
                continue
            sequence = GBFFParser.parse_selected_feature_region(record.origin, feature.location)
            assert len(sequence) == _expected_length(feature.location, len(record.origin)), (
                f"{feature.key} {GBFFParser.location_to_string(feature.location)}"
            )
            [first, *rest] = feature.location
            forward = str(first.strand_type).split(".")[-1].lower() == "original"
            if not rest and forward and _kind(first) == "range" and first.start <= first.end:
                assert sequence == record.origin[first.start - 1:first.end]

