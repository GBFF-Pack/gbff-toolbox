"""Python-facing API of gbff_toolbox, built on the ``_internal`` Rust extension."""

from __future__ import annotations

from pathlib import Path
from typing import List, Optional, Union

from . import _internal
from .exceptions import GBFFError, GBFFParseError, GBFFSequenceError

PathLike = Union[str, Path]


def _read_text(path: Path) -> str:
    """Reads a GenBank file as UTF-8 text, with a clear error otherwise."""
    if not path.exists():
        raise FileNotFoundError(f"File not found: {path}")
    if path.is_dir():
        raise IsADirectoryError(f"Expected a file but got a directory: {path}")
    try:
        return path.read_text(encoding="utf-8")
    except UnicodeDecodeError as e:
        raise GBFFParseError(
            f"file is not valid UTF-8 text (byte {e.start}): is it a compressed or binary file?",
            reason="file is not valid UTF-8 text",
            path=str(path),
        ) from e


def _with_path(error: GBFFParseError, path: Path) -> GBFFParseError:
    error.path = str(path)
    return error


def _check_content(content: str) -> None:
    if not isinstance(content, str):
        raise TypeError(f"content must be str, not {type(content).__name__}")
    if not content.strip():
        raise GBFFParseError("Cannot parse empty content.", reason="empty input")


class GBFFParser:
    """Parser for GenBank Flat File (GBFF) format."""

    @staticmethod
    def parse_header_file(file_path: PathLike) -> _internal.Header:
        """Parses only the header (``LOCUS`` through ``COMMENT``) of the first record in the file."""
        path = Path(file_path)
        content = _read_text(path)
        try:
            return GBFFParser.parse_header_string(content)
        except GBFFParseError as e:
            raise _with_path(e, path) from None

    @staticmethod
    def parse_header_string(content: str) -> _internal.Header:
        """Parses only the header (``LOCUS`` through ``COMMENT``) of the first record.

        Raises:
            GBFFParseError: if the content is empty or the header is malformed.
        """
        _check_content(content)
        return _internal.parse_raw(content)

    @staticmethod
    def parse_record_file(
        file_path: PathLike,
        seq_parse: bool = False,
        write: bool = False,
        save_format: str = "json",
    ) -> _internal.GenbankRecord:
        """Parses the first record of a GenBank file: header, features and, with
        ``seq_parse=True``, the ``ORIGIN`` sequence (skipped by default).

        Use :meth:`parse_records_file` for files with several records. With
        ``write=True`` the parsed record is also saved next to the input
        file, with the extension replaced by ``save_format``.

        Raises:
            FileNotFoundError: if the file does not exist.
            GBFFParseError: if the file is not valid GenBank content.
            GBFFWriteError: if ``write=True`` and the output cannot be written.
        """
        path = Path(file_path)
        content = _read_text(path)
        try:
            record = GBFFParser.parse_record_string(content, seq_parse)
        except GBFFParseError as e:
            raise _with_path(e, path) from None
        if write:
            output_path = path.with_suffix(f".{save_format}")
            GBFFParser.save_record(record, output_path, save_format)
        return record

    @staticmethod
    def parse_record_string(content: str, seq_parse: bool = True) -> _internal.GenbankRecord:
        """Parses the first record in ``content``.

        Raises:
            GBFFParseError: if the content is empty or not a valid record.
        """
        _check_content(content)
        return _internal.parse_record(content, seq_parse)

    @staticmethod
    def parse_records_file(file_path: PathLike, seq_parse: bool = True) -> List[_internal.GenbankRecord]:
        """Parses every record of a (possibly multi-record) GenBank file.

        Raises:
            FileNotFoundError: if the file does not exist.
            GBFFParseError: for the first record that cannot be parsed.
        """
        path = Path(file_path)
        content = _read_text(path)
        try:
            return GBFFParser.parse_records_string(content, seq_parse)
        except GBFFParseError as e:
            raise _with_path(e, path) from None

    @staticmethod
    def parse_records_string(content: str, seq_parse: bool = True) -> List[_internal.GenbankRecord]:
        """Parses every ``LOCUS`` ... ``//`` record in ``content``, in order.

        Raises:
            GBFFParseError: for the first record that cannot be parsed.
        """
        _check_content(content)
        return _internal.parse_records(content, seq_parse)

    @staticmethod
    def save_header(header: _internal.Header, output_path: PathLike, format: str = "json") -> None:
        """Save a parsed Header to a file using the Rust engine. Formats: json, tsv.

        Raises:
            GBFFFormatError: for an unsupported ``format``.
            GBFFWriteError: if the file cannot be written.
        """
        _internal.save_header(header, str(output_path), format)

    @staticmethod
    def save_record(record: _internal.GenbankRecord, output_path: PathLike, format: str = "json") -> None:
        """Save GBFF record to a file using the Rust engine. Formats: json.

        Raises:
            GBFFFormatError: for an unsupported ``format``.
            GBFFWriteError: if the file cannot be written.
        """
        _internal.save_record(record, str(output_path), format)

    @staticmethod
    def parse_selected_feature_region(origin: Optional[str], locations: List[_internal.Location]) -> str:
        """Extracts the DNA sequence corresponding to the provided feature locations.

        ``n^m`` (between two bases) and ``n.m`` (one unknown base within a
        range) locations denote no concrete bases and yield an empty sequence.

        Raises:
            GBFFSequenceError: if ``origin`` is ``None`` (record parsed with
                ``seq_parse=False`` or without an ``ORIGIN`` section), or if a
                location points into another record.
        """
        if origin is None:
            raise GBFFSequenceError(
                "the record has no sequence (it was parsed with seq_parse=False or has no ORIGIN section)"
            )
        remote = sorted({loc.remote for loc in locations if loc.remote})
        if remote:
            raise GBFFSequenceError(
                "the location refers to bases in other records ("
                + ", ".join(remote)
                + "); its sequence cannot be extracted from this record alone"
            )

        too_far = [f"{loc.start}..{loc.end}" for loc in locations
                   if max(loc.start, loc.end) > len(origin)]

        if too_far:
            raise GBFFSequenceError(
                f"location parts beyond the sequence of {len(origin)} bp: {', '.join(too_far)}"
            )

        return _internal.parse_selected_feature_region(origin, locations)

    @staticmethod
    def save_selected_fasta(header_name: str, sequence: str, path: PathLike) -> None:
        """Writes ``sequence`` to ``path`` as a single FASTA entry headed ``>header_name``.

        Raises:
            GBFFWriteError: if the file cannot be written.
        """
        _internal.save_selected_fasta(header_name, sequence, str(path))

    @staticmethod
    def feature_sequence(record: _internal.GenbankRecord, feature_index: int, protein: bool = False) -> str:
        """Sequence of feature ``feature_index`` of ``record``.

        With ``protein=False`` (default) this is the nucleotide sequence
        extracted from the record's ``ORIGIN``; with ``protein=True`` it is
        the feature's ``/translation`` (normally only present on CDS).

        Raises:
            IndexError: if ``feature_index`` is out of range.
            GBFFSequenceError: if the sequence is not available.
        """
        feature = _get_feature(record, feature_index)
        if protein:
            translation = next(
                (q.value for q in feature.qualifiers if q.key == "translation" and q.value), None
            )
            if translation is None:
                raise GBFFSequenceError(
                    f"feature {feature_index} ({feature.key}) has no /translation qualifier"
                )
            return translation
        return GBFFParser.parse_selected_feature_region(record.origin, feature.location)

    @staticmethod
    def ncbi_fasta_header(record: _internal.GenbankRecord, feature_index: int, protein: bool = False) -> str:
        """NCBI-style FASTA definition line for feature ``feature_index``.

        Example::

            >lcl|NC_005816.1_cds_NP_995567.1_1 [locus_tag=YP_pPCP01] [db_xref=GeneID:2767718]
            [protein=...] [protein_id=NP_995567.1] [location=87..1109] [gbkey=CDS]

        Raises:
            IndexError: if ``feature_index`` is out of range.
        """
        _get_feature(record, feature_index)
        return _internal.ncbi_fasta_header(record, feature_index, protein)

    @staticmethod
    def feature_fasta(
        record: _internal.GenbankRecord,
        feature_index: int,
        protein: bool = False,
        line_width: int = 70,
    ) -> str:
        """Complete FASTA entry (NCBI-style header and wrapped sequence) for one feature.

        Raises:
            IndexError: if ``feature_index`` is out of range.
            GBFFSequenceError: if the sequence is not available.
        """
        sequence = GBFFParser.feature_sequence(record, feature_index, protein)
        header = GBFFParser.ncbi_fasta_header(record, feature_index, protein)
        return GBFFParser.format_fasta(header, sequence, line_width)

    @staticmethod
    def format_fasta(header: str, sequence: str, line_width: int = 70) -> str:
        """Formats one FASTA entry, wrapping the sequence at ``line_width`` (0 = no wrapping)."""
        if line_width < 0:
            raise ValueError("line_width must be >= 0")
        return _internal.format_fasta(header, sequence, line_width)

    @staticmethod
    def location_to_string(locations: List[_internal.Location]) -> str:
        """INSDC location string (``complement(join(1..10,20..30))``) of a location list."""
        return _internal.location_to_string(locations)


def _get_feature(record: _internal.GenbankRecord, feature_index: int) -> _internal.Feature:
    features = record.features
    if not isinstance(feature_index, int) or isinstance(feature_index, bool):
        raise TypeError(f"feature_index must be int, not {type(feature_index).__name__}")
    if feature_index < 0 or feature_index >= len(features):
        raise IndexError(
            f"feature_index {feature_index} is out of range (record has {len(features)} features)"
        )
    return features[feature_index]


__all__ = ["GBFFParser", "GBFFError"]
