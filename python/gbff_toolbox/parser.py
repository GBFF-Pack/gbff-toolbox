from pathlib import Path
from typing import Dict, Any, Union
from . import _internal
from .exceptions import GBFFParseError
import os
import argparse

class GBFFParser:
    """Parser for GenBank Flat File (GBFF) format."""

    @staticmethod
    def parse_header_file(file_path: Union[str, Path]) -> _internal.Header:
        """Parses only the top half (metadata) of the GenBank file."""
        path = Path(file_path)
        if not path.exists():
            raise FileNotFoundError(f"File not found: {path}")

        with open(path, "r", encoding="utf-8") as f:
            return GBFFParser.parse_header_string(f.read())

    @staticmethod
    def parse_header_string(content: str) -> _internal.Header:
        if not content.strip():
            raise ValueError("Cannot parse empty content.")
        try:
            return _internal.parse_raw(content)
        except ValueError as e:
            raise GBFFParseError(f"Rust engine failed to parse header: {e}")

    @staticmethod
    def parse_record_file(file_path: Union[str, Path], seq_parse: bool = False, write: bool = True, save_format: str = "json") -> _internal.GenbankRecord:
        """Parses the entire GenBank file, including Features and (optionally) the DNA Origin."""
        path = Path(file_path)
        if not path.exists():
            raise FileNotFoundError(f"File not found: {path}")

        with open(path, "r", encoding="utf-8") as f:
            if write:
                output_path = path.with_suffix(f".{save_format}")
                GBFFParser.save_record(GBFFParser.parse_record_string(f.read(), seq_parse), output_path, save_format)
            return GBFFParser.parse_record_string(f.read(), seq_parse)

    @staticmethod
    def parse_record_string(content: str, seq_parse: bool = True) -> _internal.GenbankRecord:
        if not content.strip():
            raise ValueError("Cannot parse empty content.")
        try:
            return _internal.parse_record(content, seq_parse)
        except ValueError as e:
            raise GBFFParseError(f"Rust engine failed to parse full record: {e}")

    @staticmethod
    def save_header(header: _internal.Header, output_path: Union[str, Path], format: str = "json") -> None:
        """Save a parsed Header to a file using the Rust engine. Formats: json, tsv."""
        try:
            _internal.save_header(header, str(output_path), format)
        except ValueError as e:
            raise GBFFParseError(f"Rust engine failed to save: {e}")


    @staticmethod
    def save_record(record: _internal.GenbankRecord, output_path: Union[str, Path], format: str = "json") -> None:
        """Save GBFF record to a file using the Rust engine. Formats: json."""
        try:
            _internal.save_record(record, str(output_path), format)
        except ValueError as e:
            raise GBFFParseError(f"Rust engine failed to save: {e}")

    @staticmethod
    def parse_selected_feature_region(origin: str, locations: list[_internal.Location]) -> str:
        """Extracts the DNA sequence corresponding to the provided feature locations."""
        try:
            return _internal.parse_selected_feature_region(origin, locations)
        except ValueError as e:
            raise GBFFParseError(f"Rust engine failed to extract feature region: {e}")

    @staticmethod
    def save_selected_fasta(header_name: str, sequence: str, path: Union[str, Path]) -> None:
        try:
            return _internal.save_selected_fasta(header_name, sequence, path)
        except ValueError as e:
            raise GBFFParseError(f"Rust engine failed to save: {e}")
