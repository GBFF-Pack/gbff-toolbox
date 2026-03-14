from pathlib import Path
from typing import Dict, Any, Union
from . import _internal
from .exceptions import GBFFParseError

class GBFFParser:
    """Parser for GenBank Flat File (GBFF) format."""
    @staticmethod
    def parse_file(file_path: Union[str, Path]) -> _internal.Header:
        path = Path(file_path)
        if not path.exists():
            raise FileNotFoundError(f"File not found: {path}")

        with open(path, "r", encoding="utf-8") as f:
            content = f.read()

        return GBFFParser.parse_string(content)

    @staticmethod
    def parse_string(content: str) -> _internal.Header:
        if not content.strip():
            raise ValueError("Cannot parse empty content.")

        try:
            return _internal.parse_raw(content)
        except ValueError as e:
            raise GBFFParseError(f"Rust engine failed: {e}")

    @staticmethod
    def save_header(header: _internal.Header, output_path: Union[str, Path], format: str = "json") -> None:
        """Save a parsed Header to a file using the Rust engine. Formats: json, tsv."""
        try:
            _internal.save_header(header, str(output_path), format)
        except ValueError as e:
            raise GBFFParseError(f"Rust engine failed to save: {e}")