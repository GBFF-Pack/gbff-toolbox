from pathlib import Path
from typing import Dict, Any, Union
from . import _internal
from .exceptions import GBFFParseError

class GBFFParser:
    """Parser for GenBank Flat File (GBFF) format."""
    @staticmethod
    def parse_file(file_path: Union[str, Path]) -> _internal.Locus:
        path = Path(file_path)
        if not path.exists():
            raise FileNotFoundError(f"File not found: {path}")
        with open(path, "r", encoding="utf-8") as f:
            content = f.read()
        return GBFFParser.parse_string(content)

    @staticmethod
    def parse_string(content: str) -> _internal.Locus:
        if not content.strip():
            raise ValueError("Cannot parse empty content.")
        try:
            return _internal.parse_raw(content)
        except ValueError as e:
            raise GBFFParseError(f"Failed to parse GBFF content: {e}")