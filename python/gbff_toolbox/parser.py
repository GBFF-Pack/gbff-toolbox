from pathlib import Path
from typing import Dict, Any, Union
from . import _internal

class GBFFParser:
    @staticmethod
    def parse_file(file_path: Union[str, Path]) -> Dict[str, Any]:
        # This is valid. It returns None, but the code loads.
        pass

    @staticmethod
    def parse_string(content: str) -> Dict[str, Any]:
        pass