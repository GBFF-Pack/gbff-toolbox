"""gbff_toolbox: fast GenBank Flat File parsing, backed by Rust."""

from .exceptions import (
    GBFFError,
    GBFFFormatError,
    GBFFParseError,
    GBFFSequenceError,
    GBFFWriteError,
)
from .parser import GBFFParser

try:
    from importlib.metadata import PackageNotFoundError, version

    try:
        __version__ = version("gbff-toolbox")
    except PackageNotFoundError:  # pragma: no cover - running from a source tree
        __version__ = "0.0.0"
except ImportError:  # pragma: no cover - Python < 3.8
    __version__ = "0.0.0"

__all__ = [
    "GBFFParser",
    "GBFFError",
    "GBFFParseError",
    "GBFFFormatError",
    "GBFFWriteError",
    "GBFFSequenceError",
    "__version__",
]
