"""Exceptions raised by gbff_toolbox.

Every exception the package raises on purpose derives from :class:`GBFFError`,
so ``except GBFFError`` catches all of them. The more specific classes also
derive from the matching built-in exception (``ValueError`` or ``OSError``),
so code that already catches those keeps working.

The Rust extension raises these classes directly (see ``src/lib.rs``), with
the structured details of the failure available as attributes::

    try:
        record = GBFFParser.parse_record_file("broken.gb")
    except GBFFParseError as e:
        print(e.line, e.column, e.section, e.feature)
        print(e.line_text)
        print(e.reason)
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional


class GBFFError(Exception):
    """Base class for every error raised by gbff_toolbox."""


class GBFFParseError(GBFFError, ValueError):
    """The content could not be parsed as a GenBank flat file record.

    Attributes:
        message: The full, formatted error message (also ``str(error)``).
        reason: Short explanation of what is wrong, without location details.
        section: Part of the record being parsed when the error happened:
            the header keyword (``"LOCUS"``, ``"SOURCE"``, ``"REFERENCE"``,
            ...), ``"FEATURES"`` or ``"ORIGIN"``; ``None`` if unknown.
        feature: Key of the feature-table entry being parsed (e.g. ``"CDS"``)
            when the error is inside ``FEATURES``; otherwise ``None``.
        line: 1-based line number of the error, or ``None``.
        column: 1-based column number of the error, or ``None``.
        line_text: The offending line (possibly truncated), or ``None``.
        path: The file being parsed, when parsing from a file; otherwise
            ``None``.
    """

    def __init__(
        self,
        message: str,
        *,
        reason: Optional[str] = None,
        section: Optional[str] = None,
        feature: Optional[str] = None,
        line: Optional[int] = None,
        column: Optional[int] = None,
        line_text: Optional[str] = None,
        path: Optional[str] = None,
    ) -> None:
        super().__init__(message)
        self.message = message
        self.reason = reason if reason is not None else message
        self.section = section
        self.feature = feature
        self.line = line
        self.column = column
        self.line_text = line_text
        self.path = path

    def _details(self) -> Dict[str, Any]:
        return {
            "reason": self.reason,
            "section": self.section,
            "feature": self.feature,
            "line": self.line,
            "column": self.column,
            "line_text": self.line_text,
            "path": self.path,
        }

    def to_dict(self) -> Dict[str, Any]:
        """The error as a JSON-serialisable dict (e.g. for an API response)."""
        return {"message": self.message, **self._details()}

    def __str__(self) -> str:
        if self.path:
            return f"{self.path}: {self.message}"
        return self.message

    def __reduce__(self):
        return (_rebuild, (type(self), self.message, self._details()))


class GBFFFormatError(GBFFError, ValueError):
    """An unsupported output format was requested.

    Attributes:
        format: The format that was requested.
        supported: The formats that are supported for that operation.
    """

    def __init__(self, message: str, *, format: Optional[str] = None, supported: Optional[List[str]] = None) -> None:
        super().__init__(message)
        self.message = message
        self.format = format
        self.supported = list(supported or [])

    def __reduce__(self):
        return (_rebuild, (type(self), self.message, {"format": self.format, "supported": self.supported}))


class GBFFWriteError(GBFFError, OSError):
    """Writing an output file failed (missing directory, permissions, ...).

    Attributes:
        path: The file that could not be written.
    """

    def __init__(self, message: str, *, path: Optional[str] = None) -> None:
        super().__init__(message)
        self.message = message
        self.path = path

    def __str__(self) -> str:
        return self.message

    def __reduce__(self):
        return (_rebuild, (type(self), self.message, {"path": self.path}))


class GBFFSequenceError(GBFFError, ValueError):
    """A sequence was requested that cannot be produced from the record.

    Raised, for example, when extracting a feature from a record parsed with
    ``seq_parse=False`` or without an ``ORIGIN`` section, when a feature's
    location points into another record (``AL121804.2:41..610``), or when a
    protein sequence is requested for a feature without ``/translation``.
    """


def _rebuild(cls, message, kwargs):
    return cls(message, **kwargs)


__all__ = [
    "GBFFError",
    "GBFFParseError",
    "GBFFFormatError",
    "GBFFWriteError",
    "GBFFSequenceError",
]
