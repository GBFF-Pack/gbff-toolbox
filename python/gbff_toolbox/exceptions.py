class GBFFError(Exception):
    """Base class for exceptions in this module."""
    pass

class GBFFParseError(GBFFError):
    """Exception raised in the case of the failure of the Rust parser."""
    pass