"""Exception hierarchy. Every expected failure derives from :class:`VariantScopeError`."""


class VariantScopeError(Exception):
    """Base class for all errors VariantScope raises deliberately."""


class ConfigError(VariantScopeError):
    """A configuration file or value is invalid."""


class InputFileError(VariantScopeError):
    """An input file is missing, unreadable, or not the declared format."""


class HeaderError(InputFileError):
    """The VCF header is absent or structurally invalid."""


class RecordError(VariantScopeError):
    """A single VCF data line violates the specification and cannot be interpreted."""

    def __init__(self, code: str, message: str) -> None:
        """Store a stable ``code`` next to the readable message."""
        super().__init__(message)
        self.code = code


class ReferenceMismatchError(VariantScopeError):
    """The reference FASTA is unusable or inconsistent with the VCF."""


class AnnotationError(VariantScopeError):
    """An annotation source could not be parsed or executed."""


class ToolUnavailableError(AnnotationError):
    """An optional external tool or library is not installed."""
