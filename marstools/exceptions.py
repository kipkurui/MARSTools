"""Custom exceptions for MARSTools."""


class MARSToolsError(Exception):
    """Base exception for all MARSTools errors."""
    pass


class MotifNotFoundError(MARSToolsError):
    """Raised when a motif cannot be found in the input file."""
    pass


class InvalidSequenceError(MARSToolsError):
    """Raised when a sequence contains invalid characters."""
    pass


class InvalidMemeFormatError(MARSToolsError):
    """Raised when MEME file format is invalid or corrupted."""
    pass


class ExternalToolError(MARSToolsError):
    """Raised when an external tool execution fails."""

    def __init__(self, tool_name: str, message: str, stderr: str = ""):
        self.tool_name = tool_name
        self.stderr = stderr
        super().__init__(f"{tool_name} error: {message}")


class ConfigurationError(MARSToolsError):
    """Raised when configuration is invalid or missing."""
    pass


class FileFormatError(MARSToolsError):
    """Raised when input file format is incorrect."""
    pass


class DependencyError(MARSToolsError):
    """Raised when a required dependency is not found."""
    pass
