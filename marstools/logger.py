"""Logging configuration for MARSTools."""

import logging
import sys
from pathlib import Path
from typing import Optional


def setup_logging(
    verbose: int = 0,
    log_file: Optional[Path] = None,
    format_string: Optional[str] = None
) -> logging.Logger:
    """Configure logging for MARSTools.

    Args:
        verbose: Verbosity level (0=WARNING, 1=INFO, 2=DEBUG)
        log_file: Optional path to log file
        format_string: Optional custom format string

    Returns:
        Configured logger instance
    """
    # Determine log level based on verbosity
    level_map = {
        0: logging.WARNING,
        1: logging.INFO,
        2: logging.DEBUG
    }
    level = level_map.get(min(verbose, 2), logging.WARNING)

    # Default format
    if format_string is None:
        format_string = '%(asctime)s - %(name)s - %(levelname)s - %(message)s'

    # Create handlers
    handlers = [logging.StreamHandler(sys.stdout)]
    if log_file:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        handlers.append(logging.FileHandler(log_file))

    # Configure root logger
    logging.basicConfig(
        level=level,
        format=format_string,
        handlers=handlers,
        force=True  # Override any existing configuration
    )

    # Get MARSTools logger
    logger = logging.getLogger('marstools')
    logger.setLevel(level)

    return logger


def get_logger(name: str) -> logging.Logger:
    """Get a logger with the given name under marstools namespace.

    Args:
        name: Logger name (will be prefixed with 'marstools.')

    Returns:
        Logger instance
    """
    return logging.getLogger(f'marstools.{name}')
