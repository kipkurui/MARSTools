"""Base classes for external tool wrappers."""

from abc import ABC, abstractmethod
import subprocess
from pathlib import Path
from typing import List, Dict, Any, Optional
from dataclasses import dataclass

from ..exceptions import ExternalToolError
from ..logger import get_logger


@dataclass
class ToolResult:
    """Result from running an external tool.

    Attributes:
        returncode: Process return code (0 for success)
        stdout: Standard output from the tool
        stderr: Standard error from the tool
        output_files: Dictionary mapping output names to file paths
        success: Whether the tool ran successfully
    """
    returncode: int
    stdout: str
    stderr: str
    output_files: Dict[str, Path]

    @property
    def success(self) -> bool:
        """Check if tool execution was successful."""
        return self.returncode == 0

    def __str__(self) -> str:
        """String representation of result."""
        status = "SUCCESS" if self.success else f"FAILED (code {self.returncode})"
        return (
            f"ToolResult: {status}\n"
            f"  Output files: {list(self.output_files.keys())}\n"
            f"  Stdout: {len(self.stdout)} chars\n"
            f"  Stderr: {len(self.stderr)} chars"
        )


class ExternalToolWrapper(ABC):
    """Abstract base class for external bioinformatics tool wrappers.

    This class provides a safe, consistent interface for running external
    tools using subprocess instead of os.system().

    Example:
        >>> class MyTool(ExternalToolWrapper):
        ...     def run(self, input_file: Path, output_file: Path) -> ToolResult:
        ...         cmd = ['mytool', str(input_file), '-o', str(output_file)]
        ...         result = self._execute_command(cmd)
        ...         return ToolResult(
        ...             returncode=result.returncode,
        ...             stdout=result.stdout,
        ...             stderr=result.stderr,
        ...             output_files={'result': output_file}
        ...         )
    """

    def __init__(
        self,
        tool_path: Optional[str] = None,
        timeout: Optional[int] = None,
        capture_output: bool = True,
        check_returncode: bool = True
    ):
        """Initialize external tool wrapper.

        Args:
            tool_path: Path to the tool executable or installation directory
            timeout: Maximum execution time in seconds (None for no timeout)
            capture_output: Whether to capture stdout/stderr
            check_returncode: Whether to raise exception on non-zero return
        """
        self.tool_path = tool_path
        self.timeout = timeout
        self.capture_output = capture_output
        self.check_returncode = check_returncode
        self.logger = get_logger(f'tools.{self.__class__.__name__}')

    def _execute_command(
        self,
        cmd: List[str],
        cwd: Optional[Path] = None,
        env: Optional[Dict[str, str]] = None,
        **kwargs
    ) -> subprocess.CompletedProcess:
        """Execute command safely using subprocess.

        Args:
            cmd: Command and arguments as a list
            cwd: Working directory for command execution
            env: Environment variables for the command
            **kwargs: Additional arguments to subprocess.run()

        Returns:
            CompletedProcess object with results

        Raises:
            ExternalToolError: If command fails or times out
        """
        # Log the command
        cmd_str = ' '.join(str(c) for c in cmd)
        self.logger.info(f"Executing: {cmd_str}")
        if cwd:
            self.logger.debug(f"Working directory: {cwd}")

        try:
            result = subprocess.run(
                cmd,
                capture_output=self.capture_output,
                text=True,
                timeout=self.timeout,
                check=self.check_returncode,
                cwd=cwd,
                env=env,
                **kwargs
            )

            self.logger.debug(f"Command completed with return code {result.returncode}")
            return result

        except subprocess.TimeoutExpired as e:
            error_msg = f"Command timed out after {self.timeout}s"
            self.logger.error(error_msg)
            raise ExternalToolError(
                self.__class__.__name__,
                error_msg,
                str(e.stderr) if e.stderr else ""
            )

        except subprocess.CalledProcessError as e:
            error_msg = f"Command failed with return code {e.returncode}"
            self.logger.error(error_msg)
            if e.stderr:
                self.logger.error(f"Stderr: {e.stderr}")
            raise ExternalToolError(
                self.__class__.__name__,
                error_msg,
                e.stderr
            )

        except FileNotFoundError as e:
            error_msg = f"Command not found: {cmd[0]}"
            self.logger.error(error_msg)
            raise ExternalToolError(
                self.__class__.__name__,
                error_msg,
                str(e)
            )

        except Exception as e:
            error_msg = f"Unexpected error executing command"
            self.logger.exception(error_msg)
            raise ExternalToolError(
                self.__class__.__name__,
                error_msg,
                str(e)
            )

    @abstractmethod
    def run(self, **kwargs) -> ToolResult:
        """Run the tool with given parameters.

        This method must be implemented by subclasses to define
        the specific tool execution logic.

        Args:
            **kwargs: Tool-specific parameters

        Returns:
            ToolResult with outputs and status
        """
        pass

    def validate_input_file(self, filepath: Path) -> None:
        """Validate that input file exists and is readable.

        Args:
            filepath: Path to input file

        Raises:
            FileNotFoundError: If file doesn't exist
            PermissionError: If file isn't readable
        """
        if not filepath.exists():
            raise FileNotFoundError(f"Input file not found: {filepath}")
        if not filepath.is_file():
            raise ValueError(f"Path is not a file: {filepath}")
        if not filepath.stat().st_size > 0:
            self.logger.warning(f"Input file is empty: {filepath}")

    def ensure_output_dir(self, filepath: Path) -> None:
        """Ensure output directory exists.

        Args:
            filepath: Path to output file
        """
        filepath.parent.mkdir(parents=True, exist_ok=True)
