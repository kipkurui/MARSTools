"""FISim tool wrapper for motif comparison."""

import sys
from pathlib import Path
from typing import Optional

from .base import ExternalToolWrapper, ToolResult


class FISim(ExternalToolWrapper):
    """Wrapper for FISim motif comparison tool.

    FISim compares motifs and computes similarity scores between them.

    Example:
        >>> fisim = FISim(tool_path="/path/to/MARSTools")
        >>> result = fisim.run(
        ...     motif_file=Path("motifs.meme"),
        ...     output_file=Path("output.fisim"),
        ...     use_core=True
        ... )
        >>> print(f"Success: {result.success}")
    """

    def __init__(
        self,
        tool_path: Optional[str] = None,
        timeout: Optional[int] = 300,
        **kwargs
    ):
        """Initialize FISim wrapper.

        Args:
            tool_path: Path to MARSTools installation directory
            timeout: Maximum execution time in seconds (default: 300)
            **kwargs: Additional arguments for ExternalToolWrapper
        """
        super().__init__(tool_path=tool_path, timeout=timeout, **kwargs)

        # Determine FISim script path
        if tool_path:
            self.fisim_script = Path(tool_path) / "FISIM" / "fisim.py"
        else:
            # Try to find in the package
            import marstools
            pkg_path = Path(marstools.__file__).parent.parent
            self.fisim_script = pkg_path / "FISIM" / "fisim.py"

    def run(
        self,
        motif_file: Path,
        output_file: Path,
        use_core: bool = True,
        use_id: bool = True
    ) -> ToolResult:
        """Run FISim motif comparison.

        Args:
            motif_file: Path to MEME format motif file
            output_file: Path for output results
            use_core: Whether to use core comparison mode
            use_id: Whether to include ID in output

        Returns:
            ToolResult with execution results

        Raises:
            FileNotFoundError: If input file doesn't exist
            ExternalToolError: If FISim execution fails
        """
        # Validate inputs
        self.validate_input_file(motif_file)
        self.ensure_output_dir(output_file)

        # Build command
        cmd = [
            sys.executable,  # Use current Python interpreter
            str(self.fisim_script),
            "-fileList", str(motif_file),
            "-o", str(output_file)
        ]

        if use_core:
            cmd.append("-core")
        if use_id:
            cmd.append("-ID")

        # Execute
        self.logger.info(f"Running FISim on {motif_file}")
        result = self._execute_command(cmd)

        return ToolResult(
            returncode=result.returncode,
            stdout=result.stdout,
            stderr=result.stderr,
            output_files={"result": output_file}
        )
