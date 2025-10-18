"""CentriMo tool wrapper for motif enrichment analysis."""

import os
import shutil
from pathlib import Path
from typing import Optional, List
import tempfile

from .base import ExternalToolWrapper, ToolResult
from ..exceptions import ExternalToolError


class CentriMo(ExternalToolWrapper):
    """Wrapper for CentriMo motif enrichment analysis tool.

    CentriMo performs motif enrichment analysis to determine if motifs are
    centrally enriched in sequences.

    Example:
        >>> centrimo = CentriMo(tool_path="/path/to/meme/bin")
        >>> result = centrimo.run(
        ...     sequences_file=Path("peaks.fa"),
        ...     motif_file=Path("motifs.meme"),
        ...     output_dir=Path("results/centrimo"),
        ...     background_file=Path("background.fa")
        ... )
        >>> print(f"Success: {result.success}")
    """

    def __init__(
        self,
        tool_path: Optional[str] = None,
        timeout: Optional[int] = 600,
        **kwargs
    ):
        """Initialize CentriMo wrapper.

        Args:
            tool_path: Path to MEME Suite bin directory
            timeout: Maximum execution time in seconds (default: 600)
            **kwargs: Additional arguments for ExternalToolWrapper
        """
        super().__init__(tool_path=tool_path, timeout=timeout, **kwargs)

        # Determine tool paths
        if tool_path:
            self.centrimo_bin = Path(tool_path) / "centrimo"
            self.fasta_markov_bin = Path(tool_path) / "fasta-get-markov"
        else:
            # Try to find in PATH or use environment variable
            meme_path = os.environ.get('MEME_BIN_PATH', '/usr/local/bin')
            self.centrimo_bin = Path(meme_path) / "centrimo"
            self.fasta_markov_bin = Path(meme_path) / "fasta-get-markov"

    def generate_background_model(
        self,
        sequences_file: Path,
        output_file: Path
    ) -> None:
        """Generate background model using fasta-get-markov.

        Args:
            sequences_file: Path to FASTA sequences file
            output_file: Path for background model output

        Raises:
            ExternalToolError: If background model generation fails
        """
        cmd = [
            str(self.fasta_markov_bin),
            str(sequences_file),
            str(output_file)
        ]

        self.logger.info(f"Generating background model from {sequences_file}")
        try:
            self._execute_command(cmd)
        except Exception as e:
            raise ExternalToolError(
                "CentriMo",
                "Failed to generate background model",
                str(e)
            )

    def run(
        self,
        sequences_file: Path,
        motif_file: Path,
        output_dir: Path,
        background_file: Optional[Path] = None,
        local: bool = True,
        optimize_score: bool = True,
        score_threshold: float = 5.0,
        evalue_threshold: float = 100000.0,
        verbosity: int = 1
    ) -> ToolResult:
        """Run CentriMo motif enrichment analysis.

        Args:
            sequences_file: Path to FASTA format sequences file
            motif_file: Path to MEME format motif file
            output_dir: Directory for output files
            background_file: Optional FASTA file for background sequences
            local: Use local mode (default: True)
            optimize_score: Optimize score threshold (default: True)
            score_threshold: Score threshold (default: 5.0)
            evalue_threshold: E-value threshold (default: 100000.0)
            verbosity: Verbosity level (default: 1)

        Returns:
            ToolResult with execution results

        Raises:
            FileNotFoundError: If input files don't exist
            ExternalToolError: If CentriMo execution fails
        """
        # Validate inputs
        self.validate_input_file(sequences_file)
        self.validate_input_file(motif_file)
        self.ensure_output_dir(output_dir)

        # Generate background model if not provided
        bg_model_file = None
        temp_bg_file = None
        if background_file is None:
            # Create temporary background model
            temp_bg_file = Path(tempfile.mktemp(suffix=".bg"))
            try:
                self.generate_background_model(sequences_file, temp_bg_file)
                bg_model_file = temp_bg_file
            except Exception as e:
                if temp_bg_file and temp_bg_file.exists():
                    temp_bg_file.unlink()
                raise
        else:
            self.validate_input_file(background_file)

        # Build command
        cmd = [
            str(self.centrimo_bin),
            "--oc", str(output_dir),
            "--verbosity", str(verbosity)
        ]

        if local:
            cmd.append("--local")
        if optimize_score:
            cmd.append("--optimize_score")

        cmd.extend(["--score", str(score_threshold)])
        cmd.extend(["--ethresh", str(evalue_threshold)])

        if background_file:
            cmd.extend(["--neg", str(background_file)])
        if bg_model_file:
            cmd.extend(["--bfile", str(bg_model_file)])

        cmd.append(str(sequences_file))
        cmd.append(str(motif_file))

        # Execute
        self.logger.info(f"Running CentriMo on {sequences_file}")
        try:
            result = self._execute_command(cmd)

            # Find output files
            centrimo_txt = output_dir / "centrimo.txt"
            centrimo_html = output_dir / "centrimo.html"

            output_files = {}
            if centrimo_txt.exists():
                output_files["centrimo_txt"] = centrimo_txt
            if centrimo_html.exists():
                output_files["centrimo_html"] = centrimo_html

            return ToolResult(
                returncode=result.returncode,
                stdout=result.stdout,
                stderr=result.stderr,
                output_files=output_files
            )

        finally:
            # Clean up temporary background file
            if temp_bg_file and temp_bg_file.exists():
                temp_bg_file.unlink()

    def parse_results(self, centrimo_txt: Path) -> List[dict]:
        """Parse CentriMo results file.

        Args:
            centrimo_txt: Path to centrimo.txt output file

        Returns:
            List of dictionaries with results for each motif
        """
        results = []

        with open(centrimo_txt) as f:
            for line in f:
                # Skip comments
                if line.startswith("#"):
                    continue

                parts = line.strip().split('\t')
                if len(parts) < 6:
                    continue

                result = {
                    'motif_id': parts[1],
                    'motif_alt_id': parts[2],
                    'consensus': parts[3],
                    'evalue': float(parts[4]),
                    'adj_pvalue': float(parts[5]) if len(parts) > 5 else None,
                    'log_adj_pvalue': -float(parts[5]) if len(parts) > 5 else None
                }
                results.append(result)

        return results
