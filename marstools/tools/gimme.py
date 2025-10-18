"""GimmeMotifs tool wrapper for motif performance assessment."""

import os
from pathlib import Path
from typing import Optional, Dict, List
import tempfile

from .base import ExternalToolWrapper, ToolResult


class GimmeMotifs(ExternalToolWrapper):
    """Wrapper for GimmeMotifs ROC analysis tool.

    GimmeMotifs performs motif performance assessment using ROC analysis
    and provides various metrics (AUC, MNCP, enrichment, recall).

    Example:
        >>> gimme = GimmeMotifs()
        >>> result = gimme.run_roc(
        ...     motif_file=Path("motifs.meme"),
        ...     sequences_file=Path("peaks.fa"),
        ...     background_file=Path("background.fa"),
        ...     output_file=Path("results.txt")
        ... )
        >>> print(f"Success: {result.success}")
    """

    def __init__(
        self,
        tool_path: Optional[str] = None,
        timeout: Optional[int] = 600,
        **kwargs
    ):
        """Initialize GimmeMotifs wrapper.

        Args:
            tool_path: Path to GimmeMotifs installation (optional)
            timeout: Maximum execution time in seconds (default: 600)
            **kwargs: Additional arguments for ExternalToolWrapper
        """
        super().__init__(tool_path=tool_path, timeout=timeout, **kwargs)

        # Determine gimme binary path
        if tool_path:
            self.gimme_bin = Path(tool_path) / "gimme"
        else:
            # Use gimme from PATH or MEME_BIN_PATH environment variable
            meme_path = os.environ.get('MEME_BIN_PATH', '/usr/local/bin')
            # Check if gimme is in meme path, otherwise assume it's in PATH
            gimme_candidate = Path(meme_path) / "gimme"
            if gimme_candidate.exists():
                self.gimme_bin = gimme_candidate
            else:
                self.gimme_bin = "gimme"  # Will use PATH

    def meme_to_gimme_format(
        self,
        meme_file: Path,
        output_file: Path
    ) -> None:
        """Convert MEME format motif file to GimmeMotifs format.

        Args:
            meme_file: Path to MEME format motif file
            output_file: Path for GimmeMotifs format output

        The GimmeMotifs format is a simplified version with:
        >MotifName
        A_prob C_prob G_prob T_prob
        ...
        """
        self.logger.info(f"Converting {meme_file} to GimmeMotifs format")

        with open(meme_file) as motif_in, open(output_file, 'w') as motif_out:
            for line in motif_in:
                if line.startswith("MOTIF"):
                    # Write motif name
                    parts = line.split()
                    if len(parts) > 2:
                        motif_out.write(f">{parts[1]}\n")
                    else:
                        motif_out.write(f">{parts[1]}")

                elif line.startswith('letter-probability'):
                    # Skip header line
                    continue

                elif line.startswith('  '):
                    # Write probability matrix rows
                    parts = line.split()
                    if len(parts) >= 4:
                        motif_out.write(f"{parts[0]}\t{parts[1]}\t{parts[2]}\t{parts[3]}\n")

    def run_roc(
        self,
        motif_file: Path,
        sequences_file: Path,
        background_file: Path,
        output_file: Optional[Path] = None
    ) -> ToolResult:
        """Run GimmeMotifs ROC analysis.

        Args:
            motif_file: Path to motif file (MEME format)
            sequences_file: Path to sequences file (FASTA format)
            background_file: Path to background sequences (FASTA format)
            output_file: Optional path for output metrics

        Returns:
            ToolResult with execution results

        Raises:
            FileNotFoundError: If input files don't exist
            ExternalToolError: If gimme execution fails
        """
        # Validate inputs
        self.validate_input_file(motif_file)
        self.validate_input_file(sequences_file)
        self.validate_input_file(background_file)

        # Convert MEME to GimmeMotifs format
        temp_motif = Path(tempfile.mktemp(suffix=".motif"))
        try:
            self.meme_to_gimme_format(motif_file, temp_motif)

            # Build command
            cmd = [
                str(self.gimme_bin),
                "roc",
                str(temp_motif),
                str(sequences_file),
                str(background_file)
            ]

            # Execute
            self.logger.info(f"Running GimmeMotifs ROC on {motif_file}")
            result = self._execute_command(cmd)

            # Save output if requested
            output_files = {}
            if output_file:
                output_file.parent.mkdir(parents=True, exist_ok=True)
                with open(output_file, 'w') as f:
                    f.write(result.stdout)
                output_files["metrics"] = output_file

            return ToolResult(
                returncode=result.returncode,
                stdout=result.stdout,
                stderr=result.stderr,
                output_files=output_files
            )

        finally:
            # Clean up temporary motif file
            if temp_motif.exists():
                temp_motif.unlink()

    def parse_roc_output(self, output_text: str) -> List[Dict[str, float]]:
        """Parse GimmeMotifs ROC output.

        Args:
            output_text: Output text from gimme roc command

        Returns:
            List of dictionaries with metrics for each motif
        """
        results = []
        lines = output_text.strip().split('\n')

        # Find header line
        header_idx = None
        for i, line in enumerate(lines):
            if line.startswith("Motif"):
                header_idx = i
                break

        if header_idx is None:
            self.logger.warning("Could not find header in GimmeMotifs output")
            return results

        # Parse data lines
        for line in lines[header_idx + 1:]:
            if not line.strip():
                continue

            parts = line.split('\t')
            if len(parts) < 6:
                continue

            try:
                result = {
                    'motif': parts[0].strip(),
                    'roc_auc': float(parts[1]),
                    'mncp': float(parts[2]),
                    'enr_at_5_fdr': float(parts[3]),
                    'max_enr': float(parts[4]),
                    'recall_at_10_fdr': float(parts[5])
                }
                results.append(result)
            except (ValueError, IndexError) as e:
                self.logger.debug(f"Could not parse line: {line} - {e}")
                continue

        return results
