"""Score-based motif assessment module.

This module provides classes and functions for assessing motif quality
using ChIP-seq data and various scoring methods.
"""

from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Dict, Optional, Tuple
import pandas as pd
import numpy as np

from ..scoring.base import MotifScorer
from ..config import AssessmentConfig
from ..logger import get_logger
from .metrics import compute_all_metrics

logger = get_logger('assessment')


@dataclass
class AssessmentResults:
    """Results from motif assessment.

    Attributes:
        motif_name: Name of the assessed motif
        scoring_method: Name of the scoring method used
        auc: Area Under ROC Curve
        mncp: Mean Normalized Conditional Probability
        spearman: Spearman correlation coefficient
        pearson: Pearson correlation coefficient
        raw_scores: List of predicted scores for sequences
        observed_scores: List of observed scores (ChIP-seq intensities)
        num_sequences: Number of sequences assessed
        cell_line: Cell line or dataset identifier
    """
    motif_name: str
    scoring_method: str
    auc: float
    mncp: float
    spearman: float
    pearson: float
    raw_scores: List[float] = field(default_factory=list)
    observed_scores: List[float] = field(default_factory=list)
    num_sequences: int = 0
    cell_line: str = ""

    def to_dict(self) -> Dict[str, any]:
        """Convert results to dictionary."""
        return {
            'motif_name': self.motif_name,
            'scoring_method': self.scoring_method,
            'auc': self.auc,
            'mncp': self.mncp,
            'spearman': self.spearman,
            'pearson': self.pearson,
            'num_sequences': self.num_sequences,
            'cell_line': self.cell_line
        }

    def __str__(self) -> str:
        """String representation of results."""
        return (
            f"Assessment Results for {self.motif_name} ({self.scoring_method})\n"
            f"  AUC:      {self.auc:.4f}\n"
            f"  MNCP:     {self.mncp:.4f}\n"
            f"  Spearman: {self.spearman:.4f}\n"
            f"  Pearson:  {self.pearson:.4f}\n"
            f"  Sequences: {self.num_sequences}"
        )


class MotifAssessment:
    """Main class for motif assessment using ChIP-seq data.

    This class coordinates scoring sequences with a motif and computing
    assessment metrics against ChIP-seq data.

    Example:
        >>> from marstools import MaxOccupancyScorer, PWM, ScoringConfig
        >>> from marstools.assessment import MotifAssessment
        >>>
        >>> # Create a scorer
        >>> pwm = PWM.from_meme_file("motifs.meme", "CTCF")
        >>> scorer = MaxOccupancyScorer(pwm, ScoringConfig())
        >>>
        >>> # Run assessment
        >>> assessment = MotifAssessment(scorer, motif_name="CTCF")
        >>> results = assessment.assess_file("chipseq_data.txt")
        >>> print(results)
    """

    def __init__(
        self,
        scorer: MotifScorer,
        motif_name: str = "",
        config: Optional[AssessmentConfig] = None
    ):
        """Initialize motif assessment.

        Args:
            scorer: MotifScorer instance to use for scoring
            motif_name: Name of the motif being assessed
            config: Assessment configuration
        """
        self.scorer = scorer
        self.motif_name = motif_name or getattr(scorer.pwm, 'name', 'Unknown')
        self.config = config or AssessmentConfig()
        self.logger = logger

    def load_chipseq_file(
        self,
        filepath: Path
    ) -> Tuple[List[str], List[float]]:
        """Load sequences and observed scores from ChIP-seq file.

        The file should be tab-delimited with format:
        - 2 columns: name/location, sequence
        - 3 columns: name/location, intensity_score, sequence

        Args:
            filepath: Path to ChIP-seq data file

        Returns:
            Tuple of (sequences, observed_scores)
        """
        self.logger.info(f"Loading ChIP-seq data from {filepath}")

        df = pd.read_table(filepath, header=None)

        if len(df.columns) == 3:
            # Format: location, score, sequence
            sequences = df[2].tolist()
            observed_scores = df[1].tolist()
        elif len(df.columns) == 2:
            # Format: location, sequence (no intensity scores)
            sequences = df[1].tolist()
            observed_scores = [0.0] * len(sequences)
        else:
            raise ValueError(
                f"ChIP-seq file must have 2 or 3 columns, found {len(df.columns)}"
            )

        self.logger.info(f"Loaded {len(sequences)} sequences")
        return sequences, observed_scores

    def assess_file(
        self,
        filepath: Path,
        cell_line: str = ""
    ) -> AssessmentResults:
        """Assess motif against ChIP-seq data from a file.

        Args:
            filepath: Path to ChIP-seq data file
            cell_line: Optional cell line identifier

        Returns:
            AssessmentResults object with all metrics
        """
        # Load data
        sequences, observed_scores = self.load_chipseq_file(filepath)

        # Extract cell line from filename if not provided
        if not cell_line:
            cell_line = filepath.stem.split('.')[0]

        # Score sequences
        self.logger.info(f"Scoring {len(sequences)} sequences")
        predicted_scores = self.scorer.score_sequences(sequences)

        # Compute cutoff (half the sequences are assumed to be positive)
        cutoff = len(sequences) // 2

        # Determine label based on scoring method
        # Energy scoring: lower is better (label=0)
        # All others: higher is better (label=1)
        scorer_name = self.scorer.__class__.__name__.lower()
        label = 0 if 'energy' in scorer_name else 1

        self.logger.info(f"Computing metrics (cutoff={cutoff}, label={label})")

        # Compute all metrics
        auc, mncp, spearman, pearson = compute_all_metrics(
            observed_scores,
            predicted_scores,
            cutoff,
            label
        )

        # Create results object
        results = AssessmentResults(
            motif_name=self.motif_name,
            scoring_method=scorer_name,
            auc=auc,
            mncp=mncp,
            spearman=spearman,
            pearson=pearson,
            raw_scores=predicted_scores,
            observed_scores=observed_scores,
            num_sequences=len(sequences),
            cell_line=cell_line
        )

        self.logger.info(f"Assessment complete: AUC={auc:.4f}, MNCP={mncp:.4f}")
        return results

    def assess_multiple_files(
        self,
        filepaths: List[Path]
    ) -> List[AssessmentResults]:
        """Assess motif against multiple ChIP-seq data files.

        Args:
            filepaths: List of paths to ChIP-seq data files

        Returns:
            List of AssessmentResults, one per file
        """
        results = []

        for filepath in filepaths:
            try:
                result = self.assess_file(filepath)
                results.append(result)
            except Exception as e:
                self.logger.error(f"Failed to assess {filepath}: {e}")
                continue

        return results

    def compute_average_metrics(
        self,
        results: List[AssessmentResults]
    ) -> Dict[str, float]:
        """Compute average metrics across multiple assessments.

        Args:
            results: List of AssessmentResults

        Returns:
            Dictionary with average metrics
        """
        if not results:
            return {}

        avg_auc = np.mean([r.auc for r in results])
        avg_mncp = np.mean([r.mncp for r in results])
        avg_spearman = np.mean([r.spearman for r in results])
        avg_pearson = np.mean([r.pearson for r in results])

        return {
            'average_auc': avg_auc,
            'average_mncp': avg_mncp,
            'average_spearman': avg_spearman,
            'average_pearson': avg_pearson,
            'num_files': len(results)
        }

    def save_results(
        self,
        results: List[AssessmentResults],
        output_file: Path,
        include_average: bool = True
    ) -> None:
        """Save assessment results to a file.

        Args:
            results: List of AssessmentResults
            output_file: Path to output file
            include_average: Whether to include average metrics
        """
        output_file.parent.mkdir(parents=True, exist_ok=True)

        with open(output_file, 'w') as f:
            # Write header
            f.write("Cell_Lab\tMotif\tAUC\tMNCP\tPearson\tSpearman\n")

            # Write individual results
            for result in results:
                f.write(
                    f"{result.cell_line}\t{result.motif_name}\t"
                    f"{result.auc:.6f}\t{result.mncp:.6f}\t"
                    f"{result.pearson:.6f}\t{result.spearman:.6f}\n"
                )

            # Write average if requested
            if include_average and results:
                avg = self.compute_average_metrics(results)
                f.write(
                    f"Average\t{results[0].motif_name}\t"
                    f"{avg['average_auc']:.3f}\t{avg['average_mncp']:.3f}\t"
                    f"{avg['average_pearson']:.3f}\t{avg['average_spearman']:.3f}\n"
                )

        self.logger.info(f"Results saved to {output_file}")
