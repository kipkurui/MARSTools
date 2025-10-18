"""Base classes for motif scoring."""

from abc import ABC, abstractmethod
from typing import List, Dict
from pathlib import Path

from ..core.pwm import PWM
from ..config import ScoringConfig
from ..exceptions import InvalidSequenceError
from ..logger import get_logger

logger = get_logger('scoring')


class MotifScorer(ABC):
    """Abstract base class for motif scoring algorithms."""

    def __init__(self, pwm: PWM, config: ScoringConfig):
        """Initialize scorer.

        Args:
            pwm: Position Weight Matrix
            config: Scoring configuration
        """
        self.pwm = pwm
        self.pwm_rc = pwm.reverse_complement() if config.use_reverse_complement else None
        self.config = config
        self.logger = logger

    @abstractmethod
    def score_sequence(self, sequence: str) -> float:
        """Score a single sequence.

        Args:
            sequence: DNA sequence string

        Returns:
            Score value

        Raises:
            InvalidSequenceError: If sequence contains invalid characters
        """
        pass

    def score_sequences(self, sequences: List[str]) -> List[float]:
        """Score multiple sequences.

        Args:
            sequences: List of DNA sequences

        Returns:
            List of scores
        """
        return [self.score_sequence(seq) for seq in sequences]

    def _validate_sequence(self, sequence: str) -> None:
        """Validate DNA sequence.

        Args:
            sequence: DNA sequence to validate

        Raises:
            InvalidSequenceError: If sequence contains invalid characters
        """
        valid_bases = set('ACGT')
        if 'N' in sequence:
            # Allow N but it will be handled specially
            return

        invalid = set(sequence.upper()) - valid_bases - {'N'}
        if invalid:
            raise InvalidSequenceError(
                f"Sequence contains invalid characters: {invalid}. "
                f"Valid characters are: A, C, G, T, N"
            )

    @classmethod
    def from_meme_file(
        cls,
        meme_path: Path,
        motif_name: str = "MOTIF",
        config: ScoringConfig = None
    ) -> 'MotifScorer':
        """Create scorer from MEME file.

        Args:
            meme_path: Path to MEME format file
            motif_name: Name of motif to extract
            config: Scoring configuration (uses default if None)

        Returns:
            MotifScorer instance
        """
        if config is None:
            config = ScoringConfig()

        pwm = PWM.from_meme_file(meme_path, motif_name)
        return cls(pwm, config)

    def __repr__(self) -> str:
        return f"{self.__class__.__name__}(motif='{self.pwm.name}', length={self.pwm.length})"
