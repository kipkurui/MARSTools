"""Occupancy-based scoring methods."""

from typing import List

from .base import MotifScorer
from ..core.pwm import PWM
from ..config import ScoringConfig


class MaxOccupancyScorer(MotifScorer):
    """Maximum occupancy scoring method.

    Computes the maximum occupancy score across all possible
    positions in the sequence, considering both strands.
    """

    def score_sequence(self, sequence: str) -> float:
        """Score sequence using maximum occupancy.

        Args:
            sequence: DNA sequence

        Returns:
            Maximum occupancy score
        """
        if 'N' in sequence:
            return 0.0

        self._validate_sequence(sequence)

        pwm_length = self.pwm.length
        occupancy_scores: List[float] = []

        # Forward strand
        occupancy_scores.extend(
            self._score_position(sequence, i, self.pwm)
            for i in range(len(sequence) - pwm_length + 1)
        )

        # Reverse complement strand (if enabled)
        if self.pwm_rc:
            occupancy_scores.extend(
                self._score_position(sequence, i, self.pwm_rc)
                for i in range(len(sequence) - pwm_length + 1)
            )

        return max(occupancy_scores) if occupancy_scores else 0.0

    def _score_position(self, sequence: str, position: int, pwm: PWM) -> float:
        """Score a single position in the sequence.

        Args:
            sequence: DNA sequence
            position: Starting position
            pwm: PWM to use for scoring

        Returns:
            Occupancy score for this position
        """
        occupancy = 1.0
        pwm_length = pwm.length

        for j in range(pwm_length):
            seq_pos = position + j
            if seq_pos >= len(sequence):
                occupancy *= self.config.background_prob
            else:
                base = sequence[seq_pos]
                if base in pwm.matrix:
                    occupancy *= pwm.matrix[base][j]
                else:
                    occupancy *= self.config.background_prob

        return occupancy


class SumOccupancyScorer(MotifScorer):
    """Sum occupancy scoring method.

    Computes the sum of occupancy scores across all possible
    positions in the sequence, considering both strands.
    """

    def score_sequence(self, sequence: str) -> float:
        """Score sequence using sum occupancy.

        Args:
            sequence: DNA sequence

        Returns:
            Sum of occupancy scores
        """
        if 'N' in sequence:
            return 0.0

        self._validate_sequence(sequence)

        pwm_length = self.pwm.length
        sum_occupancy = 0.0

        # Forward strand
        for i in range(len(sequence) - pwm_length + 1):
            sum_occupancy += self._score_position(sequence, i, self.pwm)

        # Reverse complement strand (if enabled)
        if self.pwm_rc:
            for i in range(len(sequence) - pwm_length + 1):
                sum_occupancy += self._score_position(sequence, i, self.pwm_rc)

        return sum_occupancy / 2 if self.pwm_rc else sum_occupancy

    def _score_position(self, sequence: str, position: int, pwm: PWM) -> float:
        """Score a single position in the sequence.

        Args:
            sequence: DNA sequence
            position: Starting position
            pwm: PWM to use for scoring

        Returns:
            Occupancy score for this position
        """
        occupancy = 1.0
        pwm_length = pwm.length

        for j in range(pwm_length):
            seq_pos = position + j
            if seq_pos >= len(sequence):
                occupancy *= self.config.background_prob
            else:
                base = sequence[seq_pos]
                if base in pwm.matrix:
                    occupancy *= pwm.matrix[base][j]
                else:
                    occupancy *= self.config.background_prob

        return occupancy
