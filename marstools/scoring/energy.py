"""Energy-based scoring method."""

import math
from typing import List

from .base import MotifScorer
from ..core.pwm import PWM
from ..config import ScoringConfig


class EnergyScorer(MotifScorer):
    """Energy-based scoring method.

    Implements the BEEML energy scoring approach as described by
    Zhao and Stormo:

    P(Si) = 1 / (1 + e^Ei)

    where Ei = sum of energy contributions from PWM probabilities
    at each position in the binding site.

    This method returns the minimum energy score across all positions,
    where lower scores indicate better binding affinity.
    """

    def score_sequence(self, sequence: str) -> float:
        """Score sequence using energy-based method.

        Args:
            sequence: DNA sequence

        Returns:
            Minimum energy score (lower is better)
        """
        if 'N' in sequence:
            return 1.0  # Maximum energy (worst score)

        self._validate_sequence(sequence)

        pwm_length = self.pwm.length
        energy_scores: List[float] = []

        # Forward strand
        energy_scores.extend(
            self._score_position(sequence, i, self.pwm)
            for i in range(len(sequence) - pwm_length + 1)
        )

        # Reverse complement strand (if enabled)
        if self.pwm_rc:
            energy_scores.extend(
                self._score_position(sequence, i, self.pwm_rc)
                for i in range(len(sequence) - pwm_length + 1)
            )

        return min(energy_scores) if energy_scores else 1.0

    def _score_position(self, sequence: str, position: int, pwm: PWM) -> float:
        """Calculate energy score for a single position.

        Args:
            sequence: DNA sequence
            position: Starting position
            pwm: PWM to use for scoring

        Returns:
            Energy score for this position (transformed probability)
        """
        energy = 0.0
        pwm_length = pwm.length

        # Sum energy contributions from each base
        for j in range(pwm_length):
            seq_pos = position + j
            if seq_pos >= len(sequence):
                # Use background probability for positions beyond sequence
                energy += self.config.background_prob
            else:
                base = sequence[seq_pos]
                if base in pwm.matrix:
                    energy += pwm.matrix[base][j]
                else:
                    energy += self.config.background_prob

        # Transform energy to probability: P = 1 / (1 + e^E)
        try:
            score = 1.0 / (1.0 + math.exp(energy))
        except OverflowError:
            # Handle extreme values
            score = 1.0 if energy > 0 else 0.0

        return score
