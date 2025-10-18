"""Log-odds based scoring methods."""

import math
from typing import List

from .base import MotifScorer
from ..core.pwm import PWM
from ..config import ScoringConfig


class MaxLogOddsScorer(MotifScorer):
    """Maximum log-odds scoring method.

    Computes the maximum log-odds score across all possible
    positions in the sequence, considering both strands.

    Log-odds score = log(P_motif / P_background)
    """

    def score_sequence(self, sequence: str) -> float:
        """Score sequence using maximum log-odds.

        Args:
            sequence: DNA sequence

        Returns:
            Maximum log-odds score
        """
        if 'N' in sequence:
            return float('-inf')

        self._validate_sequence(sequence)

        pwm_length = self.pwm.length
        logodd_scores: List[float] = []

        # Forward strand
        logodd_scores.extend(
            self._score_position(sequence, i, self.pwm)
            for i in range(len(sequence) - pwm_length + 1)
        )

        # Reverse complement strand (if enabled)
        if self.pwm_rc:
            logodd_scores.extend(
                self._score_position(sequence, i, self.pwm_rc)
                for i in range(len(sequence) - pwm_length + 1)
            )

        return max(logodd_scores) if logodd_scores else float('-inf')

    def _score_position(self, sequence: str, position: int, pwm: PWM) -> float:
        """Score a single position using log-odds.

        Args:
            sequence: DNA sequence
            position: Starting position
            pwm: PWM to use for scoring

        Returns:
            Log-odds score for this position
        """
        log_odds = 0.0
        pwm_length = pwm.length

        for j in range(pwm_length):
            seq_pos = position + j
            if seq_pos >= len(sequence):
                # Use background probability for positions beyond sequence
                prob = self.config.background_prob
            else:
                base = sequence[seq_pos]
                if base in pwm.matrix:
                    prob = pwm.matrix[base][j]
                else:
                    prob = self.config.background_prob

            # Calculate log-odds: log(p_motif / p_background)
            # Avoid log(0) by using a small epsilon
            epsilon = 1e-10
            prob = max(prob, epsilon)
            log_odds += math.log(prob / self.config.background_prob)

        return log_odds


class SumLogOddsScorer(MotifScorer):
    """Sum log-odds scoring method.

    Computes the sum of log-odds scores across all possible
    positions in the sequence, considering both strands.
    """

    def score_sequence(self, sequence: str) -> float:
        """Score sequence using sum of log-odds.

        Args:
            sequence: DNA sequence

        Returns:
            Sum of log-odds scores
        """
        if 'N' in sequence:
            return float('-inf')

        self._validate_sequence(sequence)

        pwm_length = self.pwm.length
        sum_log_odds = 0.0

        # Forward strand
        for i in range(len(sequence) - pwm_length + 1):
            sum_log_odds += self._score_position(sequence, i, self.pwm)

        # Reverse complement strand (if enabled)
        if self.pwm_rc:
            for i in range(len(sequence) - pwm_length + 1):
                sum_log_odds += self._score_position(sequence, i, self.pwm_rc)

        return sum_log_odds / 2 if self.pwm_rc else sum_log_odds

    def _score_position(self, sequence: str, position: int, pwm: PWM) -> float:
        """Score a single position using log-odds.

        Args:
            sequence: DNA sequence
            position: Starting position
            pwm: PWM to use for scoring

        Returns:
            Log-odds score for this position
        """
        log_odds = 0.0
        pwm_length = pwm.length

        for j in range(pwm_length):
            seq_pos = position + j
            if seq_pos >= len(sequence):
                prob = self.config.background_prob
            else:
                base = sequence[seq_pos]
                if base in pwm.matrix:
                    prob = pwm.matrix[base][j]
                else:
                    prob = self.config.background_prob

            # Calculate log-odds: log(p_motif / p_background)
            epsilon = 1e-10
            prob = max(prob, epsilon)
            log_odds += math.log(prob / self.config.background_prob)

        return log_odds
