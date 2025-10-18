"""Tests for scoring modules."""

import pytest
from marstools import (
    PWM,
    MaxOccupancyScorer,
    SumOccupancyScorer,
    MaxLogOddsScorer,
    SumLogOddsScorer,
    EnergyScorer,
    ScoringConfig
)


@pytest.fixture
def simple_pwm():
    """Create a simple test PWM."""
    return PWM(
        matrix={
            "A": [0.9, 0.1, 0.1, 0.1],
            "C": [0.05, 0.8, 0.05, 0.05],
            "G": [0.025, 0.05, 0.8, 0.05],
            "T": [0.025, 0.05, 0.05, 0.8]
        },
        name="TestMotif"
    )


@pytest.fixture
def config():
    """Create a test configuration."""
    return ScoringConfig(
        background_prob=0.25,
        use_reverse_complement=False
    )


class TestMaxOccupancyScorer:
    """Tests for MaxOccupancyScorer."""

    def test_initialization(self, simple_pwm, config):
        """Test scorer initialization."""
        scorer = MaxOccupancyScorer(simple_pwm, config)
        assert scorer.pwm == simple_pwm
        assert scorer.config == config

    def test_score_perfect_match(self, simple_pwm, config):
        """Test scoring a perfect match sequence."""
        scorer = MaxOccupancyScorer(simple_pwm, config)
        score = scorer.score_sequence("ACGT")
        assert score > 0.4  # Should be high for perfect match

    def test_score_with_n(self, simple_pwm, config):
        """Test scoring sequence with N returns 0."""
        scorer = MaxOccupancyScorer(simple_pwm, config)
        score = scorer.score_sequence("ACNT")
        assert score == 0.0

    def test_score_sequences(self, simple_pwm, config):
        """Test scoring multiple sequences."""
        scorer = MaxOccupancyScorer(simple_pwm, config)
        sequences = ["ACGT", "TTAA", "GGCC"]
        scores = scorer.score_sequences(sequences)
        assert len(scores) == 3
        assert all(isinstance(s, float) for s in scores)


class TestSumOccupancyScorer:
    """Tests for SumOccupancyScorer."""

    def test_initialization(self, simple_pwm, config):
        """Test scorer initialization."""
        scorer = SumOccupancyScorer(simple_pwm, config)
        assert scorer.pwm == simple_pwm

    def test_score_sequence(self, simple_pwm, config):
        """Test scoring returns a float."""
        scorer = SumOccupancyScorer(simple_pwm, config)
        score = scorer.score_sequence("ACGTACGT")
        assert isinstance(score, float)
        assert score > 0


class TestMaxLogOddsScorer:
    """Tests for MaxLogOddsScorer."""

    def test_initialization(self, simple_pwm, config):
        """Test scorer initialization."""
        scorer = MaxLogOddsScorer(simple_pwm, config)
        assert scorer.pwm == simple_pwm

    def test_score_perfect_match(self, simple_pwm, config):
        """Test scoring a perfect match sequence."""
        scorer = MaxLogOddsScorer(simple_pwm, config)
        score = scorer.score_sequence("ACGT")
        assert isinstance(score, float)
        # Perfect match should have positive log-odds
        assert score > 0

    def test_score_with_n(self, simple_pwm, config):
        """Test scoring sequence with N."""
        scorer = MaxLogOddsScorer(simple_pwm, config)
        score = scorer.score_sequence("ACNT")
        # Should return negative infinity for N
        assert score == float('-inf')


class TestSumLogOddsScorer:
    """Tests for SumLogOddsScorer."""

    def test_initialization(self, simple_pwm, config):
        """Test scorer initialization."""
        scorer = SumLogOddsScorer(simple_pwm, config)
        assert scorer.pwm == simple_pwm

    def test_score_sequence(self, simple_pwm, config):
        """Test scoring returns a float."""
        scorer = SumLogOddsScorer(simple_pwm, config)
        score = scorer.score_sequence("ACGTACGT")
        assert isinstance(score, float)


class TestEnergyScorer:
    """Tests for EnergyScorer."""

    def test_initialization(self, simple_pwm, config):
        """Test scorer initialization."""
        scorer = EnergyScorer(simple_pwm, config)
        assert scorer.pwm == simple_pwm

    def test_score_sequence(self, simple_pwm, config):
        """Test scoring returns a float between 0 and 1."""
        scorer = EnergyScorer(simple_pwm, config)
        score = scorer.score_sequence("ACGT")
        assert isinstance(score, float)
        assert 0 <= score <= 1  # Energy scores are probabilities

    def test_score_with_n(self, simple_pwm, config):
        """Test scoring sequence with N returns 1.0 (worst)."""
        scorer = EnergyScorer(simple_pwm, config)
        score = scorer.score_sequence("ACNT")
        assert score == 1.0  # Maximum energy (worst score)


class TestReverseComplement:
    """Tests for reverse complement scoring."""

    def test_reverse_complement_enabled(self, simple_pwm):
        """Test that reverse complement is considered when enabled."""
        config = ScoringConfig(use_reverse_complement=True)
        scorer = MaxOccupancyScorer(simple_pwm, config)
        assert scorer.pwm_rc is not None

    def test_reverse_complement_disabled(self, simple_pwm):
        """Test that reverse complement is not used when disabled."""
        config = ScoringConfig(use_reverse_complement=False)
        scorer = MaxOccupancyScorer(simple_pwm, config)
        assert scorer.pwm_rc is None


if __name__ == '__main__':
    pytest.main([__file__, '-v'])
