"""Tests for PWM class."""

import pytest
from pathlib import Path
from marstools import PWM
from marstools.exceptions import MotifNotFoundError


@pytest.fixture
def simple_matrix():
    """Create a simple test matrix."""
    return {
        "A": [1.0, 0.0, 0.0, 0.0],
        "C": [0.0, 1.0, 0.0, 0.0],
        "G": [0.0, 0.0, 1.0, 0.0],
        "T": [0.0, 0.0, 0.0, 1.0]
    }


class TestPWMCreation:
    """Tests for PWM creation and initialization."""

    def test_create_pwm(self, simple_matrix):
        """Test PWM creation with valid matrix."""
        pwm = PWM(simple_matrix, name="TestMotif")
        assert pwm.name == "TestMotif"
        assert pwm.length == 4
        assert pwm.matrix == simple_matrix

    def test_pwm_length(self):
        """Test PWM length calculation."""
        matrix = {
            "A": [0.25, 0.75],
            "C": [0.25, 0.0],
            "G": [0.25, 0.0],
            "T": [0.25, 0.25]
        }
        pwm = PWM(matrix)
        assert pwm.length == 2

    def test_invalid_matrix(self):
        """Test that invalid matrix raises error."""
        invalid_matrix = {
            "A": [0.25, 0.75],
            "C": [0.25],  # Different length
            "G": [0.25, 0.0],
            "T": [0.25, 0.25]
        }
        with pytest.raises(ValueError):
            PWM(invalid_matrix)


class TestPWMReverseComplement:
    """Tests for reverse complement generation."""

    def test_reverse_complement(self):
        """Test reverse complement generation."""
        matrix = {
            "A": [1.0, 0.0, 0.0, 0.0],
            "C": [0.0, 1.0, 0.0, 0.0],
            "G": [0.0, 0.0, 1.0, 0.0],
            "T": [0.0, 0.0, 0.0, 1.0]
        }
        pwm = PWM(matrix, name="Forward")
        rc_pwm = pwm.reverse_complement()

        # Check name
        assert rc_pwm.name == "Forward_RC"

        # Check that A's are now T's reversed
        assert rc_pwm.matrix["T"] == [1.0, 0.0, 0.0, 0.0]
        assert rc_pwm.matrix["A"] == [0.0, 0.0, 0.0, 1.0]

        # Check that C's are now G's reversed
        assert rc_pwm.matrix["G"] == [0.0, 1.0, 0.0, 0.0]
        assert rc_pwm.matrix["C"] == [0.0, 0.0, 0.0, 1.0]

    def test_reverse_complement_length(self):
        """Test that reverse complement has same length."""
        matrix = {
            "A": [0.25, 0.75, 0.5],
            "C": [0.25, 0.0, 0.3],
            "G": [0.25, 0.0, 0.1],
            "T": [0.25, 0.25, 0.1]
        }
        pwm = PWM(matrix)
        rc_pwm = pwm.reverse_complement()
        assert rc_pwm.length == pwm.length


class TestPWMConsensius:
    """Tests for consensus sequence generation."""

    def test_consensus_sequence(self, simple_matrix):
        """Test consensus sequence generation."""
        pwm = PWM(simple_matrix)
        consensus = pwm.consensus_sequence()
        assert consensus == "ACGT"

    def test_consensus_with_ties(self):
        """Test consensus with tied probabilities."""
        matrix = {
            "A": [0.5, 0.25],
            "C": [0.5, 0.25],
            "G": [0.0, 0.25],
            "T": [0.0, 0.25]
        }
        pwm = PWM(matrix)
        consensus = pwm.consensus_sequence()
        # First position should be A or C (both have 0.5)
        assert consensus[0] in ['A', 'C']


class TestPWMFromMEME:
    """Tests for loading from MEME file."""

    def test_from_meme_not_found(self, tmp_path):
        """Test that non-existent motif raises error."""
        # Create a simple MEME file
        meme_file = tmp_path / "test.meme"
        meme_file.write_text("""MEME version 4

ALPHABET= ACGT

MOTIF TestMotif
letter-probability matrix: alength= 4 w= 4
0.25  0.25  0.25  0.25
0.75  0.05  0.15  0.05
0.05  0.05  0.85  0.05
0.05  0.05  0.05  0.85
""")

        # Try to load non-existent motif
        with pytest.raises(MotifNotFoundError):
            PWM.from_meme_file(meme_file, "NonExistent")


if __name__ == '__main__':
    pytest.main([__file__, '-v'])
