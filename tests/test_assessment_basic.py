"""Basic tests for assessment module."""

import pytest
import tempfile
from pathlib import Path
from marstools import (
    PWM,
    MaxOccupancyScorer,
    ScoringConfig
)
from marstools.assessment import MotifAssessment, AssessmentResults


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
def test_chipseq_file():
    """Create a temporary ChIP-seq test file."""
    # Create a temporary file with ChIP-seq data
    with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.txt') as f:
        # Write test data: location, intensity, sequence
        f.write("chr1:100-150\t1.5\tACGTACGTACGT\n")
        f.write("chr1:200-250\t2.3\tTTAAGGCCTTAA\n")
        f.write("chr1:300-350\t0.8\tGGCCAAGGCCAA\n")
        f.write("chr1:400-450\t1.2\tACGTTGCAACGT\n")
        f.write("chr1:500-550\t3.1\tCCGGTTAACCGG\n")
        f.write("chr1:600-650\t0.5\tAAGGCCTTAAGG\n")
        return Path(f.name)


class TestAssessmentResults:
    """Tests for AssessmentResults dataclass."""

    def test_create_results(self):
        """Test creating assessment results."""
        results = AssessmentResults(
            motif_name="TestMotif",
            scoring_method="maxoccupancy",
            auc=0.85,
            mncp=0.72,
            spearman=0.68,
            pearson=0.71
        )
        assert results.motif_name == "TestMotif"
        assert results.auc == 0.85
        assert results.mncp == 0.72

    def test_to_dict(self):
        """Test converting results to dictionary."""
        results = AssessmentResults(
            motif_name="TestMotif",
            scoring_method="maxoccupancy",
            auc=0.85,
            mncp=0.72,
            spearman=0.68,
            pearson=0.71
        )
        result_dict = results.to_dict()
        assert isinstance(result_dict, dict)
        assert result_dict['auc'] == 0.85
        assert result_dict['motif_name'] == "TestMotif"

    def test_str_representation(self):
        """Test string representation of results."""
        results = AssessmentResults(
            motif_name="TestMotif",
            scoring_method="maxoccupancy",
            auc=0.85,
            mncp=0.72,
            spearman=0.68,
            pearson=0.71
        )
        str_repr = str(results)
        assert "TestMotif" in str_repr
        assert "0.85" in str_repr


class TestMotifAssessment:
    """Tests for MotifAssessment class."""

    def test_initialization(self, simple_pwm):
        """Test assessment initialization."""
        scorer = MaxOccupancyScorer(simple_pwm, ScoringConfig())
        assessment = MotifAssessment(scorer, motif_name="TestMotif")
        assert assessment.motif_name == "TestMotif"
        assert assessment.scorer == scorer

    def test_load_chipseq_file(self, simple_pwm, test_chipseq_file):
        """Test loading ChIP-seq file."""
        scorer = MaxOccupancyScorer(simple_pwm, ScoringConfig())
        assessment = MotifAssessment(scorer)

        sequences, observed_scores = assessment.load_chipseq_file(test_chipseq_file)

        assert len(sequences) == 6
        assert len(observed_scores) == 6
        assert all(isinstance(seq, str) for seq in sequences)
        assert all(isinstance(score, (int, float)) for score in observed_scores)

        # Cleanup
        test_chipseq_file.unlink()

    def test_assess_file(self, simple_pwm, test_chipseq_file):
        """Test running full assessment on a file."""
        scorer = MaxOccupancyScorer(simple_pwm, ScoringConfig())
        assessment = MotifAssessment(scorer, motif_name="TestMotif")

        results = assessment.assess_file(test_chipseq_file)

        assert isinstance(results, AssessmentResults)
        assert results.motif_name == "TestMotif"
        assert results.num_sequences == 6
        assert 0 <= results.auc <= 1
        assert isinstance(results.mncp, float)
        assert isinstance(results.spearman, float)
        assert isinstance(results.pearson, float)

        # Cleanup
        test_chipseq_file.unlink()

    def test_save_results(self, simple_pwm, test_chipseq_file):
        """Test saving assessment results to file."""
        scorer = MaxOccupancyScorer(simple_pwm, ScoringConfig())
        assessment = MotifAssessment(scorer, motif_name="TestMotif")

        results = assessment.assess_file(test_chipseq_file)

        # Save results
        with tempfile.TemporaryDirectory() as tmpdir:
            output_file = Path(tmpdir) / "results.txt"
            assessment.save_results([results], output_file, include_average=False)

            # Check file was created
            assert output_file.exists()

            # Read and verify content
            content = output_file.read_text()
            assert "TestMotif" in content
            assert "Cell_Lab" in content  # Header

        # Cleanup
        test_chipseq_file.unlink()


if __name__ == '__main__':
    pytest.main([__file__, '-v'])
