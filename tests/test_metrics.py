"""Tests for assessment metrics."""

import pytest
import numpy as np
from marstools.assessment.metrics import (
    compute_auc,
    compute_mncp,
    compute_spearman,
    compute_pearson,
    compute_all_metrics
)


class TestComputeAUC:
    """Tests for AUC computation."""

    def test_perfect_separation(self):
        """Test AUC with perfect separation."""
        # Perfect scores: all positives higher than negatives
        predicted = [0.9, 0.8, 0.7, 0.3, 0.2, 0.1]
        auc = compute_auc(predicted, cutoff=3, label=1)
        assert auc == 1.0

    def test_random_scores(self):
        """Test AUC with random-like scores."""
        predicted = [0.5, 0.4, 0.6, 0.5, 0.4, 0.6]
        auc = compute_auc(predicted, cutoff=3, label=1)
        assert 0 <= auc <= 1

    def test_inverted_label(self):
        """Test AUC with inverted label (lower is better)."""
        predicted = [0.1, 0.2, 0.3, 0.7, 0.8, 0.9]
        auc = compute_auc(predicted, cutoff=3, label=0)
        assert auc == 1.0


class TestComputeMNCP:
    """Tests for MNCP computation."""

    def test_perfect_separation(self):
        """Test MNCP with perfect separation."""
        predicted = [0.9, 0.8, 0.7, 0.3, 0.2, 0.1]
        mncp = compute_mncp(predicted, cutoff=3, label=1)
        assert mncp > 1.0  # Should be greater than 1 for good separation

    def test_returns_float(self):
        """Test MNCP returns a float."""
        predicted = [0.5, 0.4, 0.6, 0.5, 0.4, 0.6]
        mncp = compute_mncp(predicted, cutoff=3, label=1)
        assert isinstance(mncp, float)


class TestComputeSpearman:
    """Tests for Spearman correlation."""

    def test_perfect_correlation(self):
        """Test Spearman with perfect positive correlation."""
        observed = [10, 8, 6, 4, 2]
        predicted = [0.9, 0.8, 0.7, 0.4, 0.3]
        spearman = compute_spearman(observed, predicted, cutoff=5, label=1)
        assert spearman > 0.99  # Should be very close to 1

    def test_negative_correlation(self):
        """Test Spearman with negative correlation."""
        observed = [10, 8, 6, 4, 2]
        predicted = [0.3, 0.4, 0.7, 0.8, 0.9]
        spearman = compute_spearman(observed, predicted, cutoff=5, label=1)
        assert spearman < 0  # Should be negative

    def test_inverted_label(self):
        """Test Spearman with inverted label."""
        observed = [10, 8, 6, 4, 2]
        predicted = [0.3, 0.4, 0.7, 0.8, 0.9]
        spearman = compute_spearman(observed, predicted, cutoff=5, label=0)
        # With label=0, the sign is flipped
        assert spearman > 0


class TestComputePearson:
    """Tests for Pearson correlation."""

    def test_perfect_correlation(self):
        """Test Pearson with perfect correlation."""
        observed = [10, 8, 6, 4, 2]
        predicted = [0.9, 0.8, 0.7, 0.4, 0.3]
        pearson = compute_pearson(observed, predicted, cutoff=5, label=1)
        assert pearson > 0.99  # Should be very close to 1

    def test_returns_float(self):
        """Test Pearson returns a float."""
        observed = [10, 8, 6, 4, 2]
        predicted = [0.5, 0.4, 0.6, 0.5, 0.4]
        pearson = compute_pearson(observed, predicted, cutoff=5, label=1)
        assert isinstance(pearson, float)
        assert -1 <= pearson <= 1


class TestComputeAllMetrics:
    """Tests for computing all metrics at once."""

    def test_returns_tuple(self):
        """Test that all metrics are returned as a tuple."""
        observed = [10, 8, 6, 4, 2, 1]
        predicted = [0.9, 0.8, 0.7, 0.4, 0.3, 0.2]
        result = compute_all_metrics(observed, predicted, cutoff=3, label=1)

        assert isinstance(result, tuple)
        assert len(result) == 4

        auc, mncp, spearman, pearson = result
        assert all(isinstance(x, float) for x in result)

    def test_perfect_scores(self):
        """Test all metrics with perfect separation and correlation."""
        observed = [10, 8, 6, 4, 2, 1]
        predicted = [0.9, 0.8, 0.7, 0.3, 0.2, 0.1]
        auc, mncp, spearman, pearson = compute_all_metrics(
            observed, predicted, cutoff=3, label=1
        )

        assert auc == 1.0
        assert mncp > 1.0
        assert spearman > 0.9
        assert pearson > 0.9


if __name__ == '__main__':
    pytest.main([__file__, '-v'])
