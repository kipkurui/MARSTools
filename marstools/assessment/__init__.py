"""Assessment module for MARSTools.

This module provides tools for assessing motif quality using ChIP-seq data
and various scoring methods.
"""

from .metrics import (
    compute_auc,
    compute_mncp,
    compute_spearman,
    compute_pearson,
    compute_all_metrics
)

from .score_assessment import (
    AssessmentResults,
    MotifAssessment
)

__all__ = [
    # Metrics functions
    'compute_auc',
    'compute_mncp',
    'compute_spearman',
    'compute_pearson',
    'compute_all_metrics',
    # Assessment classes
    'AssessmentResults',
    'MotifAssessment',
]
