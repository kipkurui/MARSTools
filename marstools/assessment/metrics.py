"""Assessment metrics for motif scoring evaluation.

This module provides functions to compute various metrics for assessing
the quality of motif predictions, including AUC, MNCP, Spearman, and Pearson
correlations.
"""

from typing import List, Tuple
import numpy as np
from scipy import stats
from sklearn import metrics

from ..logger import get_logger

logger = get_logger('assessment.metrics')


def compute_auc(
    predicted: List[float],
    cutoff: int,
    label: int = 1
) -> float:
    """Compute Area Under the ROC Curve.

    Args:
        predicted: List of predicted scores
        cutoff: Number of positive samples
        label: Label for positive class (1 for higher=better, 0 for lower=better)

    Returns:
        AUC score between 0 and 1

    Example:
        >>> scores = [0.9, 0.8, 0.3, 0.2]  # 2 positives, 2 negatives
        >>> auc = compute_auc(scores, cutoff=2, label=1)
        >>> print(f"AUC: {auc:.3f}")
        AUC: 1.000
    """
    # Create labels: cutoff 1's followed by cutoff 0's
    y_true = np.concatenate((np.ones(cutoff), np.zeros(cutoff)), axis=0)

    # Use only the first 2*cutoff predictions
    y_pred = np.array(predicted[:cutoff * 2])

    # Compute ROC curve and AUC
    fpr, tpr, _ = metrics.roc_curve(y_true, y_pred, pos_label=label)
    auc = metrics.auc(fpr, tpr)

    logger.debug(f"Computed AUC: {auc:.4f} (cutoff={cutoff}, label={label})")
    return float(auc)


def compute_mncp(
    predicted: List[float],
    cutoff: int,
    label: int = 1
) -> float:
    """Compute Mean Normalized Conditional Probability (MNCP).

    MNCP is a rank-based metric similar to AUC but plots true positives
    vs all positives, making it less affected by false positives.
    Based on Clarke et al. 2003.

    Implementation adapted from GimmeMotifs by Simon Van Heeringen.

    Args:
        predicted: List of predicted scores
        cutoff: Number of positive (foreground) samples
        label: Label for positive class (1 for higher=better, 0 for lower=better)

    Returns:
        MNCP score (typically between 1 and 2, where higher is better)

    Example:
        >>> scores = [0.9, 0.8, 0.7, 0.3, 0.2, 0.1]  # 3 pos, 3 neg
        >>> mncp = compute_mncp(scores, cutoff=3, label=1)
        >>> print(f"MNCP: {mncp:.3f}")
    """
    # Split into foreground (positive) and background (negative)
    if label == 1:
        fg_vals = predicted[:cutoff]
        bg_vals = predicted[cutoff:]
    else:
        fg_vals = predicted[cutoff:]
        bg_vals = predicted[:cutoff]

    fg_len = len(fg_vals)
    total_len = len(fg_vals) + len(bg_vals)

    # Convert to numpy arrays if needed
    fg_vals = np.array(fg_vals) if not isinstance(fg_vals, np.ndarray) else fg_vals
    bg_vals = np.array(bg_vals) if not isinstance(bg_vals, np.ndarray) else bg_vals

    # Rank the foreground data
    fg_rank = stats.rankdata(fg_vals)

    # Combine foreground and background data and get the ranks
    total_rank = stats.rankdata(np.hstack((fg_vals, bg_vals)))

    # Compute slopes for each foreground value
    slopes = []
    for i in range(len(fg_vals)):
        slope = ((fg_len - fg_rank[i] + 1) / fg_len) / ((total_len - total_rank[i] + 1) / total_len)
        slopes.append(slope)

    mncp = float(np.mean(slopes))

    logger.debug(f"Computed MNCP: {mncp:.4f} (cutoff={cutoff}, label={label})")
    return mncp


def compute_spearman(
    observed: List[float],
    predicted: List[float],
    cutoff: int,
    label: int = 1
) -> float:
    """Compute Spearman correlation coefficient.

    Measures the monotonic relationship between observed and predicted scores
    in the positive set of data (e.g., ChIP-seq peaks).

    Args:
        observed: List of observed scores (e.g., ChIP-seq intensities)
        predicted: List of predicted motif scores
        cutoff: Number of samples to use from the beginning
        label: Label for positive class (1 for higher=better, 0 for lower=better)

    Returns:
        Spearman correlation coefficient between -1 and 1

    Example:
        >>> observed = [10, 8, 6, 4, 2]
        >>> predicted = [0.9, 0.8, 0.7, 0.4, 0.3]
        >>> spearman = compute_spearman(observed, predicted, cutoff=5, label=1)
        >>> print(f"Spearman: {spearman:.3f}")
    """
    # Compute Spearman correlation on the first cutoff values
    spearman, _ = stats.spearmanr(observed[:cutoff], predicted[:cutoff])

    # If label is 0 (lower is better), flip the sign
    if label == 0:
        spearman *= -1

    logger.debug(f"Computed Spearman: {spearman:.4f} (cutoff={cutoff}, label={label})")
    return float(spearman)


def compute_pearson(
    observed: List[float],
    predicted: List[float],
    cutoff: int,
    label: int = 1
) -> float:
    """Compute Pearson correlation coefficient.

    Measures the linear relationship between observed and predicted scores
    in the positive set of data (e.g., ChIP-seq peaks).

    Args:
        observed: List of observed scores (e.g., ChIP-seq intensities)
        predicted: List of predicted motif scores
        cutoff: Number of samples to use from the beginning
        label: Label for positive class (1 for higher=better, 0 for lower=better)

    Returns:
        Pearson correlation coefficient between -1 and 1

    Example:
        >>> observed = [10, 8, 6, 4, 2]
        >>> predicted = [0.9, 0.8, 0.7, 0.4, 0.3]
        >>> pearson = compute_pearson(observed, predicted, cutoff=5, label=1)
        >>> print(f"Pearson: {pearson:.3f}")
    """
    # Convert to float and center the data
    observed_vals = [float(x) for x in observed[:cutoff]]
    predicted_vals = [float(x) for x in predicted[:cutoff]]

    # Center the values (subtract mean)
    obs_mean = np.mean(observed_vals)
    pred_mean = np.mean(predicted_vals)

    observed_centered = [x - obs_mean for x in observed_vals]
    predicted_centered = [x - pred_mean for x in predicted_vals]

    # Compute Pearson correlation
    pearson, _ = stats.pearsonr(observed_centered, predicted_centered)

    # If label is 0 (lower is better), flip the sign
    if label == 0:
        pearson *= -1

    logger.debug(f"Computed Pearson: {pearson:.4f} (cutoff={cutoff}, label={label})")
    return float(pearson)


def compute_all_metrics(
    observed: List[float],
    predicted: List[float],
    cutoff: int,
    label: int = 1
) -> Tuple[float, float, float, float]:
    """Compute all assessment metrics at once.

    Args:
        observed: List of observed scores (e.g., ChIP-seq intensities)
        predicted: List of predicted motif scores
        cutoff: Number of positive samples
        label: Label for positive class (1 for higher=better, 0 for lower=better)

    Returns:
        Tuple of (AUC, MNCP, Spearman, Pearson) scores

    Example:
        >>> observed = [10, 8, 6, 4, 2, 1]
        >>> predicted = [0.9, 0.8, 0.7, 0.4, 0.3, 0.2]
        >>> auc, mncp, spearman, pearson = compute_all_metrics(
        ...     observed, predicted, cutoff=3, label=1
        ... )
        >>> print(f"AUC: {auc:.3f}, MNCP: {mncp:.3f}")
    """
    auc = compute_auc(predicted, cutoff, label)
    mncp = compute_mncp(predicted, cutoff, label)
    spearman = compute_spearman(observed, predicted, cutoff, label)
    pearson = compute_pearson(observed, predicted, cutoff, label)

    return auc, mncp, spearman, pearson
