"""Diagnostics for the fitted design matrix and Nilearn regularization."""

import logging
import warnings
from contextlib import contextmanager

import numpy as np

logger = logging.getLogger("trialix")
_NILEARN_SINGULAR_WARNING = "Matrix is singular at working precision, regularizing..."


@contextmanager
def capture_nilearn_regularization():
    """Record Nilearn's warning while preserving its normal stderr output."""
    messages = []
    with warnings.catch_warnings():
        original_showwarning = warnings.showwarning

        def showwarning(message, category, filename, lineno, file=None, line=None):
            if issubclass(category, UserWarning) and str(message) == _NILEARN_SINGULAR_WARNING:
                messages.append(str(message))
            original_showwarning(message, category, filename, lineno, file=file, line=line)

        warnings.showwarning = showwarning
        warnings.filterwarnings(
            'always', message=r'^Matrix is singular at working precision, regularizing\.\.\.$',
            category=UserWarning,
        )
        yield messages


def diagnose_design_matrix(design, threshold, regularization_stages):
    """Assess the fitted matrix, recording any earlier regularization warning."""
    matrix = np.asarray(design, dtype=float)
    rows, columns = matrix.shape
    reasons = []
    rank = None
    condition = None
    if not np.isfinite(matrix).all():
        reasons.append('non_finite_values')
    else:
        singular_values = np.linalg.svd(matrix, compute_uv=False)
        rank = int(np.linalg.matrix_rank(matrix))
        if rank < columns:
            reasons.append('rank_deficient')
        if rows >= columns and singular_values.size and singular_values[-1] > 0:
            with np.errstate(over='ignore'):
                value = float(singular_values[0] / singular_values[-1])
            if np.isfinite(value):
                condition = value
        if condition is None or condition >= threshold:
            reasons.append('condition_threshold_exceeded')
    if regularization_stages:
        reasons.append('nilearn_regularization')

    status = 'warning' if reasons else 'valid'
    result = {
        'Status': status,
        'Matrix': 'fitted_design_matrix',
        'Rows': rows,
        'Columns': columns,
        'Rank': rank,
        'ConditionNumber': condition,
        'ConditionNumberThreshold': threshold,
        'NilearnRegularizationStages': regularization_stages,
        'WarningReasons': reasons,
    }
    if reasons:
        logger.warning(
            "Design matrix diagnostic: %s (rank=%s/%s, condition=%s, threshold=%s, "
            "Nilearn regularization stages=%s).",
            ', '.join(reasons), rank, columns, condition, threshold, regularization_stages,
        )
    else:
        logger.info(
            "Design matrix diagnostic: valid (rank=%s/%s, condition=%.6g, threshold=%.6g).",
            rank, columns, condition, threshold,
        )
    return result
