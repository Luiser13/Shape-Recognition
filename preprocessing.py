"""Common coordinates and error scale for both recognition methods."""

import numpy as np


RESIDUAL_MARGIN = 64 * np.finfo(float).eps


def preprocess_points(points, epsilon):
    """Return centered complex points in input order and the scaled error bound.

    Divide both by the larger of epsilon and the maximum distance to the
    centroid. The divisor stays positive even when all points coincide.
    """
    xy = np.asarray(points, dtype=float)
    if xy.ndim != 2 or xy.shape[1] != 2 or len(xy) < 3:
        raise ValueError("provide at least three (x, y) points")
    if not np.isfinite(xy).all() or not np.isfinite(epsilon) or epsilon <= 0:
        raise ValueError("coordinates must be finite and epsilon positive")

    # Remove the translation before scaling. Half-sums avoid overflow.
    midpoint = 0.5 * xy.min(axis=0) + 0.5 * xy.max(axis=0)
    xy = xy - midpoint
    scale = max(np.max(np.abs(xy)), epsilon)
    xy /= scale
    xy -= xy.mean(axis=0)
    centered = xy[:, 0] + 1j * xy[:, 1]
    epsilon /= scale
    unit = max(np.max(np.abs(centered)), epsilon)
    return centered / unit, epsilon / unit
