"""Common coordinates for recognition and reconstruction."""

import numpy as np


RESIDUAL_MARGIN = 64 * np.finfo(float).eps


def center_points(points, *, minimum_scale=0.0):
    """Return centered complex points, their original centroid and length unit."""
    xy = np.asarray(points, dtype=float)
    if xy.ndim != 2 or xy.shape[1] != 2 or len(xy) < 3:
        raise ValueError("provide at least three (x, y) points")
    if not np.isfinite(xy).all():
        raise ValueError("coordinates must be finite")

    # Remove the translation before scaling. Half-sums avoid overflow.
    midpoint = 0.5 * xy.min(axis=0) + 0.5 * xy.max(axis=0)
    xy = xy - midpoint
    scale = max(np.max(np.abs(xy)), minimum_scale)
    if scale == 0:
        scale = 1.0
    xy /= scale
    offset = xy.mean(axis=0)
    xy -= offset
    centered = xy[:, 0] + 1j * xy[:, 1]
    return centered, midpoint + scale * offset, scale


def normalize_measurements(centered, scale, epsilon):
    """Put centered points and the original error bound in the same units."""
    if not np.isfinite(epsilon) or epsilon <= 0:
        raise ValueError("epsilon must be finite and positive")
    # Avoid overflow when epsilon is much larger than the coordinate scale.
    if epsilon > scale:
        centered = centered * (scale / epsilon)
        scale = epsilon
    epsilon /= scale
    unit = max(np.max(np.abs(centered)), epsilon)
    return centered / unit, epsilon / unit


def preprocess_points(points, epsilon):
    """Scale centered points and epsilon by the larger of radius and epsilon."""
    centered, _, scale = center_points(points)
    return normalize_measurements(centered, scale, epsilon)
