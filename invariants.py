"""Centered power sums for regular polygons."""

import numpy as np


def power_sums(centered):
    """Yield (k, sum(centered**k)) for 2 <= k < n.

    Pass the complex array from preprocess_points. In exact arithmetic,
    these sums all vanish if and only if the points form a regular polygon
    or all coincide.
    """
    powers = centered.copy()
    for k in range(2, len(centered)):
        powers *= centered
        yield k, powers.sum()


def bounded_power_sums(centered, epsilon):
    """Yield (degree, power sum, measurement error bound) for each degree.

    Pass both outputs of preprocess_points. For a regular polygon the
    magnitude of each sum is at most its bound in exact arithmetic.
    """
    radii = np.abs(centered)
    mean_radius = radii.mean()
    error_limit = np.sqrt(len(centered)) * epsilon
    factors = np.ones_like(radii)
    for k, value in power_sums(centered):
        # Build the geometric sums without dividing by radii - mean_radius.
        factors *= radii
        factors += mean_radius ** (k - 1)
        # Squaring tiny factors directly can round the whole norm to zero.
        yield k, value, error_limit * np.hypot.reduce(factors)
