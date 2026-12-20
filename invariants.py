"""Centered power sums for regular polygons."""

import numpy as np

from preprocessing import RESIDUAL_MARGIN, preprocess_points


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


def recognize_invariants(points, epsilon):
    """Screen unordered points using their radii and centered power sums.

    Only 'incompatible' rules out a fit. A 'candidate' passes every check
    but still needs a geometric fit to confirm regularity.
    """
    return check_invariants(*preprocess_points(points, epsilon))


def check_invariants(centered, epsilon):
    """Check normalized measurements without repeating preprocessing."""
    if epsilon >= 1:
        return {"status": "inconclusive", "reason": "unresolved_radius"}

    n = len(centered)
    rounding = RESIDUAL_MARGIN * n
    # The spread of the radii cannot exceed the RMS vertex error.
    radius_gap = np.std(np.abs(centered)) - epsilon
    if radius_gap > rounding:
        return {"status": "incompatible", "reason": "radius_spread"}

    borderline = None
    for k, value, bound in bounded_power_sums(centered, epsilon):
        # A sum close to zero can still have n terms of magnitude one.
        margin = rounding * k * max(n, bound)
        gap = abs(value) - bound
        if gap > margin:
            return {"status": "incompatible", "degree": k}
        if gap >= -margin and borderline is None:
            borderline = k

    if radius_gap >= -rounding:
        return {"status": "inconclusive", "reason": "radius_spread"}
    if borderline is not None:
        return {"status": "inconclusive", "degree": borderline}
    return {"status": "candidate"}
