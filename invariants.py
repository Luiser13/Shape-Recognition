"""Centered power sums for regular polygons."""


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
