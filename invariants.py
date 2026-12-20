"""Polynomial invariants for regular polygons (section 2.3)."""


def power_sums(centered):
    """Yield (k, sum of z**k) for k = 2, ..., n-1 in increasing order.

    Pass the centered complex array from preprocess_points. Centering makes
    the first sum zero for every input. For exact data the remaining sums
    vanish together precisely for a regular polygon or coincident points.
    """
    powers = centered.copy()
    for k in range(2, len(centered)):
        powers *= centered
        yield k, powers.sum()
