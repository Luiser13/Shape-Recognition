"""Cyclic order and least-squares fitting for regular polygons."""

import numpy as np
from scipy.optimize import linear_sum_assignment

from preprocessing import RESIDUAL_MARGIN, center_points


class ReconstructionError(ValueError):
    """The input is valid but has no representable least-squares polygon."""


def roots_of_unity(n):
    """Return the n roots in counterclockwise order, starting at one."""
    return np.exp(2j * np.pi * np.arange(n) / n)


def angular_order(centered):
    """Return input indices by angle and the smallest gap, including wraparound."""
    angles = np.mod(np.angle(centered), 2 * np.pi)
    order = np.argsort(angles)
    sorted_angles = angles[order]
    gaps = np.diff(np.r_[sorted_angles, sorted_angles[0] + 2 * np.pi])
    return order, np.min(gaps)


def root_coefficient(points, roots):
    """Return the coefficient of the orthogonal projection onto the roots."""
    return np.vdot(roots, points) / len(roots)


def _search_assignments(centered, roots, tolerance):
    """Find an order that maximizes the magnitude of the fitted coefficient."""
    products = roots.conj()[:, None] * centered

    def support(direction):
        # Each row represents a root, each column a measured point.
        weights = (direction.conjugate() * products).real
        _, order = linear_sum_assignment(weights, maximize=True)
        return root_coefficient(centered[order], roots), order

    # Cyclic shifts rotate the hull, so one sector covers all possible radii.
    best, order = support(1.0)
    chords = [(best, best * roots[1])]
    while chords:
        left, right = chords.pop()
        chord = right - left
        if chord == 0:
            continue
        normal = -1j * chord / abs(chord)
        point, permutation = support(normal)
        if abs(point) > abs(best):
            best, order = point, permutation
        # Split only if some coefficient lies beyond this chord.
        if ((point - left) * normal.conjugate()).real > tolerance:
            chords.extend([(left, point), (point, right)])
    return order


def _fit_order(centered, roots, order):
    """Fit one order and measure residuals before restoring the translation."""
    coefficient = root_coefficient(centered[order], roots)
    fitted = np.empty_like(centered)
    fitted[order] = coefficient * roots
    errors = np.abs(centered - fitted)
    return fitted, abs(coefficient), np.hypot.reduce(errors), errors.max()


def reconstruct(points):
    """Fit a regular polygon to unordered points by minimizing squared distances.

    Return vertices in input order and distances in the original units.
    The least-squares fit alone cannot rule out a given per-vertex error.
    """
    return reconstruct_centered(*center_points(points))


def reconstruct_centered(centered, center, scale, *, order=None):
    """Fit centered points, optionally reusing their angular order."""
    if not np.any(centered):
        raise ReconstructionError(
            "coincident points have no best polygon of positive radius"
        )

    n = len(centered)
    roots = roots_of_unity(n)
    if order is None:
        order, _ = angular_order(centered)
    fitted, radius, error, worst = _fit_order(centered, roots, order)

    # Below this limit any better fit must have the same cyclic order.
    limit = np.min(np.abs(centered)) * np.sin(np.pi / n)
    tolerance = RESIDUAL_MARGIN * n
    if error + tolerance >= limit:
        order = _search_assignments(centered, roots, tolerance)
        fitted, radius, error, worst = _fit_order(centered, roots, order)

    try:
        with np.errstate(over="raise", invalid="raise"):
            radius, error, worst = scale * np.array([radius, error, worst])
            vertices = center + scale * np.column_stack((fitted.real, fitted.imag))
    except FloatingPointError as exc:
        raise ReconstructionError("the fit exceeds the floating-point range") from exc
    if radius == 0:
        raise ReconstructionError("the fitted radius is too small to represent")
    return {
        "center": center.tolist(),
        "radius": float(radius),
        "vertices": vertices.tolist(),
        "cyclic_order": order.tolist(),
        "l2_error": float(error),
        "max_error": float(worst),
    }
