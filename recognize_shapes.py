"""Recognize regular polygon vertices from bounded coordinate errors.

Run: python recognize_shapes.py EPSILON < points.json
The JSON input is [[x0, y0], [x1, y1], ...]. Requires NumPy and SciPy.
Output indices refer to the original input, starting at zero.
"""

import argparse
import json
import sys
from math import gcd

import numpy as np
from scipy.optimize import linprog

from preprocessing import RESIDUAL_MARGIN, preprocess_points


TOLERANCE = 1e-8


def fit_bounds(points, direction_count):
    """Bound the optimum maximum residual in the given cyclic order."""
    n = len(points)
    roots = np.exp(2j * np.pi * np.arange(n) / n)
    ones = np.ones(n)
    basis = np.column_stack((ones, 1j * ones, roots, 1j * roots))
    directions = np.exp(2j * np.pi * np.arange(direction_count)
                        / direction_count)
    projections = directions.conj()[:, None]
    coefficients = (projections[:, :, None] * basis).real.reshape(-1, 4)
    target = (projections * points).real.ravel()
    result = linprog(
        [0, 0, 0, 0, 1],
        A_ub=np.column_stack((-coefficients, -np.ones(target.size))),
        b_ub=-target,
        bounds=[(None, None)] * 4 + [(0, None)],
        method="highs",
    )
    if not result.success:
        return None

    upper = np.max(np.abs(points - basis @ result.x[:4]))

    # Turn LP dual weights into a lower bound for the Euclidean fit.
    weights = np.maximum(-result.ineqlin.marginals, 0)
    dual = weights.reshape(direction_count, n).T @ directions
    dual -= dual.mean() + roots * (np.vdot(roots, dual) / n)
    dual /= max(1.0, np.sum(np.abs(dual)))
    lower = np.vdot(dual, points).real
    return lower, upper


def step_components(order, step):
    """Return one cyclic index list per component for a requested step."""
    n = len(order)
    if n < 3 or not 1 <= step < n:
        raise ValueError("use at least three indices and a step in [1, n)")
    count = gcd(n, step)
    return [
        [order[(start + j * step) % n] for j in range(n // count)]
        for start in range(count)
    ]


def recognize(points, epsilon):
    """Return a status and, when compatible, a compact description."""
    centered, epsilon = preprocess_points(points, epsilon)
    # A scaled epsilon of one means the error bound covers the full radius.
    if epsilon >= 1:
        return {"status": "inconclusive"}

    n = len(centered)
    b = 2 * (n - 1) * epsilon / n
    m = np.min(np.abs(centered))
    if m * np.sin(np.pi / n) - b <= TOLERANCE:
        return {"status": "inconclusive"}

    angles = np.mod(np.angle(centered), 2 * np.pi)
    order = np.argsort(angles)
    sorted_angles = angles[order]
    gaps = np.diff(np.r_[sorted_angles, sorted_angles[0] + 2 * np.pi])
    if np.min(gaps) <= TOLERANCE:
        return {"status": "inconclusive"}

    for direction_count in (8, 16, 32, 64):
        bounds = fit_bounds(centered[order], direction_count)
        if bounds is None:
            break
        lower, upper = bounds
        if upper < epsilon - RESIDUAL_MARGIN:
            convex = [1, n - 1]
            stars = []
            degenerate = {}
            for step in range(2, n - 1):
                count = gcd(n, step)
                if count == 1:
                    stars.append(step)
                else:
                    degenerate[step] = count
            return {
                "status": "compatible",
                "cyclic_order": order.tolist(),
                "convex_steps": convex,
                "star_steps": stars,
                "degenerate_component_counts": degenerate,
            }
        if lower > epsilon + TOLERANCE:
            return {"status": "incompatible"}
    # The angle proof still supplies an order if a compatible polygon exists.
    return {"status": "inconclusive", "conditional_cyclic_order": order.tolist()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("epsilon", type=float)
    args = parser.parse_args()
    try:
        result = recognize(json.load(sys.stdin), args.epsilon)
    except (ValueError, TypeError, OverflowError) as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
