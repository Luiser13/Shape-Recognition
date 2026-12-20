"""Recognize regular polygon vertices from bounded coordinate errors.

Run: python recognize_shapes.py EPSILON --method combined < points.json
The JSON input is [[x0, y0], [x1, y1], ...]. Requires NumPy and SciPy.
Output indices refer to the original input, starting at zero.
"""

import argparse
import json
import sys
from math import gcd

import numpy as np
from scipy.optimize import linprog

from geometry import (
    ReconstructionError,
    angular_order,
    reconstruct_centered,
    root_coefficient,
    roots_of_unity,
)
from invariants import check_invariants, recognize_invariants
from preprocessing import (
    RESIDUAL_MARGIN,
    center_points,
    normalize_measurements,
    preprocess_points,
)


TOLERANCE = 1e-8


def fit_bounds(points, direction_count):
    """Bound the optimum maximum residual in the given cyclic order."""
    n = len(points)
    roots = roots_of_unity(n)
    ones = np.ones(n)
    basis = np.column_stack((ones, 1j * ones, roots, 1j * roots))
    directions = roots_of_unity(direction_count)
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
    dual -= dual.mean() + roots * root_coefficient(dual, roots)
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


def _check_order(ordered, epsilon):
    """Test one proposed assignment against the per-vertex error limit."""
    for direction_count in (8, 16, 32, 64):
        bounds = fit_bounds(ordered, direction_count)
        if bounds is None:
            break
        lower, upper = bounds
        if upper < epsilon - RESIDUAL_MARGIN:
            return "compatible"
        if lower > epsilon + TOLERANCE:
            return "incompatible"
    return "inconclusive"


def recognize(points, epsilon):
    """Run the geometric test and describe the admissible vertex orders."""
    return _check_geometry(*preprocess_points(points, epsilon))


def _check_geometry(centered, epsilon, ordering=None):
    # A scaled epsilon of one means the error bound covers the full radius.
    if epsilon >= 1:
        return {"status": "inconclusive"}

    n = len(centered)
    b = 2 * (n - 1) * epsilon / n
    m = np.min(np.abs(centered))
    if m * np.sin(np.pi / n) - b <= TOLERANCE:
        return {"status": "inconclusive"}

    order, min_gap = angular_order(centered) if ordering is None else ordering
    if min_gap <= TOLERANCE:
        return {"status": "inconclusive"}

    status = _check_order(centered[order], epsilon)
    if status == "incompatible":
        return {"status": status}
    if status == "inconclusive":
        # The angle proof still supplies an order if a compatible polygon exists.
        return {"status": status, "conditional_cyclic_order": order.tolist()}

    stars = []
    degenerate = {}
    for step in range(2, n - 1):
        count = gcd(n, step)
        if count == 1:
            stars.append(step)
        else:
            degenerate[step] = count
    return {
        "status": status,
        "cyclic_order": order.tolist(),
        "convex_steps": [1, n - 1],
        "star_steps": stars,
        "degenerate_component_counts": degenerate,
    }


def _decision(geometric, invariants, fit_within_bound):
    """Combine necessary conditions and witnesses without voting."""
    rejected = geometric == "incompatible" or invariants == "incompatible"
    if rejected and (geometric == "compatible" or fit_within_bound):
        return "inconclusive", "conflicting_evidence"
    if geometric != "inconclusive":
        return geometric, "geometric"
    if rejected:
        return "incompatible", "invariants"
    if fit_within_bound:
        return "compatible", "least_squares"
    return "inconclusive", "no_decisive_test"


def recognize_combined(points, epsilon):
    """Return a decision, the two checks and the best fit in original units."""
    centered, center, scale = center_points(points)
    normalized, scaled_epsilon = normalize_measurements(centered, scale, epsilon)
    ordering = angular_order(centered)
    geometric = _check_geometry(normalized, scaled_epsilon, ordering)
    invariants = check_invariants(normalized, scaled_epsilon)
    result = {"geometric": geometric, "invariants": invariants}

    try:
        fit = reconstruct_centered(centered, center, scale, order=ordering[0])
    except ReconstructionError as exc:
        fit = None
        result["reconstruction_error"] = str(exc)

    # A fit within every error disk is a witness. A miss cannot rule one out.
    margin = RESIDUAL_MARGIN * len(centered) * scale
    witness = fit is not None and fit["max_error"] < epsilon - margin
    status, reason = _decision(geometric["status"], invariants["status"], witness)

    # If geometry could not establish the order, try the reconstructed one.
    # Success proves existence, but failure says nothing about other orders.
    if (
        reason == "no_decisive_test"
        and fit is not None
        and "conditional_cyclic_order" not in geometric
    ):
        ordered = normalized[fit["cyclic_order"]]
        if _check_order(ordered, scaled_epsilon) == "compatible":
            status, reason = "compatible", "reconstructed_order"
    return {"status": status, "reason": reason, **result, "reconstruction": fit}


def main():
    methods = {
        "geometric": recognize,
        "invariants": recognize_invariants,
        "combined": recognize_combined,
    }
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("epsilon", type=float)
    parser.add_argument(
        "--method", choices=methods, default="geometric",
        help="recognition method (default: geometric)",
    )
    args = parser.parse_args()
    try:
        result = methods[args.method](json.load(sys.stdin), args.epsilon)
    except (ValueError, TypeError, OverflowError) as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
