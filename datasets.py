"""Seeded measurements and independently labelled controls for regular polygons."""

from dataclasses import dataclass

import numpy as np

from geometry import roots_of_unity


DEFAULT_SEED = 2026
DEFAULT_REPEATS = 16
SIZES = (4, 5, 8, 12)


@dataclass
class Case:
    family: str
    points: np.ndarray
    epsilon: float
    relative_epsilon: float
    vertices: np.ndarray | None

    @property
    def valid(self):
        """Only positive cases carry a matching regular polygon in input order."""
        return self.vertices is not None


def _coordinates(z):
    return np.column_stack((z.real, z.imag))


def _measure(rng, vertices, epsilon, *, boundary):
    n = len(vertices)
    while True:
        # For uniform points in a disk, squared distance to its center is uniform.
        lengths = epsilon * (0.99 if boundary else np.sqrt(rng.random(n)))
        angles = rng.uniform(0, 2 * np.pi, n)
        points = vertices + _coordinates(lengths * np.exp(1j * angles))
        # Rounding at the boundary can put a point outside the open disk.
        if np.all(np.linalg.norm(points - vertices, axis=1) < epsilon):
            return points


def _sample(rng, family, n, relative_epsilon):
    if family == "rectangle":
        # The minimum RMS error for a square before rescaling is 1/sqrt(2).
        unit = np.array([2 + 1j, -2 + 1j, -2 - 1j, 2 - 1j]) / np.sqrt(5)
    else:
        unit = roots_of_unity(n)
        if family == "close_pair":
            # The chord between 0 and n//2 still has length at least 2 cos(pi/10).
            unit[1] = np.exp(1j * rng.uniform(0.02, 0.15))

    radius = 10 ** rng.uniform(-1, 1)
    rotation = np.exp(1j * rng.uniform(0, 2 * np.pi))
    center = complex(*rng.uniform(-4, 4, 2))
    points = _coordinates(radius * (center + rotation * rng.permutation(unit)))
    epsilon = radius * relative_epsilon
    vertices = None
    if family in ("regular", "boundary"):
        vertices = points
        points = _measure(rng, vertices, epsilon, boundary=family == "boundary")
    return Case(family, points, epsilon, relative_epsilon, vertices)


def generate_cases(seed=DEFAULT_SEED, repeats=DEFAULT_REPEATS):
    """Yield each family by size, then epsilon/radius, then repetition."""
    if repeats < 1:
        raise ValueError("repeats must be positive")
    rng = np.random.default_rng(seed)
    for family, sizes, ratios in (
        ("regular", SIZES, (0.01, 0.10, 0.25, 0.50)),
        ("close_pair", SIZES, (0.01, 0.10)),
        ("rectangle", (4,), (0.68 / np.sqrt(5),)),
        ("boundary", SIZES, (0.25, 0.50)),
    ):
        for n in sizes:
            for ratio in ratios:
                for _ in range(repeats):
                    yield _sample(rng, family, n, ratio)
