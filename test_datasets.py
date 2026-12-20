"""Verify the synthetic labels without calling a recognition method."""

import unittest
from collections import Counter

import numpy as np
from scipy.spatial.distance import pdist

from datasets import generate_cases


class DatasetTests(unittest.TestCase):
    def test_seed_replays_the_same_measurements_and_vertices(self):
        first = list(generate_cases(seed=7, repeats=1))
        replay = list(generate_cases(seed=7, repeats=1))
        self.assertEqual(len(first), 33)
        for a, b in zip(first, replay, strict=True):
            self.assertEqual(a.family, b.family)
            self.assertEqual(a.epsilon, b.epsilon)
            np.testing.assert_array_equal(a.points, b.points)
            np.testing.assert_array_equal(a.vertices, b.vertices)
        other = next(generate_cases(seed=8))
        self.assertFalse(np.array_equal(first[0].points, other.points))

    def test_empty_experiments_are_invalid(self):
        for repeats in (0, -1):
            with self.assertRaises(ValueError):
                next(generate_cases(repeats=repeats))

    def test_regular_vertices_and_strict_error_disks(self):
        for case in generate_cases():
            if case.family not in ("regular", "boundary"):
                continue
            self.assertTrue(case.valid)
            errors = np.linalg.norm(case.points - case.vertices, axis=1)
            self.assertLess(errors.max(), case.epsilon)
            if case.family == "boundary":
                np.testing.assert_allclose(errors / case.epsilon, 0.99, rtol=1e-12)
            centered = case.vertices - case.vertices.mean(axis=0)
            radius = case.epsilon / case.relative_epsilon
            np.testing.assert_allclose(np.linalg.norm(centered, axis=1), radius)
            # On one circle, a minimum gap of 2 pi/n forces all gaps equal.
            chord = 2 * radius * np.sin(np.pi / len(case.points))
            self.assertAlmostEqual(pdist(case.vertices).min(), chord)

    def test_negative_controls_have_independent_certificates(self):
        counts = Counter()
        for case in generate_cases():
            counts[case.family] += 1
            if case.family not in ("close_pair", "rectangle"):
                continue
            self.assertFalse(case.valid)
            if case.family == "close_pair":
                # Each distance can change by less than twice epsilon. The
                # shortest true chord is at least sin(pi/n) times the longest.
                distances = pdist(case.points)
                gap = 2 * case.epsilon
                ratio = np.sin(np.pi / len(case.points))
                lower = ratio * (distances.max() - gap)
                self.assertLess(distances.min() + gap, lower)
            else:
                # The coordinate standard deviations of a square are equal.
                # Minimizing (a-s)**2 + (b-s)**2 gives the squared RMS bound.
                centered = case.points - case.points.mean(axis=0)
                a, b = np.linalg.svd(centered, compute_uv=False) / 2
                self.assertGreater((a - b) / np.sqrt(2), case.epsilon)
        self.assertEqual(
            counts, {"regular": 256, "close_pair": 128, "rectangle": 16, "boundary": 128}
        )


if __name__ == "__main__":
    unittest.main()
