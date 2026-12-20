"""Check decisions and vertex orders against known polygons and controls."""

import unittest
from itertools import permutations

import numpy as np

from datasets import generate_cases
from recognize_shapes import recognize, recognize_combined, step_components


def statuses(result):
    return (
        result["geometric"]["status"],
        result["invariants"]["status"],
        result["status"],
    )


class RecognitionGuarantees(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = [
            (case, recognize_combined(case.points, case.epsilon))
            for case in generate_cases(repeats=1)
        ]

    def subcase(self, case):
        return self.subTest(
            family=case.family, n=len(case.points), noise=case.relative_epsilon
        )

    def test_decisions_respect_known_labels(self):
        for case, result in self.cases:
            with self.subcase(case):
                geometric, screen, combined = statuses(result)
                expected = "compatible" if case.valid else "incompatible"
                for decision in (geometric, combined):
                    self.assertIn(decision, (expected, "inconclusive"))
                if case.valid:
                    self.assertIn(screen, ("candidate", "inconclusive"))
                    # The true polygon is one feasible least-squares assignment.
                    error = np.linalg.norm(case.points - case.vertices)
                    self.assertLessEqual(result["reconstruction"]["l2_error"], error)
                else:
                    self.assertIn(screen, ("incompatible", "candidate", "inconclusive"))

    def test_similarities_and_reordering_preserve_decisions(self):
        for case, result in self.cases:
            with self.subcase(case):
                # Reverse the input order and reflect across y = x.
                moved = 2 * case.points[::-1, ::-1] + [2, -3]
                other = recognize_combined(moved, 2 * case.epsilon)
                self.assertEqual(statuses(other), statuses(result))

    def test_steps_rotate_the_true_vertices_within_the_sorting_bound(self):
        for case, result in self.cases:
            # For n <= 12 and epsilon <= 0.1 R, even a centroid shift leaves
            # 2 epsilon < (R - 2 epsilon) sin(pi/n).
            if not case.valid or case.relative_epsilon > 0.1:
                continue
            n = len(case.points)
            geometry = result["geometric"]
            self.assertEqual(geometry["status"], "compatible")
            convex = geometry["convex_steps"]
            stars = geometry["star_steps"]
            counts = geometry["degenerate_component_counts"]
            self.assertEqual(convex, [1, n - 1])
            self.assertCountEqual([*convex, *stars, *counts], range(1, n))
            self.assertTrue(all(count > 1 for count in counts.values()))

            z = case.vertices[:, 0] + 1j * case.vertices[:, 1]
            z -= z.mean()
            for step in range(1, n):
                with self.subTest(n=n, step=step, e=case.relative_epsilon):
                    cycles = step_components(geometry["cyclic_order"], step)
                    self.assertEqual(len(cycles), counts.get(step, 1))
                    self.assertCountEqual(np.ravel(cycles), range(n))
                    rotated = z[cycles] * np.exp(2j * np.pi * step / n)
                    np.testing.assert_allclose(np.roll(z[cycles], -1, axis=1), rotated)

    def test_all_six_triangle_orders_are_convex(self):
        result = recognize([[0, 0], [1, 0], [0.5, np.sqrt(0.75)]], 0.01)
        orders = set()
        for step in result["convex_steps"]:
            (cycle,) = step_components(result["cyclic_order"], step)
            orders.update(tuple(cycle[i:] + cycle[:i]) for i in range(3))
        self.assertEqual(orders, set(permutations(range(3))))
        self.assertEqual(result["star_steps"], [])
        self.assertEqual(result["degenerate_component_counts"], {})


if __name__ == "__main__":
    unittest.main()
