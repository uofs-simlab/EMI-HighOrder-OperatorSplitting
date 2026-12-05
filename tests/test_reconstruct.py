"""Unit tests for active blocks, frozen fields and dependent constraints."""

import unittest

import numpy as np
from scipy.sparse import csr_matrix

from utils.reconstruct import AlgebraicSystem, ConstraintError


class ReconstructionTests(unittest.TestCase):
    def test_membrane_and_gap_constraints_preserve_differential_values(self):
        # Columns: algebraic a,b,c; differential v,w and an unused gate.
        # The middle row has a Dirichlet value. The last row is inactive.
        matrix = csr_matrix([
            [2, -1, 1, 0, 0, 0],
            [0, 1, -1, 0, 0, 0],
            [1, -1, 0, -1, 0, 0],
            [0, 1, -1, 0, -1, 0],
            [0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 0],
        ])
        free = np.array([True, False, True, True, True, True])
        system = AlgebraicSystem(matrix, np.arange(6) < 3, free)
        raw = np.array([0., 2., 0., -2/3, 8/3, 99.])
        output, defect = system.correct(raw)
        np.testing.assert_allclose(output[:3], [4/3, 2, -2/3])
        np.testing.assert_array_equal(raw, [0, 2, 0, -2/3, 8/3, 99])
        np.testing.assert_array_equal(output[3:], raw[3:])
        self.assertLess(defect, 1e-14)

    def test_compatible_and_incompatible_dependent_rows(self):
        # Two parallel rows can express the same constraint or conflict.
        matrix = csr_matrix([[1, 0, -1, 0], [1, 0, 0, -1],
                             [0, 0, 0, 0], [0, 0, 0, 0]])
        system = AlgebraicSystem(matrix, np.arange(4) < 2, np.ones(4, bool))
        self.assertIsNone(system.factor)
        compatible = np.array([4., 71., 2., 2.])
        result, _ = system.correct(compatible)
        np.testing.assert_allclose(result, [2, 71, 2, 2])
        incompatible = np.array([4., 71., 2., 3.])
        with self.assertRaisesRegex(ConstraintError, "algebraic residual"):
            system.correct(incompatible)
        np.testing.assert_array_equal(incompatible, [4, 71, 2, 3])


if __name__ == "__main__":
    unittest.main()
