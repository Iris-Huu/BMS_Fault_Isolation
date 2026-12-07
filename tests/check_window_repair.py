"""Focused numerical checks for the original MSO1 calibration repair."""
import unittest
import numpy as np
from numpy.testing import assert_allclose
from src.diagnoser import thermal_glr_projections, thermal_window_glr
from src.window_diagnosis import calibrate_healthy_features


class WindowRepairChecks(unittest.TestCase):
    def test_projected_glr_matches_full_bounded_optimization(self):
        rng = np.random.default_rng(42)
        for correlation in (0., .9, .99999):
            a = rng.normal(size=80)
            s = correlation * a + np.sqrt(1 - correlation ** 2) * rng.normal(size=80)
            basis = np.column_stack((a, s))
            y = rng.normal(size=(64, 80)) + rng.uniform(-2, 2, (64, 1)) * s
            for bound in (0., .1, 2.):
                actual = thermal_glr_projections(y @ basis, basis.T @ basis, bound)
                expected = [thermal_window_glr(row, a, s, bound)[0] for row in y]
                assert_allclose(actual, expected, atol=1e-8, rtol=1e-8)

    def test_zero_healthy_scores_do_not_produce_zero_threshold(self):
        t = np.linspace(0, 3, 80)
        a = 1 - np.exp(-t)
        s = a + .1 * np.sin(t)
        features = [(np.zeros_like(a), a, s) for _ in range(2)]
        bound, threshold, _, scores, details = calibrate_healthy_features(features)
        self.assertEqual(bound, 0.)
        assert_allclose(scores, 0.)
        self.assertGreater(threshold, 3.)
        self.assertLess(threshold, 8.)
        self.assertEqual(details['null_simulations_per_window'], 8192)

    def test_calibration_is_deterministic_and_uses_absolute_offsets(self):
        t = np.linspace(0, 4, 80)
        a = 1 - np.exp(-t)
        s = a + .2 * np.sin(t)
        features = [(-.3 * a, a, s), (.1 * a, a, s)]
        first = calibrate_healthy_features(features)
        second = calibrate_healthy_features(features)
        self.assertEqual(first, second)
        self.assertAlmostEqual(first[0], .3)


if __name__ == '__main__':
    unittest.main(verbosity=2)
