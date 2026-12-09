"""Independent checks of the engineering inversion and composite voltage GLR."""
import unittest
import numpy as np
from numpy.testing import assert_allclose
from scipy.optimize import lsq_linear

from src.design_baseline import (prior_temperature_resolution,environmental_precision,
    voltage_glr,voltage_glr_projections,calibrate_voltage)


class DesignBaselineChecks(unittest.TestCase):
    def test_precision_inversion_and_infeasible_target(self):
        delta = prior_temperature_resolution(.3,6.)
        precision,ok = environmental_precision(100.,100.,delta)
        self.assertTrue(ok)
        assert_allclose(100/(2*precision+delta),100.)
        precision,ok = environmental_precision(100.,1000.,delta)
        self.assertFalse(ok)
        self.assertTrue(np.isnan(precision))

    def test_glr_matches_independent_constrained_least_squares(self):
        rng = np.random.default_rng(42)
        for correlation in (0.,.9,.9999):
            a,b = rng.normal(size=(2,80))
            s = correlation*b+np.sqrt(1-correlation**2)*rng.normal(size=80)
            basis = np.column_stack((a,b,s))
            for bound in (0.1,.35):
                for _ in range(10):
                    y = rng.normal(size=80)+rng.normal()*b+rng.uniform(0,2)*s
                    fit_i = lsq_linear(np.column_stack((b,a)),y,
                        bounds=([-np.inf,-bound],[np.inf,bound]),tol=1e-12)
                    fit_s = lsq_linear(np.column_stack((s,a)),y,
                        bounds=([0.,-bound],[np.inf,bound]),tol=1e-12)
                    expected = max(0.,2*(fit_i.cost-fit_s.cost))
                    actual = voltage_glr((y,b,s,a),bound)[0]
                    projected = voltage_glr_projections(y@basis,(basis.T@basis,bound))
                    assert_allclose([actual,projected],expected,atol=2e-6,rtol=1e-7)

    def test_rest_collinear_short_cannot_beat_free_bias(self):
        t = np.linspace(0,5,80)
        bias = np.exp(-t)+t
        short = -3.6*bias
        a = 1-np.exp(-t)
        basis = np.column_stack((a,bias,short))
        rng = np.random.default_rng(22)
        ys = rng.normal(size=(50,80))+short*.1
        assert_allclose(voltage_glr_projections(ys@basis,(basis.T@basis,.35)),0.,atol=1e-9)
        for y in ys:
            self.assertLess(voltage_glr((y,bias,short,a),.35)[0],1e-8)

    def test_calibration_reproducibility_and_missing_case(self):
        rng = np.random.default_rng(11)
        y,b,s,a = rng.normal(size=(4,60))
        first = calibrate_voltage([(y,b,s,a)],.35,42)
        self.assertEqual(first,calibrate_voltage([(y,b,s,a)],.35,42))
        self.assertGreaterEqual(first[0],first[2]['empirical_q99'])
        self.assertGreaterEqual(first[0],first[2]['gaussian_q99'])
        self.assertIsNone(calibrate_voltage([],.35,42)[0])


if __name__ == '__main__':
    unittest.main(verbosity=2)
