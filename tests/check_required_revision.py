"""Checks of nonoverlap, healthy-only calibration and the analytic R2 rule."""
import unittest
import numpy as np
from numpy.testing import assert_allclose

from src.diagnoser import thermal_window_glr, whiten_thermal_window
from src.revision_validation import (nonoverlapping_starts, fixed_bound_calibration,
                                    design_rule, interval)


class RequiredRevisionChecks(unittest.TestCase):
    def test_packing_has_no_shared_samples_and_is_reproducible(self):
        pool = [(p,s) for p in (0,1) for s in range(45)]
        first = nonoverlapping_starts(pool,10,np.random.default_rng(42))
        self.assertEqual(first,nonoverlapping_starts(pool,10,np.random.default_rng(42)))
        for i,(p,s) in enumerate(first):
            for q,t in first[i+1:]:
                self.assertTrue(p != q or abs(s-t)>10)
        # Maximal packing: every omitted candidate overlaps a selected window.
        for p,s in pool:
            self.assertTrue(any(p == q and abs(s-t)<=10 for q,t in first))

    def test_declared_bound_and_uniform_nonzero_null_threshold(self):
        t = np.linspace(0,4,80)
        a = 1-np.exp(-t)
        s = 12*a+.1*np.sin(t)
        cols = [(np.zeros_like(a),a,s),(.1*a,a,s)]
        first = fixed_bound_calibration(cols,.35,42)
        second = fixed_bound_calibration(cols,.35,42)
        self.assertEqual(first,second)
        threshold,rows,details = first
        self.assertGreater(threshold,0)
        self.assertGreaterEqual(threshold,details['empirical_q99'])
        self.assertGreaterEqual(threshold,details['gaussian_q99'])
        self.assertEqual(fixed_bound_calibration([],.35,42)[0],None)

    def test_design_rule_matches_exact_collinear_glr_on_both_sides(self):
        t = np.arange(0.,601.)
        p = dict(Cth_J_K=45.,hA_W_K=.15)
        v = np.full(len(t),3.6)
        a = 1-np.exp(-t/300)
        # Healthy background b0 is deliberately nonzero; stress shift must be
        # applied to both the fault and matched healthy response.
        factor = np.eye(600)*.08
        cols = whiten_thermal_window(t,v,.1*a,p,1,factor)
        bound,threshold = .35,7.
        rule = design_rule(v,p,cols,bound,threshold)
        self.assertLess(rule['short_ambient_collinearity_relative_error'],1e-12)
        target,ambient,short = cols
        for stress,key in [(0.,'benign_boundary_ohm'),(-bound,'background_stress_boundary_ohm')]:
            rstar = rule[key]
            for multiplier,expected in [(.99,True),(1.01,False)]:
                response = target+stress*ambient+short/(rstar*multiplier)
                actual = thermal_window_glr(response,ambient,short,bound)[0]>threshold
                self.assertEqual(actual,expected)
        # Canonical worst means b0=-bound, not arbitrary observed background.
        assert_allclose(rule['canonical_worst_boundary_ohm'],
            rule['kappa_c_ohm']/(2*bound+rule['delta_c']))

    def test_cp_intervals_do_not_claim_certainty_at_small_n(self):
        low,high = interval(5,5)
        self.assertLess(low,.5)
        self.assertEqual(high,1.)
        self.assertEqual(interval(0,5)[0],0.)


if __name__ == '__main__':
    unittest.main(verbosity=2)
