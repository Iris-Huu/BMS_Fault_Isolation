"""Meaningful checks for endpoint calibration, shape budget and R5 conditions."""
import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose
from scipy.stats import norm,binom
from scipy.optimize import lsq_linear

from src.diagnoser import thermal_glr_projections,thermal_window_glr
from src.structural_variants import build_variant
from src.protocol import THRESHOLD
from src.preparation import file_digest
from tools.finalize_supervisor_revision import crossing

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/window_diagnosis/supervisor_revision_20261210'


class SupervisorRevisionChecks(unittest.TestCase):
    def test_positive_ambient_endpoint_has_one_sided_null_quantile(self):
        # With exactly collinear heat and ambient responses at the upper bound,
        # the LR is (max(N(0,1),0))². Interior-centered null gives a lower quantile.
        a=np.array([.3,.5,.9,1.2]); s=100*a; bound=.35
        z=norm.ppf(np.linspace(.00001,.99999,100001))
        gram=np.column_stack((a,s)).T@np.column_stack((a,s))
        projections=(bound+z/np.linalg.norm(a))[:,None]*gram[0]
        score=thermal_glr_projections(projections,gram,bound)
        assert_allclose(np.quantile(score,.99),norm.isf(.01)**2,atol=.003)
        for value in (0.,1.,3.):
            y=bound*a+value*a/np.linalg.norm(a)
            assert_allclose(thermal_window_glr(y,a,s,bound)[0],value**2,atol=1e-10)

    def test_thermal_projection_geometry_matches_independent_optimizer(self):
        rng=np.random.default_rng(42)
        a,s=rng.normal(size=(2,30)); s+=a*5
        for b in (-.35,0.,.35):
            y=b*a+rng.normal(size=30)
            fit0=lsq_linear(a[:,None],y,bounds=(-.35,.35),tol=1e-12)
            fit1=lsq_linear(np.column_stack((a,s)),y,
                bounds=([-.35,0.],[.35,np.inf]),tol=1e-12)
            expected=max(0.,2*(fit0.cost-fit1.cost))
            assert_allclose(thermal_window_glr(y,a,s,.35)[0],expected,atol=1e-8)

    def test_structural_ambient_conditions_and_single_fault_origin(self):
        expected={'nonthermal':False,'temperature_measurement_only':False,
            'known_ambient':True,'unknown_ambient_signal':False,'unknown_ambient_constant':True}
        for mode,isolable in expected.items():
            model=build_variant(mode)
            self.assertTrue(np.all(np.sum(model.F!=0,axis=0)==1))
            i,j=model.f.index('f_i'),model.f.index('f_isc')
            for causality in ('mixed','int'):
                result=model.IsolabilityAnalysis(causality=causality,permute=False)
                self.assertEqual(not bool(result[i,j] or result[j,i]),isolable)
        constant=build_variant('unknown_ambient_constant')
        self.assertIn('dT_amb',constant.x)
        self.assertIn('T_amb',constant.x)
        self.assertNotIn('T_amb',constant.z)

    def test_r50_interpolation_bracket_and_censoring(self):
        result=crossing([10,100,150,300],[1.,.75,.25,0.])
        self.assertEqual(result['r50_ohm'],125.)
        self.assertEqual((result['bracket_low_ohm'],result['bracket_high_ohm']),(100.,150.))
        self.assertEqual(crossing([10,100],[.3,.1])['status'],'below_smallest_tested')
        self.assertEqual(crossing([10,100],[1.,.8])['status'],'above_largest_tested')
        self.assertTrue(crossing([10,100,200],[1.,.4,.6])['nonmonotonic'])

    def test_recalibration_preserves_every_original_score_and_model(self):
        settings=json.loads((OUT/'settings.json').read_text())
        for path,sha in settings['old_files_sha256'].items():
            self.assertEqual(file_digest(ROOT/path),sha,path)
        for filename,folder in [('scores.csv',settings['old_thermal']),('voltage_scores.csv',settings['old_voltage'])]:
            before=pd.read_csv(ROOT/folder/filename);after=pd.read_csv(OUT/filename)
            self.assertEqual(len(before),len(after))
            assert_allclose(before.score,after.score,rtol=0,atol=0)
            assert_allclose(before.healthy_score,after.healthy_score,rtol=0,atol=0)
            self.assertTrue(before.valid.equals(after.valid))

    def test_endpoint_centers_shape_budget_and_separate_design_targets(self):
        cal=pd.read_csv(OUT/'calibration_windows.csv')
        assert_allclose(cal.gaussian_center_c,cal.bound_c,rtol=0,atol=0)
        summary=pd.read_csv(OUT/'calibration_summary.csv')
        good=summary[summary.calibrated]
        self.assertTrue((good.threshold>=norm.isf(.01)**2-1e-12).all())
        self.assertTrue((good.threshold>=good.gaussian_endpoint_q99-1e-12).all())
        eng=pd.read_csv(OUT/'engineering_precision_windows.csv')
        assert_allclose(eng.delta_used_c,eng.delta_shape_prior_c)
        known=eng[eng.feasible_with_known_environment]
        assert_allclose(known.kappa_c_ohm/(2*known.worst_environment_max_halfwidth_c+known.delta_used_c),
                        known.target_resistance_ohm,rtol=1e-12)
        self.assertFalse(eng[(eng.window_s==600)&(eng.target_resistance_ohm==100)].feasible_with_known_environment.any())
        prior=pd.read_csv(OUT/'prior_glr_boundaries.csv')
        assert_allclose(prior.delta_c,np.sqrt(prior.threshold)/prior.ambient_whitened_norm,rtol=1e-12)
        assert_allclose(prior.prior_center_boundary_ohm,prior.kappa_c_ohm/(prior.bound_c+prior.delta_c))
        assert_allclose(prior.prior_worst_boundary_ohm,prior.kappa_c_ohm/(2*prior.bound_c+prior.delta_c))
        self.assertAlmostEqual(THRESHOLD,11.2,delta=.1)
        validation=pd.read_csv(OUT/'prior_vs_empirical_r50.csv')
        self.assertFalse(validation.uses_matched_healthy_b0.any())

    def test_gaussian_upper_tolerance_has_declared_familywise_coverage(self):
        cal=pd.read_csv(OUT/'calibration_windows.csv')
        for r in cal[['calibration_samples','upper_order_index_zero_based',
            'family_failure_probability','family_configurations']].drop_duplicates().itertuples():
            # P(X_(k+1) below true q99)=P(Binomial(n,.99)>=k+1).
            risk=binom.sf(r.upper_order_index_zero_based,int(r.calibration_samples),.99)
            self.assertLessEqual(risk*r.family_configurations,r.family_failure_probability)
        self.assertTrue((cal.gaussian_q99>=cal.gaussian_raw_q99).all())


if __name__=='__main__': unittest.main(verbosity=2)
