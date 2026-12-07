"""Physical and causal checks for the true MSO2, distinct from MSO5."""
import unittest
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from src.experiment_data import parameters
from src.model import simulate
from src.mso2 import reconstruct_mso2


class TrueMSO2Checks(unittest.TestCase):
    def setup_case(self, temperature=10, conductance=0.):
        p, ocv = parameters(dict(cycle='UDDS', model_parameters=
                                 f'results/week3/preparation/model_v1/{temperature}C.json'))
        t = np.arange(1201.)
        i = .8 + .5 * np.sin(t / 71.)
        a = np.full_like(t, temperature)
        initial = [.75, 0., 0., float(temperature)]
        shot = simulate(t, i, a, p, ocv, soc0=initial[0], temperature0=initial[3],
                        faults={'fisc': conductance})
        return t, i, a, p, ocv, initial, shot

    def test_exact_healthy_and_short_energy_balance(self):
        for temperature in (0, 10, 25):
            for conductance in (0., .01, 1 / 30):
                t, i, a, p, ocv, initial, shot = self.setup_case(temperature, conductance)
                actual = reconstruct_mso2(t, i, shot.voltage_v, shot.temperature_c, a, p, ocv, initial)
                assert_allclose(actual['residual_c'], 0., atol=1e-9)
                assert_allclose(actual['leak_current_a'], conductance * shot.voltage_v, atol=1e-10)
                assert_allclose(actual['leak_heat_w'], conductance * shot.voltage_v ** 2, atol=1e-10)

    def test_current_bias_is_signed_not_clipped(self):
        t, i, a, p, ocv, initial, shot = self.setup_case()
        results = []
        for bias in (-.05, .05):
            result = reconstruct_mso2(t, i + bias, shot.voltage_v, shot.temperature_c, a, p, ocv, initial)
            assert_allclose(result['leak_current_a'], -bias, atol=1e-10)
            self.assertEqual(np.sign(result['residual_c'][-1]), np.sign(bias))
            results.append(result['residual_c'])
        assert_allclose(results[0], -results[1], atol=1e-9)

    def test_future_observations_do_not_change_past_outputs(self):
        t, i, a, p, ocv, initial, shot = self.setup_case(conductance=.01)
        inputs = [i.copy(), shot.voltage_v.to_numpy().copy(), shot.temperature_c.to_numpy().copy(), a.copy()]
        old = reconstruct_mso2(t, *inputs, p, ocv, initial)
        for x in inputs:
            x[700:] += .01
        new = reconstruct_mso2(t, *inputs, p, ocv, initial)
        for key in old:
            assert_array_equal(new[key][:700], old[key][:700])


if __name__ == '__main__':
    unittest.main(verbosity=2)
