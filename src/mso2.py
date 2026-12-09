"""True MSO2: voltage-inferred cell current and signed candidate leakage heat.

For model-v1's temperature-dependent electrical parameters, lookup uses the
current measured temperature. The thermal prediction is integrated independently
from its initial value, never reset to measured temperature. Current reading
enters only the candidate leakage, not the inferred cell-current SOC dynamics.
"""
import numpy as np


def reconstruct_mso2(time, current_reading, voltage, measured_temperature,
                     ambient, parameters, ocv, initial):
    t, im, v, measured_t, a = map(lambda x: np.asarray(x, dtype=float),
                                 (time, current_reading, voltage, measured_temperature, ambient))
    if len(t) < 2 or any(x.shape != t.shape for x in (im, v, measured_t, a)):
        raise ValueError('MSO2 inputs must be matching one-dimensional arrays')
    if t.ndim != 1 or np.any(np.diff(t) <= 0) or not all(np.isfinite(x).all() for x in (t, im, v, measured_t, a)):
        raise ValueError('MSO2 inputs must be finite and time strictly increasing')
    p = parameters
    model = p['resistance_soc_model']
    knots = model['soc_knots']
    reference_k = model['reference_temperature_c'] + 273.15
    soc_grid, ocv_grid = ocv.soc.to_numpy(), ocv.ocv_v.to_numpy()
    soc, v1, v2, predicted_t = np.asarray(initial, dtype=float)
    out = np.empty((len(t), 6))
    for k in range(len(t)):
        kelvin = max(measured_t[k] + 273.15, 200.)
        r0, r1, r2 = [np.interp(soc, knots, model[branch + '_ohm'])
                      * np.exp(model[branch + '_activation_k'] * (1 / kelvin - 1 / reference_k))
                      for branch in ('R0', 'R1', 'R2')]
        open_circuit = np.interp(soc, soc_grid, ocv_grid) + np.interp(soc, knots, model['ocv_correction_v'])
        cell_current = (open_circuit - v1 - v2 - v[k]) / r0
        leakage = cell_current - im[k]
        # Keep the sign: clipping negative leakage would hide positive current bias.
        leakage_heat = leakage * v[k]
        heat = cell_current * (open_circuit - v[k]) + leakage_heat
        out[k] = predicted_t, cell_current, leakage, leakage_heat, soc, heat
        if k == len(t) - 1:
            break
        dt = t[k + 1] - t[k]
        soc -= cell_current * dt / (3600 * p['Q_Ah'])
        alpha1, alpha2 = np.exp(-dt / model['tau1_s']), np.exp(-dt / model['tau2_s'])
        v1 = alpha1 * v1 + r1 * (1 - alpha1) * cell_current
        v2 = alpha2 * v2 + r2 * (1 - alpha2) * cell_current
        alpha_t = np.exp(-p['hA_W_K'] * dt / p['Cth_J_K'])
        equilibrium = a[k] + p.get('effective_ambient_offset_c', 0.) + heat / p['hA_W_K']
        predicted_t = equilibrium + (predicted_t - equilibrium) * alpha_t
    result = dict(zip(('temperature_c', 'cell_current_a', 'leak_current_a',
                       'leak_heat_w', 'soc', 'total_heat_w'), out.T))
    result['residual_c'] = measured_t - result['temperature_c']
    result['outside_ocv'] = (result['soc'] < soc_grid[0]) | (result['soc'] > soc_grid[-1])
    return result
