"""Electrothermal diagnostic residuals and fault scores."""
import numpy as np
from scipy.linalg import solve_triangular
from scipy.signal import lfilter

from src.distinguishability import profile

from src.model import simulate


def voltage_driven_temperature(time, voltage, ambient, p, ocv, initial):
    """MSO 1: reconstruct cell current from measured voltage and integrate heat."""
    soc, v1, v2, cell_temp = initial
    model = p['resistance_soc_model']
    soc_grid = ocv.soc.to_numpy()
    ocv_grid = ocv.ocv_v.to_numpy()
    knots = model['soc_knots']
    reference_k = model['reference_temperature_c'] + 273.15
    conductance = p['hA_W_K']
    ambient_offset = p.get('effective_ambient_offset_c', 0.)
    result = np.empty(len(time))
    result[0] = cell_temp
    for index, dt in enumerate(np.diff(time)):
        kelvin = max(cell_temp + 273.15, 200.)
        r0, r1, r2 = [
            np.interp(soc, knots, model[branch + '_ohm'])
            * np.exp(model[branch + '_activation_k'] * (1/kelvin - 1/reference_k))
            for branch in ('R0', 'R1', 'R2')
        ]
        open_circuit = (np.interp(soc, soc_grid, ocv_grid)
                        + np.interp(soc, knots, model['ocv_correction_v']))
        current = (open_circuit - v1 - v2 - voltage[index]) / r0
        heat = current * (open_circuit - voltage[index])
        soc -= current * dt / (3600 * p['Q_Ah'])
        a1 = np.exp(-dt / model['tau1_s'])
        a2 = np.exp(-dt / model['tau2_s'])
        v1 = a1*v1 + r1*(1-a1)*current
        v2 = a2*v2 + r2*(1-a2)*current
        at = np.exp(-conductance*dt / p['Cth_J_K'])
        equilibrium = ambient[index] + ambient_offset + heat/conductance
        cell_temp = equilibrium + (cell_temp-equilibrium)*at
        result[index+1] = cell_temp
    return result


def residuals(time, current, voltage, temperature, ambient, parameters, ocv, initial,
              *, direct=None):
    """Return voltage, MSO 1 and MSO 5 temperature residuals."""
    if direct is None:
        direct = simulate(time, current, ambient, parameters, ocv, soc0=initial[0],
                          polarization0=initial[1:3], temperature0=initial[3])
    inverse_temp = voltage_driven_temperature(time, voltage, ambient, parameters, ocv, initial)
    return np.column_stack((voltage - direct.voltage_v,
                            temperature - inverse_temp,
                            temperature - direct.temperature_c))


def cusum(values, center, scale, drift=.5):
    x = (np.asarray(values) - center) / scale
    scores = []
    for sign in (1, -1):
        total = np.r_[0., np.cumsum(sign * x - drift)]
        scores.append((total - np.minimum.accumulate(total))[1:])
    return np.maximum(*scores)


def alarms(score, threshold):
    above = score >= threshold
    return np.flatnonzero(above & ~np.r_[False, above[:-1]])


def trailing_mean(values, samples):
    return lfilter(np.ones(samples) / samples, [1.], values)


def whiten_thermal_window(time, voltage, residual, parameters, stride, factor):
    """Whiten MSO1 and the linear thermal responses to ambient and g * V²."""
    conductance = parameters['hA_W_K']
    tau = parameters['Cth_J_K'] / conductance
    decay = np.exp(-np.diff(time) / tau)
    chamber = -np.expm1(-(time - time[0]) / tau)
    short = np.zeros(len(time))
    for k, weight in enumerate(decay):
        short[k + 1] = weight * short[k] + (1 - weight) * voltage[k]**2 / conductance
    columns = np.column_stack((residual, chamber, short))
    return solve_triangular(factor, columns[stride::stride], lower=True).T


def thermal_window_glr(target, ambient, short, ambient_limit):
    """Bounded ambient-only H0 versus bounded ambient plus nonnegative ISC H1."""
    null, _, offset0 = profile(target, np.zeros_like(short), ambient, ambient_limit)
    alt, leak, offset1 = profile(target, short, ambient, ambient_limit, rival_nonnegative=True)
    return max(0., 2 * (null - alt)), offset0, offset1, leak
