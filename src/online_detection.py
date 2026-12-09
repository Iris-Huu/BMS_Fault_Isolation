"""Current thermal CUSUM and three online detection baselines.

The thermal method uses MSO1 temperature residuals directly. The EKF remains
exactly the one-state SOC baseline of the frozen revised experiment.
"""
import numpy as np
from src.diagnoser import alarms, cusum, residuals
from src.experiment_data import nominal
from src.protocol import METHODS, WARMUP, PREROLL


def scale(values):
    center = np.median(values)
    return float(center), float(max(1.4826 * np.median(abs(values - center)), 1e-7))


def traces(time, current, voltage, temp, ambient, p, ocv, initial, voltage_noise=.02):
    reference = nominal(time, current, ambient, p, ocv, initial)
    rv, r1, r2 = residuals(time, current, voltage, temp, ambient, p, ocv, initial,
                          direct=reference).T
    # One-state SOC EKF. The frozen model supplies RC polarization and the
    # varying loaded-voltage reference; the EKF updates its SOC correction.
    soc = reference.soc.to_numpy()
    model = p['resistance_soc_model']
    knots = np.union1d(ocv.soc, model['soc_knots'])
    ocv_values = (np.interp(knots, ocv.soc, ocv.ocv_v)
                  + np.interp(knots, model['soc_knots'], model['ocv_correction_v']))
    slopes = np.diff(ocv_values) / np.diff(knots)
    base = np.interp(soc, knots, ocv_values)
    estimate, variance = 0., .02**2
    innovation = np.empty(len(rv))
    for index, error in enumerate(rv):
        updated_soc = min(max(soc[index] + estimate, knots[0]), knots[-1])
        derivative = slopes[min(max(np.searchsorted(knots, updated_soc)-1, 0), len(slopes)-1)]
        innovation[index] = error - (np.interp(updated_soc, knots, ocv_values) - base[index])
        variance += 1e-8
        gain = variance * derivative / (derivative**2 * variance + voltage_noise**2)
        estimate = min(max(estimate + gain * innovation[index], -.15), .15)
        variance *= 1. - gain * derivative
    # The current method is thermal from construction, not a legacy voltage
    # field patched by the calling experiment. Public keys match frozen CSVs.
    return dict(thermal_cusum=r1, voltage_only=rv, raw_voltage=voltage,
                voltage_soc_ekf=innovation)


def score(name, values, calibration):
    return (abs(values - calibration[0]) / calibration[1] if name == 'raw_voltage'
            else cusum(values, *calibration))


def events(values, fits, thresholds):
    return {name: alarms(score(name, values[name][WARMUP:], fits[name]), thresholds[name]) + WARMUP
            for name in METHODS}
