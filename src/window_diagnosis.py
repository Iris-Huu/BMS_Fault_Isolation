"""MSO1 window preparation, colored weighting and healthy-window calibration.

No experiment entry point is imported here. The calibration protocol is preserved.
"""
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.linalg import cholesky

from src.protocol import ROOT, PREP, INPUTS, STATES, WINDOWS
from src.experiment_data import (parameters, nominal, grid_parts, noise_factor,
                                 standardize)
from src.diagnoser import (thermal_window_glr, voltage_driven_temperature,
                           whiten_thermal_window, thermal_glr_projections)
from src.io import load_panasonic_data
from src.preparation import file_digest


def configure(record, frame, pretest):
    p, ocv = parameters(record)
    temperature, cycle = record['temperature_c'], record['cycle']
    source = record['ambient_source']
    ambient_value = None
    if temperature == 25:
        row = pretest.loc[(temperature, cycle)]
        ambient_value = float(row.tail_median_temperature_c)
        frame = frame.assign(**{INPUTS[2]: ambient_value})
        # The measured resting cell temperature serves as the effective ambient.
        p['effective_ambient_offset_c'] = 0.
        source = str(row.rest_source)
    return frame, p, ocv, dict(ambient_source=source, constant_ambient_c=ambient_value,
                               frozen_offset_c=p.get('effective_ambient_offset_c', 0.))


def windows_for(frame, p, ocv):
    # Propagate electrical state across the record as in the previous checkpoint.
    raw_t, raw_i, raw_a = frame[INPUTS].to_numpy().T
    ref = nominal(raw_t, raw_i, raw_a, p, ocv, [1., 0., 0., frame.measured_temperature_c.iloc[0]])
    for t, i, a, v, y in grid_parts(frame):
        states = np.column_stack([np.interp(t, raw_t, ref[col]) for col in STATES])
        yield t, i, a, v, y, states


def eligible(part, start, duration, ocv):
    stop = start + duration
    if start < 0 or stop >= len(part[0]):
        return False
    soc = part[-1][start:stop + 1, 0]
    return soc.max() <= ocv.soc.iloc[-1] + 1e-8 and soc.min() >= ocv.soc.iloc[0]


def segment(part, start, duration):
    t, i, a, v, y, states = part
    stop = start + duration + 1
    initial = states[start].copy()
    initial[3] = y[start]
    return (t[start:stop] - t[start], i[start:stop], a[start:stop],
            v[start:stop], y[start:stop], initial)


def feature(window, p, ocv, temperature, duration):
    t, _, a, v, y, initial = window
    residual = y - voltage_driven_temperature(t, v, a, p, ocv, initial)
    stride = 1 if duration == 600 else 5
    factor = temperature_factor(temperature, duration, stride)
    return whiten_thermal_window(t, v, residual, p, stride, factor), residual


@lru_cache(maxsize=9)
def temperature_factor(temperature, duration, stride):
    joint_factor = noise_factor(temperature, duration, stride, 'cycle3_colored', (0, 1))
    # Extract the temperature marginal from the repaired Week 3 joint covariance.
    # Selecting factor rows/columns directly would instead condition on voltage.
    rows = joint_factor[1::2]
    return cholesky(rows @ rows.T, lower=True)


def calibrate_healthy_features(features, seed=20261207, simulations=8192):
    """Healthy-only bounded ambient and GLR calibration, before evaluation.

    Empirical score quantile is protected by the 99% fitted-null Gaussian
    quantile under the *existing* Cycle3 covariance. No noise is added to an
    already noisy measured residual: null means are fitted ambient responses.
    Overlapping windows improve phase coverage, not independent sample count.
    """
    estimates = [float(y @ a / (a @ a)) for y, a, _ in features]
    bound = float(np.quantile(np.abs(estimates), .99, method='higher'))
    rng = np.random.default_rng(seed)
    empirical, null_quantiles = [], []
    for (y, a, s), estimate in zip(features, estimates):
        basis = np.column_stack((a, s))
        gram = basis.T @ basis
        values, vectors = np.linalg.eigh(gram)
        root = vectors * np.sqrt(np.maximum(values, 0.))
        noise = rng.standard_normal((simulations, 2)) @ root.T
        fitted_null = np.clip(estimate, -bound, bound) * gram[0]
        null_scores = thermal_glr_projections(noise + fitted_null, gram, bound)
        null_quantiles.append(float(np.quantile(null_scores, .99, method='higher')))
        empirical.append(thermal_window_glr(y, a, s, bound)[0])
    empirical_threshold = float(np.quantile(empirical, .99, method='higher'))
    threshold = max(empirical_threshold, max(null_quantiles))
    return bound, threshold, estimates, empirical, dict(
        empirical_threshold=empirical_threshold,
        gaussian_null_threshold=max(null_quantiles),
        null_simulations_per_window=simulations, seed=seed,
        independent_blocks=2, overlapping_windows_are_not_independent=True)


def calibrate(pretest):
    limits, rows, sources = {}, [], []
    for temperature in (0, 10, 25):
        groups = {}
        for role, cycles in [('ambient_bound', ('Cycle_1', 'Cycle_2')), ('score_threshold', ('Cycle_4',))]:
            groups[role] = {d: [] for d in WINDOWS}
            for cycle in cycles:
                if (temperature, cycle) == (25, 'Cycle_1'):
                    continue  # Rest proxy 21.57°C, with substantial tail drift and range.
                rest = pretest.loc[(temperature, cycle)]
                raw = ROOT / rest.target_source
                record = dict(temperature_c=temperature, cycle=cycle,
                              ambient_source='recorded chamber with setpoint fallback',
                              model_parameters=f'results/week3/preparation/model_v1/{temperature}C.json')
                frame = standardize(load_panasonic_data(raw, ambient_setpoint_c=temperature))
                frame, p, ocv, environment = configure(record, frame, pretest)
                sources.append(dict(temperature_c=temperature, cycle=cycle, role=role,
                                    source=rest.target_source, sha256=file_digest(raw),
                                    pretest_flags=None if pd.isna(rest['flags']) else rest['flags'],
                                    **environment))
                for part in windows_for(frame, p, ocv):
                    for d in WINDOWS:
                        # Nonoverlapping windows counted separately at each duration.
                        for start in range(0, len(part[0]) - d, d + 1):
                            if eligible(part, start, d, ocv):
                                value, _ = feature(segment(part, start, d), p, ocv, temperature, d)
                                groups[role][d].append((cycle, part[0][start], value))
        for d in WINDOWS:
            ambient_windows = groups['ambient_bound'][d]
            score_windows = groups['score_threshold'][d]
            if not ambient_windows:
                continue
            estimates = [abs(float(y @ a / (a @ a))) for _, _, (y, a, _) in ambient_windows]
            bound = float(np.quantile(estimates, .99, method='higher'))
            values = [thermal_window_glr(*value, bound)[0] for _, _, value in score_windows]
            threshold = float(np.quantile(values, .99, method='higher')) if values else None
            limits[temperature, d] = bound, threshold
            for role, items, numbers in [('ambient_bound', ambient_windows, estimates),
                                         ('score_threshold', score_windows, values)]:
                rows.extend(dict(temperature_c=temperature, window_s=d, role=role, cycle=cycle,
                                 onset_s=onset, value=number, bound_c=bound, threshold=threshold)
                            for (cycle, onset, _), number in zip(items, numbers))
    return limits, rows, sources
