"""Run the MSO1 window-diagnosis checkpoint with disjoint healthy calibration."""
from functools import lru_cache
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.linalg import cholesky

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from experiments.run_week3 import INPUTS, STATES, datasets, noise_factor, standardize
from experiments.run_week45 import grid_parts, nominal, parameters
from src.diagnoser import thermal_window_glr, voltage_driven_temperature, whiten_thermal_window
from src.inject import InjectionOutsideOCVSupport, inject
from src.io import load_panasonic_data
from src.preparation import file_digest

PREP = ROOT / 'results/week3/preparation'
OUTPUT = ROOT / 'results/window_diagnosis/pilot'
WINDOWS = (600, 1800, 3600)
SEED = 20261130  # Legacy checkpoint selected the onsets; this run reuses them.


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


def run_pilot():
    pretest = pd.read_csv(PREP / 'pretest_ambient_estimates.csv').set_index(['temperature_c', 'cycle'])
    limits, calibration, sources = calibrate(pretest)
    checkpoints = pd.read_csv(ROOT / 'results/week4/injections.csv').query(
        "fault == 'healthy' and method == 'thermal_cusum'")
    results, support = [], []
    for record, frame, _ in datasets():
        temperature, cycle = record['temperature_c'], record['cycle']
        selected = checkpoints[(checkpoints.temperature_c == temperature) & (checkpoints.cycle == cycle)]
        if selected.empty:
            continue
        if len(selected) != 1:
            raise ValueError(f'Expected one legacy checkpoint for {temperature}, {cycle}')
        onset = selected.onset_s.iloc[0]
        frame, p, ocv, environment = configure(record, frame, pretest)
        candidates = [part for part in windows_for(frame, p, ocv) if part[0][0] <= onset <= part[0][-1]]
        part, = candidates
        start = int(np.searchsorted(part[0], onset))
        if part[0][start] != onset:
            raise ValueError(f'Checkpoint onset is off grid: {onset}')
        tests = [('healthy', 0.), ('fisc', 100), ('fisc', 300), ('fi', -.05)]
        if (temperature, cycle) == (25, 'UDDS'):
            tests += [('fisc', 10), ('fisc', 1000)]
        for d in WINDOWS:
            supported = eligible(part, start, d, ocv)
            bound, threshold = limits.get((temperature, d), (None, None))
            calibrated = threshold is not None
            if bound is None and (temperature, 1800) in limits:
                bound = limits[temperature, 1800][0]
                bound_source = '1800s_exploratory'
            else:
                bound_source = f'{d}s'
            support.append(dict(temperature_c=temperature, cycle=cycle, onset_s=onset, window_s=d,
                                supported=supported, calibrated=calibrated,
                                continuous_remaining_s=part[0][-1] - onset))
            if not supported or bound is None:
                continue
            t, i, a, v, y, initial = segment(part, start, d)
            if cycle == 'Trise_pause' and np.any(abs(i) > .05):
                raise ValueError(f'Trise checkpoint is outside rest at {onset:g} s')
            baseline = nominal(t, i, a, p, ocv, initial)
            pair = f'{temperature}_{cycle}_{onset:g}_{d}'
            for fault, level in tests:
                row = dict(pair=pair, temperature_c=temperature, cycle=cycle, onset_s=onset,
                           window_s=d, fault=fault, resistance_ohm=level if fault == 'fisc' else None,
                           bias_ma=1000 * level if fault == 'fi' else None, threshold=threshold,
                           bound_c=bound, bound_source=bound_source, **environment)
                if fault == 'healthy':
                    im, vm, ym = i, v, y
                else:
                    magnitude = 1 / level if fault == 'fisc' else level
                    try:
                        im, vm, ym = inject(t, i, v, y, a, p, ocv, initial, baseline, fault,
                                            magnitude, 0., require_supported_soc=True)
                    except InjectionOutsideOCVSupport as error:
                        results.append(dict(row, healthy_score=healthy_score,
                                            decision='unsupported_fault_soc',
                                            outside_ocv_samples=error.args[0]))
                        continue
                columns, residual = feature((t, im, a, vm, ym, initial), p, ocv, temperature, d)
                score, a0, a1, leak = thermal_window_glr(*columns, bound)
                if fault == 'healthy':
                    healthy_score = score
                if threshold is None:
                    decision = 'uncalibrated'
                elif score > threshold:
                    decision = 'fisc'
                else:
                    decision = 'no_isc' if fault == 'healthy' else 'fi_if_fault_known'
                results.append(dict(row, score=score, healthy_score=healthy_score,
                                    delta_score=score - healthy_score,
                                    h0_offset_c=a0, h1_offset_c=a1, fitted_conductance_s=leak,
                                    mso1_mean_c=float(residual[1:].mean()), mso1_end_c=float(residual[-1]),
                                    decision=decision, outside_ocv_samples=0,
                                    healthy_false_positive=healthy_score > threshold if calibrated else None))

        sources.append(dict(temperature_c=temperature, cycle=cycle, role='evaluation',
                            source=record['source'], sha256=record['source_sha256'], **environment))
    if not results:
        raise ValueError('No supported and calibrated pilot windows')
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for name, table in [('scores', results), ('calibration_windows', calibration), ('window_support', support)]:
        pd.DataFrame(table).to_csv(OUTPUT / f'{name}.csv', index=False)
    settings = dict(legacy_seed=SEED, onsets='fixed Week 4 checkpoint; no new random draw',
                    windows_s=WINDOWS, input_step_s=1, score_steps_s=[1, 5, 5],
                    repeat_definition='distinct onset on a recorded trajectory; one per pilot condition',
                    calibration_quantile=.99, quantile_method='higher',
                    exploratory_long_window='If same-length bound is unavailable, display scores with 1800 s bound and no decision',
                    max_grid_gap_s=2, init='reference SOC and RC state, measured cell temperature at window onset',
                    model_sha256={temperature: file_digest(PREP / f'model_v1/{temperature}C.json')
                                  for temperature in (0, 10, 25)},
                    calibration_roles='Cycle 1/2 bound (25C skips Cycle 1); Cycle 4 threshold; Cycle 3 covariance',
                    covariance_sha256={temperature: file_digest(
                        PREP / f'noise/{temperature}C/cycle3_colored_autocovariance.npz')
                        for temperature in (0, 10, 25)}, sources=sources)
    (OUTPUT / 'settings.json').write_text(json.dumps(settings, indent=2) + '\n')


if __name__ == '__main__':
    run_pilot()
