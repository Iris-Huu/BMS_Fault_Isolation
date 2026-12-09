"""PILOT only: historical checkpoint; shared window methods now live in src."""
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from src.experiment_data import datasets, nominal
from src.protocol import PREP, WINDOWS
from src.window_diagnosis import (configure, windows_for, eligible, segment,
                                  feature, temperature_factor, calibrate)
from src.diagnoser import thermal_window_glr, voltage_driven_temperature, whiten_thermal_window
from src.inject import InjectionOutsideOCVSupport, inject
from src.io import load_panasonic_data
from src.preparation import file_digest

OUTPUT = ROOT / 'results/window_diagnosis/pilot'
SEED = 20261130  # Legacy checkpoint selected the onsets; this run reuses them.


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
