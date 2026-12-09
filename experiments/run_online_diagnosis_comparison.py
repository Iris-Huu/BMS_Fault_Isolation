"""Supplementary causal detection comparison on the main experiment's onsets."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.protocol import (BIASES, OUTPUT, RESISTANCES, METHODS, PREP, WARMUP, PREROLL)
from src.experiment_data import datasets, standardize
from src.online_detection import traces, events, scale, score
from src.window_diagnosis import configure, segment, windows_for
from src.inject import InjectionOutsideOCVSupport, inject
from src.io import load_panasonic_data
from src.model import simulate
from src.preparation import file_digest
from src.output_paths import working_output


def calibrate_online(pretest):
    fits, thresholds, records = {}, {}, []
    for temp in (0, 10, 25):
        path = ROOT / pretest.loc[(temp, 'Cycle_4')].target_source
        record = dict(temperature_c=temp, cycle='Cycle_4', ambient_source='recorded chamber with setpoint fallback',
                      model_parameters=f'results/week3/preparation/model_v1/{temp}C.json')
        frame = standardize(load_panasonic_data(path, ambient_setpoint_c=temp))
        frame, p, ocv, environment = configure(record, frame, pretest)
        parts = []
        exposure = 0.
        for t, i, a, v, y, states in windows_for(frame, p, ocv):
            init = states[0].copy()
            init[3] = y[0]
            parts.append(traces(t, i, v, y, a, p, ocv, init))
            exposure += (len(t) - WARMUP) / 3600
        fits[temp] = {name: scale(np.concatenate([part[name][WARMUP:] for part in parts]))
                      for name in METHODS}
        thresholds[temp] = {
            name: float(np.nextafter(max(score(name, part[name][WARMUP:], fits[temp][name]).max()
                                         for part in parts), np.inf)) for name in METHODS}
        records.append(dict(temperature_c=temp, cycle='Cycle_4', source=path.relative_to(ROOT).as_posix(),
                            sha256=file_digest(path), exposure_hours=exposure, calibration_alarms=0,
                            fits=fits[temp], thresholds=thresholds[temp], **environment))
    return fits, thresholds, records


def compare(output, input_directory=None):
    output = working_output(output)
    input_directory = working_output(input_directory) if input_directory is not None else output
    main = pd.read_csv(input_directory / 'scores.csv').query("fault == 'healthy'").sort_values('window_s')
    main = main.drop_duplicates(['temperature_c', 'cycle', 'part', 'onset_s'], keep='last')
    pretest = pd.read_csv(PREP / 'pretest_ambient_estimates.csv').set_index(['temperature_c', 'cycle'])
    fits, thresholds, settings = calibrate_online(pretest)
    readings, exposure, skipped = [], [], []
    for record, frame, _ in datasets():
        temp, cycle = record['temperature_c'], record['cycle']
        tests = main[(main.temperature_c == temp) & (main.cycle == cycle)]
        if tests.empty:
            continue
        frame, p, ocv, _ = configure(record, frame, pretest)
        parts = list(windows_for(frame, p, ocv))
        fit, limits = fits[temp], thresholds[temp]
        for part_id, (t, i, a, v, y, states) in enumerate(parts):
            init = states[0].copy()
            init[3] = y[0]
            health = events(traces(t, i, v, y, a, p, ocv, init), fit, limits)
            for name, alarm in health.items():
                exposure.append(dict(temperature_c=temp, cycle=cycle, part=part_id, method=name,
                                     alarms=len(alarm), hours=(len(t) - WARMUP) / 3600, threshold=limits[name]))
        for row in tests.itertuples():
            part = parts[row.part]
            start = int(np.searchsorted(part[0], row.onset_s))
            pre = min(PREROLL, start)
            if pre < WARMUP:
                skipped.append(dict(temperature_c=temp, cycle=cycle, onset_s=row.onset_s,
                                    available_preroll_s=pre))
                continue
            t, i, a, v, y, init = segment(part, start - pre, pre + row.window_s)
            base = simulate(t, i, a, p, ocv, soc0=init[0], polarization0=init[1:3], temperature0=init[3])
            healthy = events(traces(t, i, v, y, a, p, ocv, init), fit, limits)
            for fault, level in [*[('fi', b) for b in BIASES], *[('fisc', r) for r in RESISTANCES]]:
                common = dict(temperature_c=temp, cycle=cycle, onset_s=row.onset_s, part=row.part,
                              horizon_s=row.window_s, preroll_s=pre, fault=fault, level=level)
                magnitude = level / 1000 if fault == 'fi' else 1 / level
                try:
                    im, vm, ym = inject(t, i, v, y, a, p, ocv, init, base, fault, magnitude, float(pre),
                                        require_supported_soc=True)
                except InjectionOutsideOCVSupport as error:
                    for name in METHODS:
                        readings.append(dict(common, method=name, outside_ocv_samples=error.args[0]))
                    continue
                methods = events(traces(t, im, vm, ym, a, p, ocv, init), fit, limits)
                for name, alarm in methods.items():
                    after = alarm[alarm >= pre]
                    control = healthy[name][healthy[name] >= pre]
                    readings.append(dict(common, method=name, pre_onset_alarms=int((alarm < pre).sum()),
                                         detected=bool(len(after)), control_alarm=bool(len(control)),
                                         detected_without_control_alarm=bool(len(after) and not len(control)),
                                         delay_s=float(after[0] - pre) if len(after) else None,
                                         outside_ocv_samples=0))
        print(f'{temp} C {cycle}: online detector comparisons finished', flush=True)
    data = pd.DataFrame(readings)
    exposure = pd.DataFrame(exposure)
    rates = exposure.groupby(['temperature_c', 'cycle', 'method'])[['alarms', 'hours']].sum().reset_index()
    rates['alarms_per_hour'] = rates.alarms / rates.hours
    table = data[data.outside_ocv_samples.eq(0)].groupby(['temperature_c', 'cycle', 'method', 'fault']).agg(
        trials=('detected', 'size'), detected=('detected', 'sum'), control_alarm=('control_alarm', 'sum'),
        detected_without_control_alarm=('detected_without_control_alarm', 'sum'),
        median_delay_s=('delay_s', 'median')).reset_index()
    table = table.merge(rates, on=['temperature_c', 'cycle', 'method'], validate='many_to_one')
    data.to_csv(output / 'online_detection_trials.csv', index=False)
    exposure.to_csv(output / 'online_healthy_exposure.csv', index=False)
    rates.to_csv(output / 'online_false_alarms.csv', index=False)
    table.to_csv(output / 'online_baseline_comparison.csv', index=False)
    pd.DataFrame(skipped, columns=['temperature_c', 'cycle', 'onset_s', 'available_preroll_s']).to_csv(
        output / 'online_unsupported_starts.csv', index=False)
    (output / 'online_settings.json').write_text(json.dumps(dict(
        warmup_s=WARMUP, maximum_preroll_s=PREROLL, gate='new threshold crossing after onset',
        calibration_rule='one past the largest healthy Cycle 4 score per temperature and method',
        trace_definition='thermal_cusum uses the sign-symmetric MSO1 temperature residual; detection only',
        exposure='one held-out healthy stream per recorded part, score resets at gaps',
        records=settings), indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUTPUT,
                        help='run directory containing scores.csv; derived files may be overwritten')
    parser.add_argument('--input', type=Path, default=None,
                        help='read main scores from another directory; default is --output')
    args = parser.parse_args()
    compare(args.output, input_directory=args.input)
