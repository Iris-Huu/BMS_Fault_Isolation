"""Run and archive the Week 4 checkpoint and Week 5 injection matrix."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from experiments.run_week3 import INPUTS, STATES, datasets, read_records
from src.diagnoser import alarms, cusum, residuals, trailing_mean
from src.inject import inject
from src.model import simulate

OUTPUT = ROOT / 'results/week5'
FAULTS = {'fi': [-.1, -.05, -.025, -.01, .01, .025, .05, .1],
          'fisc': [1 / r for r in (10, 30, 100, 300, 1000)],
          'fv': [-.020, -.010, -.005, .005, .010, .020],
          'fT': [-2., -1., 1., 2.],
          'fQ': [.05, .10, .20], 'fR': [.20, .50, 1.]}
METHODS = ['thermal_cusum', 'raw_voltage', 'voltage_soc_ekf', 'voltage_only']


def nominal(time, current, ambient, params, ocv, initial):
    return simulate(time, current, ambient, params, ocv, soc0=initial[0],
                    polarization0=initial[1:3], temperature0=initial[3])


def grid_parts(frame):
    frame = frame.rename(columns={'Voltage': 'measured_voltage_v'})
    time = frame.time_s.to_numpy()
    cuts = np.r_[0, np.flatnonzero(np.diff(time) > 2.) + 1, len(time)]
    columns = [*INPUTS[1:], 'measured_voltage_v', 'measured_temperature_c']
    for left, right in zip(cuts[:-1], cuts[1:]):
        if time[right-1] - time[left] < 120:
            continue
        grid = np.arange(np.ceil(time[left]), np.floor(time[right-1]) + 1)
        yield (grid, *(np.interp(grid, time[left:right], frame[col].to_numpy()[left:right])
                       for col in columns))


def parameters(record):
    model = read_records(ROOT / record['model_parameters'])
    p = dict(model['parameters'], exact_parameter_lookup=True)
    if record['cycle'] == 'Trise_pause':
        p['effective_ambient_offset_c'] = 0.
    return p, pd.read_csv(ROOT / model['base_ocv_file'])


def scale(values):
    center = np.median(values)
    return float(center), float(max(1.4826 * np.median(abs(values - center)), 1e-7))


def signals(time, current, voltage, temp, ambient, p, ocv, initial, voltage_noise):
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
    return dict(thermal_cusum=rv, voltage_only=rv, raw_voltage=voltage,
                voltage_soc_ekf=innovation), np.column_stack([r1, r2])


def score(name, values, calibration):
    return (abs(values - calibration[0]) / calibration[1] if name == 'raw_voltage'
            else cusum(values, *calibration))


def calibration(frame, p, ocv):
    parts = []
    for t, i, a, v, temp in grid_parts(frame):
        parts.append(signals(t, i, v, temp, a, p, ocv, [1., 0., 0., temp[0]], .02))
    fits = {name: scale(np.concatenate([s[name][60:] for s, _ in parts])) for name in METHODS}
    # Select a threshold with no crossings in the calibration exposure.
    limits = {name: float(np.nextafter(max(score(name, s[name][60:], fits[name]).max()
                                          for s, _ in parts), np.inf)) for name in METHODS}
    thermal = [scale(np.concatenate([trailing_mean(h[:, k], 300)[299:] for _, h in parts
                                    if len(h) >= 300])) for k in (0, 1)]
    return fits, limits, thermal


def detect(t, traces, heat, fit, thresholds, thermal, onset):
    results = {}
    for name in METHODS:
        event = alarms(score(name, traces[name][60:], fit[name]), thresholds[name]) + 60
        after = event[t[event] >= onset]
        classification = 'no_alarm'
        delay = np.nan
        if len(after):
            delay = t[after[0]] - onset
            classification = 'unclassified'
            if name == 'thermal_cusum':
                # Allow five minutes of causal post-alarm evidence.
                stop = min(after[0] + 300, len(t))
                if stop - after[0] == 300:
                    avg = heat[after[0]:stop].mean(axis=0)
                    z = abs((avg - np.array(thermal)[:, 0]) / np.array(thermal)[:, 1])
                    classification = 'fisc' if z[0] > z[1] else 'fi'
        results[name] = (len(event), int(sum(t[event] < onset)), delay, classification)
    return results


def run(output, repeats, checkpoint, only_temperature, seed, cycles):
    output.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    manifest = read_records(ROOT / 'results/week3/preparation/input_interface.json')
    noise = {}
    for r in manifest:
        if r['cycle'] == 'Cycle_3' and r['temperature_c'] in only_temperature:
            noise[r['temperature_c']] = calibration(pd.read_csv(ROOT / r['input_file']), *parameters(r))
    false_alarms, injections = [], []
    for record, frame, _ in datasets():
        temp, cycle = record['temperature_c'], record['cycle']
        if temp not in noise or cycle not in cycles:
            continue
        print(temp, cycle, flush=True)
        p, ocv = parameters(record)
        fit, limits, thermal = noise[temp]
        raw_t, raw_i, raw_a = frame[INPUTS].to_numpy().T
        ref = nominal(raw_t, raw_i, raw_a, p, ocv,
                      [1., 0., 0., frame.measured_temperature_c.iloc[0]])
        parts = list(grid_parts(frame))
        choices = []
        fine_choices = []
        horizon = 3600 if cycle != 'US06' else 600
        warmup = 300
        for part_id, (t, i, a, v, y) in enumerate(parts):
            initial = [float(np.interp(t[0], raw_t, ref[state])) for state in STATES]
            initial[3] = y[0]
            s, h = signals(t, i, v, y, a, p, ocv, initial, .02)
            for name, result in detect(t, s, h, fit, limits, thermal, np.inf).items():
                false_alarms.append(dict(temperature_c=temp, cycle=cycle, method=name,
                                         part=part_id, hours=max(0, t[-1]-t[60])/3600,
                                         alarms=result[0], threshold=limits[name]))
            if cycle == 'Trise_pause':
                rest = abs(i) <= .05
                ends = np.flatnonzero(np.diff(np.r_[False, rest, False]))
                ranges = list(zip(ends[::2], ends[1::2]))
            else:
                active = np.flatnonzero(abs(i) > .05)
                ranges = [(active[0], active[-1]+1)] if len(active) else []
            for first, last in ranges:
                eligible = np.arange(max(first, warmup), last - horizon)
                indices = np.searchsorted(raw_t, t[eligible+horizon])
                valid = ref.soc.to_numpy()[indices] >= ocv.soc.iloc[0]
                fine_choices.extend((part_id, k) for k in eligible[valid])
                coarse = valid & ((eligible - max(first, warmup)) % 30 == 0)
                choices.extend((part_id, k) for k in eligible[coarse])
        if len(choices) < repeats:
            choices = fine_choices
        if not choices:
            continue
        if checkpoint and cycle == 'US06':
            continue
        count = min(repeats, len(choices))
        chosen = rng.choice(len(choices), count, replace=False)
        faults = {'fisc': [.01, 1/300], 'fi': [-.05]} if checkpoint else FAULTS
        faults = {'healthy': [0.], **faults}
        for trial, idx in enumerate(chosen):
            part_id, onset_index = choices[idx]
            arrays = parts[part_id]
            start = onset_index - warmup
            end = onset_index + horizon + 1
            t, i, a, v, y = [x[start:end] for x in arrays]
            onset = t[warmup]
            initial = [float(np.interp(t[0], raw_t, ref[state])) for state in STATES]
            initial[3] = y[0]
            healthy = nominal(t, i, a, p, ocv, initial)
            for fault, amplitudes in faults.items():
                for magnitude in amplitudes:
                    im, vm, ym = ((i, v, y) if fault == 'healthy' else
                                  inject(t, i, v, y, a, p, ocv, initial, healthy,
                                         fault, magnitude, onset))
                    traces, heat = signals(t, im, vm, ym, a, p, ocv, initial, .02)
                    for name, result in detect(t, traces, heat, fit, limits, thermal, onset).items():
                        _, pre, delay, label = result
                        injections.append(dict(temperature_c=temp, cycle=cycle, trial=trial,
                                               onset_s=onset, horizon_s=horizon, fault=fault,
                                               magnitude=magnitude, method=name, pre_onset_alarms=pre,
                                               delay_s=delay, isolation=label))
                    if checkpoint and fault == 'fisc':
                        pd.DataFrame(dict(time_since_onset_s=t-onset, voltage_residual_v=traces['thermal_cusum'],
                                          mso1_temperature_residual_c=heat[:,0],
                                          mso5_temperature_residual_c=heat[:,1])).to_csv(
                            output / f'trace_{temp}C_{cycle}_{round(1/magnitude)}ohm.csv', index=False)
        pd.DataFrame(injections).to_csv(output / 'injections.csv', index=False)
        pd.DataFrame(false_alarms).to_csv(output / 'healthy.csv', index=False)
    (output / 'settings.json').write_text(json.dumps(
        dict(seed=seed, requested_repeats=repeats, calibration='Cycle_3', evaluation=cycles,
             sample_s=1, scoring_warmup_s=60, injection_pre_roll_s=300, isolation_wait_s=300,
             onset_grid='30 s, refined to 1 s if fewer eligible starts than repeats',
             baseline_note='voltage_soc_ekf estimates a SOC correction with frozen RC polarization'), indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--checkpoint', action='store_true')
    parser.add_argument('--repeats', type=int, default=20)
    parser.add_argument('--temperature', type=int, nargs='+', default=[0,10,25])
    parser.add_argument('--cycles', nargs='+', default=['UDDS', 'US06', 'Trise_pause'])
    parser.add_argument('--seed', type=int, default=20261130)
    parser.add_argument('--output', type=Path, default=OUTPUT)
    args = parser.parse_args()
    run(args.output, 1 if args.checkpoint else args.repeats, args.checkpoint, args.temperature, args.seed, args.cycles)
