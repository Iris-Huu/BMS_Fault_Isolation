"""Shared frozen-data loading, parameter access, resampling and covariance factors.

This module never imports experiment entry points or runs an experiment on import.
"""
from functools import lru_cache
import json
import numpy as np
import pandas as pd
from scipy.linalg import cholesky

from src.protocol import ROOT, INPUTS, STATES
from src.distinguishability import colored_covariance
from src.io import load_panasonic_data
from src.model import simulate
from src.preparation import file_digest


def read_records(path):
    return json.loads(path.read_text(encoding='utf-8'))


def rest_segments(t, current):
    rest = np.abs(current) <= .05
    splits = np.r_[0, np.flatnonzero((rest[:-1] != rest[1:]) | (np.diff(t) > 2.)) + 1, len(t)]
    return [(a, b) for a, b in zip(splits[:-1], splits[1:]) if rest[a] and b - a > 1]


def standardize(frame):
    return frame.rename(columns={'Time': 'time_s', 'Current_discharge_positive': INPUTS[1],
                                'Chamber_Temp_degC': INPUTS[2],
                                'Battery_Temp_degC': 'measured_temperature_c'})


@lru_cache(maxsize=16)
def noise_factor(temperature, duration, stride, covariance, channels):
    folder = ROOT / f'results/week3/preparation/noise/{temperature}C'
    if covariance == 'cycle3_colored':
        with np.load(folder / 'cycle3_colored_autocovariance.npz') as source:
            matrix = colored_covariance(source['gamma'], duration // stride, stride, [0, 1])
        if channels == (0,):
            matrix = matrix[::2, ::2]
    else:
        filename = ('sensor_surrogate_covariance.csv' if covariance == 'sensor_white'
                    else 'sensor_and_model_covariance.csv')
        raw = pd.read_csv(folder / filename, index_col=0).to_numpy()
        matrix = raw[np.ix_(np.array(channels) + 1, np.array(channels) + 1)]
    return cholesky(matrix, lower=True, check_finite=True)


def datasets():
    prep = ROOT / 'results/week3/preparation'
    segments = pd.read_csv(prep / 'operating_segments.csv')
    for record in read_records(prep / 'input_interface.json'):
        cycle = record['cycle']
        if cycle not in ['HPPC', 'US06', 'UDDS']:
            continue
        desired = 'zero_terminal_current' if cycle == 'HPPC' else 'driving'
        picked = segments[(segments.temperature_c == record['temperature_c']) &
                          (segments.cycle == cycle) & (segments.kind == desired)]
        path = ROOT / record['input_file']
        if not path.is_file() or file_digest(path) != record['input_sha256']:
            # Raw data can regenerate portable input when Windows-generated CSV hashes differ.
            raw = ROOT / record['source']
            if file_digest(raw) != record['source_sha256']:
                raise ValueError(f'Raw source hash mismatch: {raw}')
            frame = load_panasonic_data(raw, ambient_setpoint_c=record['temperature_c'])
            frame = standardize(frame)
            if len(frame) != record['samples']:
                raise ValueError(f'Prepared row indices no longer match {raw}')
            starts = frame.time_s.to_numpy()[picked.start_row]
            ends = frame.time_s.to_numpy()[picked.stop_row_exclusive - 1]
            if not (np.allclose(starts, picked.start_s, atol=1e-5, rtol=0)
                    and np.allclose(ends, picked.end_s, atol=1e-5, rtol=0)):
                raise ValueError(f'Prepared segment times no longer match {raw}')
        else:
            frame = pd.read_csv(path)
        yield record, frame, list(zip(picked.start_row, picked.stop_row_exclusive))
    path = next((ROOT / 'data/raw/Panasonic_18650PF/10degC Trise with pause').glob('*.mat'))
    frame = standardize(load_panasonic_data(path))
    record = dict(temperature_c=10, cycle='Trise_pause', ambient_source='measured',
                  source=path.relative_to(ROOT).as_posix(), source_sha256=file_digest(path),
                  model_parameters='results/week3/preparation/model_v1/10C.json')
    t, current, _ = frame[INPUTS].to_numpy().T
    yield record, frame, [(a, b) for a, b in rest_segments(t, current) if t[b-1]-t[a] >= 600]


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
