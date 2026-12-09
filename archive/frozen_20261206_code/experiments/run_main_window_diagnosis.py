"""Reproduce the main MSO1 injection experiment and its matched Week 3 predictions."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.ndimage import maximum_filter1d, minimum_filter1d

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from experiments.run_week3 import AMBIENT, THRESHOLD, datasets, noise_factor, standardize
from experiments.run_window_diagnosis import (PREP, WINDOWS, calibrate, configure, eligible,
                                                feature, segment, windows_for)
from src.diagnoser import thermal_window_glr
from src.distinguishability import profile, short_boundary, whiten, window_signatures
from src.io import load_panasonic_data
from src.model import simulate
from src.preparation import file_digest

OUTPUT = ROOT / 'results/window_diagnosis/main'
SEED = 20261206
REPEATS = 20
RESISTANCES = (10, 30, 100, 300, 1000)
BIASES = (-100, -50, -25, -10, 10, 25, 50, 100)
KEY = ['temperature_c', 'cycle', 'window_s']


def rest_blocks(parts):
    blocks = []
    for part_idx, (time, current, *_) in enumerate(parts):
        cuts = np.flatnonzero(np.diff(np.r_[False, abs(current) <= .05, False]))
        blocks.extend((part_idx, first, stop) for first, stop in zip(cuts[::2], cuts[1::2]))
    return sorted(blocks, key=lambda span: parts[span[0]][0][span[1]])


def supported_starts(part, first, stop, duration, p, ocv):
    if stop - first <= duration:
        return np.array([], dtype=int)
    starts = np.arange(first, stop - duration)
    soc = part[-1][:, 0]
    # A conservative enrollment margin for the strongest short, assuming V <= 5 V.
    # Every nonlinear injection is also checked against the OCV bounds after simulation.
    margin = 5 * duration / (RESISTANCES[0] * 3600 * p['Q_Ah'])
    stop_points = starts + duration
    minimum = minimum_filter1d(soc, duration + 1, origin=duration // 2)[stop_points]
    maximum = maximum_filter1d(soc, duration + 1, origin=duration // 2)[stop_points]
    return starts[(minimum >= ocv.soc.iloc[0] + margin) &
                  (maximum <= ocv.soc.iloc[-1] + 1e-8)]


def reserve_long_calibration(trise, p, ocv, limits, calibration, sources):
    blocks = rest_blocks(trise)
    long_blocks = [block for block in blocks if block[2] - block[1] > 3600]
    if len(long_blocks) != 4:
        raise ValueError(f'Unexpected long Trise rest block count: {len(long_blocks)}')
    reserved = [long_blocks[k] for k in (0, 2)]
    ambient_windows = []
    for role, (idx, first, stop) in zip(('ambient_bound', 'score_threshold'), reserved):
        part = trise[idx]
        available = []
        next_start = first
        for start in range(first, stop - 3600):
            if start >= next_start and eligible(part, start, 3600, ocv):
                columns, _ = feature(segment(part, start, 3600), p, ocv, 10, 3600)
                available.append((part[0][start], columns))
                next_start = start + 3601
        sources.append(dict(temperature_c=10, cycle='Trise_pause', role=role,
                            start_s=float(part[0][first]), end_s=float(part[0][stop - 1]),
                            windows=len(available)))
        if role == 'ambient_bound':
            ambient_windows = available
        else:
            score_windows = available
    if not ambient_windows or not score_windows:
        return reserved, (None, None)
    a_values = [abs(float(y @ a / (a @ a))) for _, (y, a, _) in ambient_windows]
    bound = float(np.quantile(a_values, .99, method='higher'))
    scores = [thermal_window_glr(*cols, bound)[0] for _, cols in score_windows]
    threshold = float(np.quantile(scores, .99, method='higher'))
    for role, windows, values in [('ambient_bound', ambient_windows, a_values),
                                   ('score_threshold', score_windows, scores)]:
        calibration.extend(dict(temperature_c=10, window_s=3600, role=role,
                                cycle='Trise_pause', onset_s=t, value=value,
                                bound_c=bound, threshold=threshold, evaluation_cycle='Trise_pause')
                           for (t, _), value in zip(windows, values))
    return reserved, (bound, threshold)


def driving_long_calibration(limits, calibration, sources, pretest):
    bound, _ = limits.get((10, 3600), (None, None))
    if bound is None:
        return
    path, = [p for p in (ROOT / 'data/raw/Panasonic_18650PF/10degC/Drive Cycles').glob('*.mat')
             if ' 10degC_LA92_Pan' in p.name]
    record = dict(temperature_c=10, cycle='LA92', ambient_source='recorded chamber with setpoint fallback',
                  model_parameters='results/week3/preparation/model_v1/10C.json')
    frame = standardize(load_panasonic_data(path, ambient_setpoint_c=10))
    frame, p, ocv, environment = configure(record, frame, pretest)
    samples = []
    for part in windows_for(frame, p, ocv):
        next_start = 0
        for start in range(len(part[0]) - 3600):
            if start >= next_start and eligible(part, start, 3600, ocv):
                cols, _ = feature(segment(part, start, 3600), p, ocv, 10, 3600)
                samples.append((part[0][start], thermal_window_glr(*cols, bound)[0]))
                next_start = start + 3601
    if not samples:
        return
    threshold = float(np.quantile([value for _, value in samples], .99, method='higher'))
    limits[10, 3600] = bound, threshold
    calibration.extend(dict(temperature_c=10, window_s=3600, role='score_threshold',
                            cycle='LA92', onset_s=t, value=value, bound_c=bound,
                            threshold=threshold, evaluation_cycle='driving')
                       for t, value in samples)
    sources.append(dict(temperature_c=10, cycle='LA92', role='score_threshold',
                        source=path.relative_to(ROOT).as_posix(), sha256=file_digest(path), **environment))


def choose_starts(parts, spans, p, ocv, excluded, rng):
    used = {}
    for duration in reversed(WINDOWS):
        pool = [(idx, int(k)) for idx, first, stop in spans
                for k in supported_starts(parts[idx], first, stop, duration, p, ocv)
                if parts[idx][0][k] not in excluded]
        pool = sorted(set(pool))
        valid = set(pool)
        retained = [pair for pair in used if pair in valid]
        additions = [pair for pair in pool if pair not in used]
        count = min(REPEATS - len(retained), len(additions))
        if count:
            selected = rng.choice(len(additions), count, replace=False)
            for k in selected:
                pair = additions[k]
                used[pair] = len(used)
                retained.append(pair)
        yield duration, retained, len(pool)


def predicted(signatures, temperature, duration):
    stride = 1 if duration == 600 else 5
    factor = noise_factor(temperature, duration, stride, 'cycle3_colored', (0, 1))
    bias, short, ambient = whiten(signatures[stride:duration + 1:stride],
                                  factor, [0, 1], False).T
    boundary, status = short_boundary(bias, short, ambient, 2 * AMBIENT, THRESHOLD)
    return dict(boundary_ohm=boundary, boundary_status=status, **{
        f'D_R{resistance}': profile(short / resistance, bias, ambient, 2 * AMBIENT)[0]
        for resistance in RESISTANCES})


def trial_rows(window, durations, p, ocv, temperature, limits, common):
    t, i, a, v, y, init = window
    signatures, _ = window_signatures(t, i, a, p, ocv, init)
    kw = dict(soc0=init[0], polarization0=init[1:3], temperature0=init[3])
    nominal = simulate(t, i, a, p, ocv, **kw)
    faults = {}
    for resistance in RESISTANCES:
        shot = simulate(t, i, a, p, ocv, **kw, faults={'fisc': 1 / resistance})
        faults[resistance] = (v + (shot.voltage_v - nominal.voltage_v).to_numpy(),
                              y + (shot.temperature_measurement_c - nominal.temperature_measurement_c).to_numpy(),
                              shot.ocv_outside_supported_soc.to_numpy())
    rows, predictions = [], []
    for duration in sorted(durations):
        limit, threshold, provenance = limits[duration]
        take = slice(0, duration + 1)
        base = dict(common, window_s=duration, threshold=threshold, bound_c=limit,
                    bound_source=provenance)
        predictions.append(dict(common, window_s=duration, **predicted(signatures, temperature, duration)))
        cols, residual = feature((t[take], i[take], a[take], v[take], y[take], init),
                                 p, ocv, temperature, duration)
        healthy_fit = thermal_window_glr(*cols, limit)
        healthy_score = healthy_fit[0]
        healthy_isc = None if threshold is None else healthy_score > threshold
        for fault, level in [('healthy', 0), *[('fi', b) for b in BIASES],
                             *[('fisc', r) for r in RESISTANCES]]:
            row = dict(base, fault=fault, level=level, healthy_score=healthy_score,
                       healthy_isc=healthy_isc, healthy_mean_c=float(residual[1:].mean()),
                       healthy_end_c=float(residual[-1]))
            if fault == 'fisc':
                vm, ym, outside = faults[level]
                bad = int(outside[take].sum())
                if bad:
                    rows.append(dict(row, decision='outside_ocv', outside_ocv_samples=bad))
                    continue
                cols, dy = feature((t[take], i[take], a[take], vm[take], ym[take], init),
                                   p, ocv, temperature, duration)
                fit = thermal_window_glr(*cols, limit)
            else:
                # A current-reading-only perturbation leaves all MSO1 inputs identical.
                dy, fit = residual, healthy_fit
            score, a0, a1, g = fit
            isc = None if threshold is None else score > threshold
            label = 'uncalibrated' if isc is None else ('fisc' if isc else
                    ('no_isc' if fault == 'healthy' else 'fi_if_fault_known'))
            rows.append(dict(row, score=score, delta_score=score - healthy_score,
                             decision=label, h0_offset_c=a0, h1_offset_c=a1, fitted_conductance_s=g,
                             mso1_mean_c=float(dy[1:].mean()), mso1_end_c=float(dy[-1]),
                             outside_ocv_samples=0))
    return rows, predictions


def run(output):
    output.mkdir(parents=True, exist_ok=True)
    pretest = pd.read_csv(PREP / 'pretest_ambient_estimates.csv').set_index(['temperature_c', 'cycle'])
    limits, calibration, sources = calibrate(pretest)
    driving_long_calibration(limits, calibration, sources, pretest)
    pilot = pd.read_csv(ROOT / 'results/window_diagnosis/pilot/window_support.csv')
    all_rows, predictions, support = [], [], []
    for record, frame, _ in datasets():
        temperature, cycle = record['temperature_c'], record['cycle']
        if cycle not in ('UDDS', 'US06', 'Trise_pause'):
            continue
        frame, p, ocv, environment = configure(record, frame, pretest)
        parts = list(windows_for(frame, p, ocv))
        reserved, trise_limit = [], (None, None)
        if cycle == 'Trise_pause':
            reserved, trise_limit = reserve_long_calibration(parts, p, ocv, limits, calibration, sources)
            spans = [s for s in rest_blocks(parts) if s not in reserved]
        else:
            spans = []
            for part_idx, (_, current, *_) in enumerate(parts):
                active = np.flatnonzero(abs(current) > .05)
                if len(active):
                    spans.append((part_idx, int(active[0]), int(active[-1] + 1)))
        exclusions = set(pilot[(pilot.cycle == cycle) & (pilot.temperature_c == temperature)].onset_s)
        rng = np.random.default_rng(np.random.SeedSequence([SEED, temperature,
                                    ('UDDS', 'US06', 'Trise_pause').index(cycle)]))
        choices = {}
        window_limits = {}
        for duration, pairs, eligible_count in choose_starts(parts, spans, p, ocv, exclusions, rng):
            bound, threshold = limits.get((temperature, duration), (None, None))
            provenance = 'Cycle_1_2_and_Cycle_4'
            if duration == 3600:
                if cycle == 'Trise_pause':
                    bound, threshold = trise_limit
                    provenance = 'reserved_Trise_rest_blocks'
                else:
                    provenance = 'Cycle_2_and_LA92'
            if bound is None:
                bound, _ = limits[temperature, 1800]
                provenance = '1800s_bound_for_exploration'
            window_limits[duration] = bound, threshold, provenance
            support.append(dict(temperature_c=temperature, cycle=cycle, window_s=duration,
                                eligible_onsets=eligible_count, enrolled=len(pairs),
                                calibrated=threshold is not None, bound_c=bound, threshold=threshold,
                                bound_source=provenance))
            for pair in pairs:
                choices.setdefault(pair, []).append(duration)
        print(f'{temperature} C {cycle}: {len(choices)} distinct onsets', flush=True)
        for trial, ((part_idx, start), durations) in enumerate(choices.items()):
            part = parts[part_idx]
            common = dict(temperature_c=temperature, cycle=cycle, trial=trial,
                          onset_s=part[0][start], part=part_idx)
            rows, pred = trial_rows(segment(part, start, max(durations)), durations,
                                    p, ocv, temperature, window_limits, common)
            all_rows.extend(rows)
            predictions.extend(pred)
        sources.append(dict(temperature_c=temperature, cycle=cycle, role='evaluation',
                            source=record['source'], sha256=record['source_sha256'], **environment))
    for name, rows in [('scores', all_rows), ('predictions', predictions),
                       ('coverage', support), ('calibration_windows', calibration)]:
        pd.DataFrame(rows).to_csv(output / f'{name}.csv', index=False)
    (output / 'settings.json').write_text(json.dumps(dict(
        seed=SEED, repeats=REPEATS, resistances_ohm=RESISTANCES, biases_ma=BIASES, windows_s=WINDOWS,
        repeat_definition='unique one-second onset, nested durations where possible, fixed source cells',
        enrollment='random without replacement; exact pilot onsets excluded; all faults share starts',
        nominal_max_gap_s=2, optimization='common longest-window simulation cropped to each duration',
        prediction='Week 3 Eq. (7), matched starts, V+T, worst rival offset, 0.70 C relative ambient',
        prediction_kl_threshold=THRESHOLD, empirical_target=.9, sources=sources,
        model_sha256={k: file_digest(PREP / f'model_v1/{k}C.json') for k in (0, 10, 25)},
        covariance_sha256={k: file_digest(PREP / f'noise/{k}C/cycle3_colored_autocovariance.npz')
                           for k in (0, 10, 25)}), indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUTPUT)
    parser.add_argument('--paper', action='store_true',
                        help='also audit the experiment, render figures and compare online baselines')
    args = parser.parse_args()
    run(args.output)
    if args.paper:
        from experiments.summarize_window_diagnosis import summarize
        from experiments.run_online_diagnosis_comparison import compare
        summarize(args.output)
        compare(args.output)
