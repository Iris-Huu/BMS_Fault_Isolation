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
from src.protocol import (PREP, WINDOWS, AMBIENT, THRESHOLD, OUTPUT, SEED,
                          REPEATS, RESISTANCES, BIASES, KEY)
from src.experiment_data import datasets, noise_factor, standardize
from src.window_diagnosis import (calibrate, configure, eligible, feature, segment, windows_for,
                                  calibrate_healthy_features)
from src.diagnoser import thermal_window_glr, thermal_glr_projections
from src.distinguishability import profile, short_boundary, whiten, window_signatures
from src.io import load_panasonic_data
from src.model import simulate
from src.preparation import file_digest
from src.output_paths import prepare_output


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
    healthy_windows = []
    for block, (idx, first, stop) in enumerate(reserved):
        part = trise[idx]
        available = []
        for start in range(first, stop - 3600, 60):
            if eligible(part, start, 3600, ocv):
                columns, _ = feature(segment(part, start, 3600), p, ocv, 10, 3600)
                available.append((block, part[0][start], columns))
        healthy_windows.extend(available)
        sources.append(dict(temperature_c=10, cycle='Trise_pause', role='healthy_calibration',
                            start_s=float(part[0][first]), end_s=float(part[0][stop - 1]),
                            windows=len(available), stride_s=60, block=block))
    if not healthy_windows:
        return reserved, (None, None)
    bound, threshold, offsets, scores, details = calibrate_healthy_features(
        [cols for _, _, cols in healthy_windows])
    sources.append(dict(temperature_c=10, cycle='Trise_pause', role='calibration_rule', **details))
    for (block, onset, _), offset, score in zip(healthy_windows, offsets, scores):
        calibration.append(dict(temperature_c=10, window_s=3600,
                                role='healthy_bound_and_threshold', cycle='Trise_pause',
                                block=block, onset_s=onset, value=score, fitted_offset_c=offset,
                                bound_c=bound, threshold=threshold,
                                evaluation_cycle='Trise_pause'))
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


def matched_prediction(columns, limit, threshold, common):
    """Eq.(7) on the actual MSO1 statistic, and power of its calibrated GLR.

    Original V+T predictions are kept separately as reference, not substituted
    for this temperature-residual experiment. Gaussian paired power uses common
    noise in fault/control and the worst ambient on a declared three-point grid.
    """
    _, ambient, short = columns
    zero = np.zeros_like(short)
    boundary, state = short_boundary(zero, short, ambient, 2 * limit, THRESHOLD)
    result = dict(boundary_ohm=boundary, boundary_status=state,
                  prediction_relative_ambient_c=2 * limit)
    basis = np.column_stack((ambient, short))
    gram = basis.T @ basis
    values, vectors = np.linalg.eigh(gram)
    root = vectors * np.sqrt(np.maximum(values, 0.))
    rng = np.random.default_rng(np.random.SeedSequence(
        [SEED, temperature_id(common), int(common['onset_s']), len(short)]))
    noise = rng.standard_normal((8192, 2)) @ root.T
    for resistance in RESISTANCES:
        result[f'D_R{resistance}'] = profile(short / resistance, zero, ambient, 2 * limit)[0]
        if threshold is None:
            result[f'paired_power_R{resistance}'] = np.nan
            continue
        powers = []
        for offset in (-limit, 0., limit):
            healthy = noise + offset * gram[0]
            fault = healthy + gram[1] / resistance
            powers.append(np.mean((thermal_glr_projections(fault, gram, limit) > threshold)
                                  & (thermal_glr_projections(healthy, gram, limit) <= threshold)))
        result[f'paired_power_R{resistance}'] = min(powers)
    return result


def temperature_id(common):
    return int(common['temperature_c'])


def trial_rows(window, durations, p, ocv, temperature, limits, common,
               resistances=RESISTANCES):
    t, i, a, v, y, init = window
    signatures, _ = window_signatures(t, i, a, p, ocv, init)
    kw = dict(soc0=init[0], polarization0=init[1:3], temperature0=init[3])
    nominal = simulate(t, i, a, p, ocv, **kw)
    faults = {}
    for resistance in resistances:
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
        cols, residual = feature((t[take], i[take], a[take], v[take], y[take], init),
                                 p, ocv, temperature, duration)
        reference = predicted(signatures, temperature, duration)
        predictions.append(dict(common, window_s=duration,
            **matched_prediction(cols, limit, threshold, common),
            **{'week3_reference_' + name: value for name, value in reference.items()}))
        healthy_fit = thermal_window_glr(*cols, limit)
        healthy_score = healthy_fit[0]
        healthy_isc = None if threshold is None else healthy_score > threshold
        for fault, level in [('healthy', 0), *[('fi', b) for b in BIASES],
                             *[('fisc', r) for r in resistances]]:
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


def run(output, pilot=False):
    output = prepare_output(output)
    pretest = pd.read_csv(PREP / 'pretest_ambient_estimates.csv').set_index(['temperature_c', 'cycle'])
    limits, calibration, sources = calibrate(pretest)
    driving_long_calibration(limits, calibration, sources, pretest)
    pilot_exclusions = pd.read_csv(ROOT / 'results/window_diagnosis/pilot/window_support.csv')
    all_rows, predictions, support = [], [], []
    for record, frame, _ in datasets():
        temperature, cycle = record['temperature_c'], record['cycle']
        if cycle not in (('UDDS', 'Trise_pause') if pilot else ('UDDS', 'US06', 'Trise_pause')):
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
        exclusions = set(pilot_exclusions[(pilot_exclusions.cycle == cycle) &
                                          (pilot_exclusions.temperature_c == temperature)].onset_s)
        rng = np.random.default_rng(np.random.SeedSequence([SEED, temperature,
                                    ('UDDS', 'US06', 'Trise_pause').index(cycle)]))
        choices = {}
        window_limits = {}
        for duration, pairs, eligible_count in choose_starts(parts, spans, p, ocv, exclusions, rng):
            if pilot and (duration == 600 or (cycle == 'Trise_pause' and duration != 3600)):
                continue
            bound, threshold = limits.get((temperature, duration), (None, None))
            provenance = 'Cycle_1_2_and_Cycle_4'
            if duration == 3600:
                if cycle == 'Trise_pause':
                    bound, threshold = trise_limit
                    provenance = 'reserved_Trise_blocks_1_3_dense_healthy_and_fitted_null'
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
                                    p, ocv, temperature, window_limits, common,
                                    resistances=(100, 300) if pilot else RESISTANCES)
            all_rows.extend(rows)
            predictions.extend(pred)
        sources.append(dict(temperature_c=temperature, cycle=cycle, role='evaluation',
                            source=record['source'], sha256=record['source_sha256'], **environment))
    for name, rows in [('scores', all_rows), ('predictions', predictions),
                       ('coverage', support), ('calibration_windows', calibration)]:
        pd.DataFrame(rows).to_csv(output / f'{name}.csv', index=False)
    (output / 'settings.json').write_text(json.dumps(dict(
        seed=SEED, repeats=REPEATS, resistances_ohm=(100, 300) if pilot else RESISTANCES,
        biases_ma=BIASES, windows_s=(1800, 3600) if pilot else WINDOWS,
        phase='focused_review_before_full_run' if pilot else 'full',
        repeat_definition='unique one-second onset, nested durations where possible, fixed source cells',
        enrollment='random without replacement; exact pilot onsets excluded; all faults share starts',
        nominal_max_gap_s=2, optimization='common longest-window simulation cropped to each duration',
        prediction='MSO1 temperature marginal of Cycle3 colored covariance; Eq.(7) with relative ambient 2*calibrated Delta_a; original V+T/0.70C kept only as reference',
        gaussian_power='8192 draws in sufficient projection space; actual calibrated GLR; shared noise fault/control; worst offset on {-Delta_a,0,+Delta_a}, not a continuous worst-case proof',
        prediction_kl_threshold=THRESHOLD, empirical_target=.9, sources=sources,
        model_sha256={k: file_digest(PREP / f'model_v1/{k}C.json') for k in (0, 10, 25)},
        covariance_sha256={k: file_digest(PREP / f'noise/{k}C/cycle3_colored_autocovariance.npz')
                           for k in (0, 10, 25)}), indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUTPUT,
                        help='output directory; existing generated files may be overwritten')
    parser.add_argument('--paper', action='store_true',
                        help='also audit the experiment, render figures and compare online baselines')
    parser.add_argument('--pilot', action='store_true',
                        help='only Trise 3600s and UDDS 1800/3600s, R100/R300, biases and controls')
    args = parser.parse_args()
    if args.pilot and (args.paper or args.output.resolve() == OUTPUT.resolve()):
        parser.error('--pilot requires a separate --output and cannot be combined with --paper')
    run(args.output, pilot=args.pilot)
    if args.paper:
        from experiments.summarize_window_diagnosis import summarize
        from experiments.run_online_diagnosis_comparison import compare
        summarize(args.output)
        compare(args.output)
