"""R1/R2: frozen nonoverlap protocol, unified calibration and prior design checks.

Run with the existing bms interpreter from the repository root. Old results and
the frozen model/covariance are never overwritten. No optional R3-R6 runs here.
"""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from experiments.run_main_window_diagnosis import rest_blocks, supported_starts
from src.experiment_data import datasets, standardize
from src.window_diagnosis import configure, eligible, feature, segment, windows_for
from src.diagnoser import thermal_window_glr
from src.io import load_panasonic_data
from src.model import simulate
from src.preparation import file_digest
from src.protocol import PREP, WINDOWS, BIASES
from src.revision_validation import (nonoverlapping_starts, fixed_bound_calibration,
                                     design_rule, interval)

SEED = 20261208
RESISTANCES = (10, 30, 50, 70, 100, 150, 200, 300, 1000)
BOUNDS = (.2, .35, .5)


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, default=str) + '\n')


def calibration_starts(parts, spans, duration, ocv):
    """Deterministic first eligible closed windows, no overlap within a record."""
    starts = []
    for idx, first, stop in spans:
        start = first
        while start+duration < stop:
            if eligible(parts[idx], start, duration, ocv):
                starts.append((idx, start))
                start += duration+1
            else:
                start += 1
    return starts


def common(record, role, part, start, duration):
    return dict(temperature_c=int(record['temperature_c']), cycle=record['cycle'],
        source=record['source'], role=role, part=part, onset_s=float(start),
        end_s=float(start+duration), window_s=duration,
        domain='rest' if record['cycle'] == 'Trise_pause' else 'driving')


def gather_calibration(pretest):
    pools, manifest, sources = {}, [], []
    # Cycle4 was already a healthy-only calibration source in the old protocol.
    # LA92 is a distinct, predeclared holdout from model-v1/US06/UDDS; no other
    # driving source is admitted based on whether its results look favorable.
    for temperature in (0, 10, 25):
        cycle4 = pretest.loc[(temperature, 'Cycle_4')]
        root = ROOT / Path(cycle4.target_source).parent
        la92 = sorted(root.glob(f'* {temperature}degC_LA92_Pan18650PF.mat'))
        paths = [('Cycle_4', ROOT / cycle4.target_source)] + [('LA92', p) for p in la92]
        for cycle, path in paths:
            record = dict(temperature_c=temperature, cycle=cycle,
                source=path.relative_to(ROOT).as_posix(),
                ambient_source='recorded chamber with setpoint fallback',
                model_parameters=f'results/week3/preparation/model_v1/{temperature}C.json')
            frame = standardize(load_panasonic_data(path, ambient_setpoint_c=temperature))
            # LA92 pretest proxies are not available in the frozen pretest table.
            # At 25C use recorded setpoint + frozen model offset, explicitly logged.
            if temperature == 25 and cycle == 'LA92':
                from src.experiment_data import parameters
                p, ocv = parameters(record)
                environment = dict(ambient_source='recorded setpoint plus frozen model offset',
                                   frozen_offset_c=p.get('effective_ambient_offset_c', 0.))
            else:
                frame, p, ocv, environment = configure(record, frame, pretest)
            parts = list(windows_for(frame, p, ocv))
            spans = [(idx, 0, len(part[0])) for idx, part in enumerate(parts)]
            for duration in WINDOWS:
                for idx, start in calibration_starts(parts, spans, duration, ocv):
                    window = segment(parts[idx], start, duration)
                    cols, _ = feature(window, p, ocv, temperature, duration)
                    meta = common(record, 'healthy_calibration', idx, parts[idx][0][start], duration)
                    pools.setdefault((temperature, 'driving', duration), []).append((meta, cols))
                    manifest.append(meta)
            sources.append(dict(record, sha256=file_digest(path), **environment))
            print(f'Calibration loaded: {temperature}C {cycle}', flush=True)
    return pools, manifest, sources


def calibrate_pool(key, items, output, rows):
    temperature, domain, duration = key
    results = {}
    for bound_idx, bound in enumerate(BOUNDS):
        threshold, details, summary = fixed_bound_calibration([c for _, c in items], bound,
            SEED+temperature*100+duration+bound_idx*10000+(domain == 'rest')*100000)
        results[bound] = threshold
        for (meta, _), detail in zip(items, details):
            rows.append(dict(meta, bound_c=bound, threshold=threshold, **detail))
        output.append(dict(temperature_c=temperature, domain=domain, window_s=duration,
            bound_c=bound, threshold=threshold, calibrated=threshold is not None,
            **(summary or dict(healthy_windows=0))))
    return results


def evaluate_window(window, record, meta, p, ocv, limits):
    t, current, ambient_input, voltage, measured, initial = window
    duration = meta['window_s']
    temperature = meta['temperature_c']
    columns, residual = feature(window, p, ocv, temperature, duration)
    target, ambient, short = columns
    base = simulate(t, current, ambient_input, p, ocv, soc0=initial[0],
                    polarization0=initial[1:3], temperature0=initial[3])
    shots = {}
    for resistance in RESISTANCES:
        fault = simulate(t, current, ambient_input, p, ocv, soc0=initial[0],
            polarization0=initial[1:3], temperature0=initial[3], faults={'fisc': 1/resistance})
        vm = voltage + (fault.voltage_v-base.voltage_v).to_numpy()
        ym = measured + (fault.temperature_c-base.temperature_c).to_numpy()
        cols, _ = feature((t, current, ambient_input, vm, ym, initial), p, ocv, temperature, duration)
        shots[resistance] = (cols, int(fault.ocv_outside_supported_soc.sum()))
    scores, predictions = [], []
    for bound, threshold in limits.items():
        prior = design_rule(voltage, p, columns, bound, threshold)
        predictions.append(dict(meta, bound_c=bound, threshold=threshold, **prior))
        for scenario in ('benign', 'stress'):
            # This is the explicitly specified additive temperature stress, not
            # a new physical ambient integration. Apply the same stress to the
            # matched healthy control as well, and retain the original control.
            shift = 0. if scenario == 'benign' else -bound
            healthy_target = target + shift*ambient
            healthy_fit = thermal_window_glr(healthy_target, ambient, short, bound)
            h_alarm = healthy_fit[0] > threshold if threshold is not None else None
            for kind, level in [('healthy', 0), *[('fi', b) for b in BIASES],
                                *[('fisc', r) for r in RESISTANCES]]:
                if kind == 'fisc':
                    (ft, fa, fs), outside = shots[level]
                    # The ambient response is invariant to voltage. For the
                    # actual detector the short template follows injected vm.
                    fit = thermal_window_glr(ft+shift*fa, fa, fs, bound)
                else:
                    # Reading-only bias leaves MSO1's complete input identical;
                    # copying is an algebraic identity, not simulated accuracy.
                    outside, fit = 0, healthy_fit
                score, a0, a1, g = fit
                valid = outside == 0 and threshold is not None
                alarm = bool(score > threshold) if valid else None
                canonical = (prior['benign_boundary_ohm'] if scenario == 'benign'
                             else prior['canonical_worst_boundary_ohm'])
                adjusted = (prior['benign_boundary_ohm'] if scenario == 'benign'
                            else prior['background_stress_boundary_ohm'])
                predicted = bool(level < canonical) if kind == 'fisc' and valid else None
                adjusted_pred = bool(level < adjusted) if kind == 'fisc' and valid else None
                scores.append(dict(meta, bound_c=bound, scenario=scenario, fault=kind, level=level,
                    threshold=threshold, score=score, valid=valid, outside_ocv_samples=outside,
                    isc_alarm=alarm, healthy_alarm=h_alarm, healthy_score=healthy_fit[0],
                    original_healthy_score=thermal_window_glr(*columns, bound)[0],
                    paired_identification=bool(alarm and not h_alarm) if valid and kind == 'fisc' else None,
                    h0_offset_c=a0, h1_offset_c=a1, fitted_conductance_s=g,
                    healthy_residual_mean_c=float(residual[1:].mean()),
                    predicted_isc=predicted, prior_boundary_ohm=canonical,
                    prediction_agrees=bool(alarm == predicted) if predicted is not None else None,
                    background_adjusted_predicted_isc=adjusted_pred,
                    background_adjusted_agrees=bool(alarm == adjusted_pred) if adjusted_pred is not None else None,
                    **prior))
    return scores, predictions


def summarize(output):
    scores = pd.read_csv(output/'scores.csv')
    valid = scores[scores.valid].copy()
    summaries = []
    # Keep resistance bins and bounds separate. Pool source windows only across
    # temperature/cycle, at a common duration and declared scenario.
    for keys, group in valid[valid.fault == 'fisc'].groupby(['window_s','bound_c','scenario','level']):
        row = dict(zip(['window_s','bound_c','scenario','resistance_ohm'], keys))
        for metric in ('isc_alarm','paired_identification','prediction_agrees','background_adjusted_agrees'):
            k, n = int(group[metric].sum()), len(group)
            low, high = interval(k, n)
            row.update({metric+'_k': k, metric+'_n': n, metric+'_fraction': k/n,
                        metric+'_ci_low': low, metric+'_ci_high': high})
        summaries.append(row)
    pd.DataFrame(summaries).to_csv(output/'performance_by_window.csv', index=False)
    healthy = []
    for keys, group in valid[valid.fault == 'healthy'].groupby(['window_s','bound_c','scenario']):
        k, n = int((~group.isc_alarm.astype(bool)).sum()), len(group)
        low, high = interval(k, n)
        healthy.append(dict(zip(['window_s','bound_c','scenario'], keys), healthy_correct_k=k,
            healthy_n=n, false_isc=n-k, specificity=k/n, ci_low=low, ci_high=high))
    pd.DataFrame(healthy).to_csv(output/'healthy_specificity.csv', index=False)
    agreement = []
    for keys, group in valid[valid.fault == 'fisc'].groupby(['window_s','bound_c','scenario']):
        # Nine amplitudes share each physical background: report both denominators.
        agreement.append(dict(zip(['window_s','bound_c','scenario'], keys),
            agreed=int(group.prediction_agrees.sum()), comparisons=len(group),
            fraction=float(group.prediction_agrees.mean()),
            physical_windows=group[['source','onset_s']].drop_duplicates().shape[0],
            healthy_offset_inside_bound_comparisons=int(group.healthy_offset_inside_bound.sum())))
    pd.DataFrame(agreement).to_csv(output/'prediction_agreement.csv', index=False)
    return scores, valid


def audit(output, manifest, scores):
    overlaps = []
    frame = pd.DataFrame(manifest).drop_duplicates()
    for keys, group in frame.groupby(['source','window_s']):
        group = group.sort_values('onset_s')
        end = -np.inf
        for row in group.itertuples():
            if row.onset_s <= end:
                overlaps.append(dict(source=keys[0], window_s=keys[1], onset_s=row.onset_s))
            end = max(end, row.end_s)
    bias = scores[(scores.fault == 'fi') & scores.valid]
    healthy_key = ['source','onset_s','window_s','bound_c','scenario']
    controls = scores[scores.fault == 'healthy'].set_index(healthy_key).score
    bias_delta = [abs(row.score-controls.loc[tuple(getattr(row,k) for k in healthy_key)])
                  for row in bias.itertuples()]
    result = dict(overlap_violations=overlaps, overlap_check_passed=not overlaps,
        bias_mso1_score_difference_max=max(bias_delta, default=0.),
        scored_rows=len(scores), physical_evaluation_windows=int((frame.role == 'evaluation').sum()),
        note='Nonoverlap is within source and duration, including calibration/evaluation. Durations, fault amplitudes, bounds and stress scenarios reuse data; one cell, not independent-cell replications.')
    dump(output/'audit.json', result)
    if overlaps or result['bias_mso1_score_difference_max'] > 1e-9:
        raise AssertionError(result)
    return result


def run(output):
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    if (output/'settings.json').exists():
        raise ValueError('Choose a new output directory; an existing revision run is never overwritten.')
    pretest = pd.read_csv(PREP/'pretest_ambient_estimates.csv').set_index(['temperature_c','cycle'])
    settings = dict(started_utc=datetime.now(timezone.utc).isoformat(), seed=SEED,
        windows_s=WINDOWS, resistances_ohm=RESISTANCES, biases_ma=BIASES, design_bounds_c=BOUNDS,
        selection='seeded random greedy packing of OCV-supported candidates; within each record and duration, closed windows do not share observations; no cap or result-dependent reseeding',
        calibration='driving: healthy Cycle4 and exact-name LA92; rest: Trise long blocks 1 and 3 reserved for ALL durations; no Cycle3 or evaluation windows used for thresholds',
        calibration_rule='max(nonoverlapping healthy empirical q99, maximum fitted-H0 Gaussian q99), 8192 draws per calibration window, fixed design ambient bounds',
        predictor='kappa=mean(V[:-1]^2)/hA; delta=sqrt(threshold)/norm(whitened ambient response); R*=kappa/(bound-b0+delta); b0 from matched healthy background only',
        stress='subtract bound*(1-exp(-t/tau)) from injected and matched healthy temperatures; canonical worst prior b0=-bound also reported separately from background-aware b0-bound prediction',
        evidence='single-cell measured healthy background plus model differential injection; no end-to-end online isolation; intervals are binomial reference intervals conditional on nonindependent record backgrounds',
        code_sha256={str(path.relative_to(ROOT)):file_digest(path) for path in
            [Path(__file__), ROOT/'src/revision_validation.py', ROOT/'src/model.py', ROOT/'src/diagnoser.py', ROOT/'src/window_diagnosis.py', ROOT/'src/experiment_data.py']},
        model_sha256={str(t):file_digest(PREP/f'model_v1/{t}C.json') for t in (0,10,25)},
        covariance_sha256={str(t):file_digest(PREP/f'noise/{t}C/cycle3_colored_autocovariance.npz') for t in (0,10,25)})
    dump(output/'settings.json', settings)
    pools, manifest, sources = gather_calibration(pretest)
    all_scores, predictions, coverage = [], [], []
    calibration_rows, calibration_summary = [], []
    limits = {}
    # No evaluation outcome is computed until driving calibration is complete.
    for key in [(t,'driving',d) for t in (0,10,25) for d in WINDOWS]:
        limits[key] = calibrate_pool(key, pools.get(key, []), calibration_summary, calibration_rows)
    for record, frame, _ in datasets():
        temperature, cycle = int(record['temperature_c']), record['cycle']
        if cycle not in ('UDDS','US06','Trise_pause'):
            continue
        frame, p, ocv, environment = configure(record, frame, pretest)
        parts = list(windows_for(frame, p, ocv))
        if cycle == 'Trise_pause':
            blocks = rest_blocks(parts)
            long = [b for b in blocks if b[2]-b[1] > 3600]
            if len(long) != 4:
                raise ValueError(f'Unexpected long rest blocks: {long}')
            reserved = [long[k] for k in (0,2)]
            spans = [b for b in blocks if b not in reserved]
            for duration in WINDOWS:
                items = []
                for idx, start in calibration_starts(parts, reserved, duration, ocv):
                    meta = common(record,'healthy_calibration',idx,parts[idx][0][start],duration)
                    cols, _ = feature(segment(parts[idx],start,duration),p,ocv,temperature,duration)
                    items.append((meta,cols))
                    manifest.append(meta)
                key = (temperature,'rest',duration)
                limits[key] = calibrate_pool(key, items, calibration_summary, calibration_rows)
        else:
            spans = []
            for idx, part in enumerate(parts):
                active = np.flatnonzero(abs(part[1]) > .05)
                if len(active):
                    spans.append((idx,int(active[0]),int(active[-1]+1)))
        for duration in WINDOWS:
            candidates = [(idx,int(start)) for idx,first,stop in spans
                for start in supported_starts(parts[idx],first,stop,duration,p,ocv)]
            rng = np.random.default_rng(np.random.SeedSequence([SEED,temperature,duration,
                ('UDDS','US06','Trise_pause').index(cycle)]))
            choices = nonoverlapping_starts(candidates,duration,rng)
            domain = 'rest' if cycle == 'Trise_pause' else 'driving'
            window_limits = limits[(temperature,domain,duration)]
            coverage.append(dict(temperature_c=temperature,cycle=cycle,domain=domain,
                window_s=duration,candidate_starts=len(candidates),nonoverlapping_windows=len(choices)))
            print(f'Evaluate {temperature}C {cycle} {duration}s: {len(choices)} nonoverlapping windows',flush=True)
            for trial,(idx,start) in enumerate(choices):
                meta = common(record,'evaluation',idx,parts[idx][0][start],duration)
                meta['trial'] = trial
                manifest.append(meta)
                rows,pred = evaluate_window(segment(parts[idx],start,duration),record,meta,p,ocv,window_limits)
                all_scores.extend(rows)
                predictions.extend(pred)
            # Checkpoints permit inspection while the rest of the run continues.
            pd.DataFrame(all_scores).to_csv(output/'scores.csv',index=False)
            pd.DataFrame(predictions).to_csv(output/'prior_predictions.csv',index=False)
            pd.DataFrame(coverage).to_csv(output/'coverage.csv',index=False)
        sources.append(dict(record,role='evaluation',**environment))
    pd.DataFrame(manifest).to_csv(output/'window_manifest.csv',index=False)
    pd.DataFrame(calibration_rows).to_csv(output/'calibration_windows.csv',index=False)
    pd.DataFrame(calibration_summary).to_csv(output/'calibration_summary.csv',index=False)
    settings['sources'] = sources
    settings['completed_utc'] = datetime.now(timezone.utc).isoformat()
    scores, valid = summarize(output)
    receipt = audit(output,manifest,scores)
    settings['completed'] = True
    dump(output/'settings.json',settings)
    dump(output/'run_receipt.json',receipt)
    print(json.dumps(receipt,indent=2),flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,
        default=ROOT/'results/window_diagnosis/required_revision_20261208')
    args = parser.parse_args()
    run(args.output)
