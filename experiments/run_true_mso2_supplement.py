"""Characterize true MSO2 on the original experiment's paired windows.

No new classifier is fitted. The main MSO1 decisions are read, never modified.
MSO5 is explicitly named and kept separate from MSO2.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.protocol import BIASES, RESISTANCES, PREP
from src.experiment_data import datasets, nominal
from src.window_diagnosis import configure, windows_for, segment
from src.inject import inject
from src.mso2 import reconstruct_mso2
from src.preparation import file_digest


def run(input_directory, output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    scores = pd.read_csv(Path(input_directory) / 'scores.csv')
    healthy = scores[scores.fault.eq('healthy')]
    pretest = pd.read_csv(PREP / 'pretest_ambient_estimates.csv').set_index(['temperature_c', 'cycle'])
    columns = ['temperature_c', 'cycle', 'part', 'onset_s']
    enrolled = healthy.sort_values('window_s').drop_duplicates(columns, keep='last')
    rows, sources, trace = [], [], None
    cases = [('healthy', 0), *[('fi', b) for b in BIASES], *[('fisc', r) for r in RESISTANCES]]
    for record, frame, _ in datasets():
        temperature, cycle = record['temperature_c'], record['cycle']
        trials = enrolled[enrolled.temperature_c.eq(temperature) & enrolled.cycle.eq(cycle)]
        if trials.empty:
            continue
        frame, p, ocv, environment = configure(record, frame, pretest)
        sources.append(dict(temperature_c=temperature, cycle=cycle, source=record['source'],
                            sha256=record['source_sha256'], **environment))
        parts = list(windows_for(frame, p, ocv))
        for trial in trials.sort_values(['part', 'onset_s']).itertuples(index=False):
            part = parts[int(trial.part)]
            start = int(np.searchsorted(part[0], trial.onset_s))
            t, i, a, v, y, initial = segment(part, start, int(trial.window_s))
            original = scores[scores.temperature_c.eq(temperature) & scores.cycle.eq(cycle)
                              & scores.part.eq(trial.part) & scores.onset_s.eq(trial.onset_s)]
            durations = sorted(original.window_s.unique())
            base = nominal(t, i, a, p, ocv, initial)
            control = reconstruct_mso2(t, i, v, y, a, p, ocv, initial)
            control5 = y - base.temperature_c.to_numpy()
            # Unit-bias response has units degC/A; verifies signed thermal term.
            unit_bias = np.zeros(len(t))
            for k, dt in enumerate(np.diff(t)):
                alpha = np.exp(-p['hA_W_K'] * dt / p['Cth_J_K'])
                unit_bias[k + 1] = alpha * unit_bias[k] + (1 - alpha) * v[k] / p['hA_W_K']
            keep_trace = cycle == 'Trise_pause' and trace is None
            if keep_trace:
                trace = dict(time_s=t, healthy_mso2_c=control['residual_c'], healthy_mso5_c=control5)
            for fault, level in cases:
                if fault == 'healthy':
                    im, vm, ym, reconstruction, residual5 = i, v, y, control, control5
                else:
                    magnitude = level / 1000 if fault == 'fi' else 1 / level
                    im, vm, ym = inject(t, i, v, y, a, p, ocv, initial, base, fault, magnitude, 0.,
                                        require_supported_soc=True)
                    reconstruction = reconstruct_mso2(t, im, vm, ym, a, p, ocv, initial)
                    forward = nominal(t, im, a, p, ocv, initial) if fault == 'fi' else base
                    residual5 = ym - forward.temperature_c.to_numpy()
                if fault == 'fi':
                    np.testing.assert_allclose(reconstruction['residual_c'] - control['residual_c'],
                                               level / 1000 * unit_bias, atol=1e-8, rtol=1e-8)
                assert all(np.isfinite(value).all() for value in reconstruction.values())
                if keep_trace and ((fault == 'fi' and level in (-50, 50)) or
                                   (fault == 'fisc' and level in (100, 300))):
                    prefix = f'{fault}_{level}'
                    trace[prefix + '_mso2_c'] = reconstruction['residual_c']
                    trace[prefix + '_delta_mso2_c'] = reconstruction['residual_c'] - control['residual_c']
                    trace[prefix + '_mso5_c'] = residual5
                    trace[prefix + '_leak_a'] = reconstruction['leak_current_a']
                for duration in durations:
                    take = slice(1, int(duration) + 1)
                    saved = original[original.window_s.eq(duration) & original.fault.eq(fault)
                                     & original.level.eq(level)].iloc[0]
                    difference = reconstruction['residual_c'][take] - control['residual_c'][take]
                    rows.append(dict(temperature_c=temperature, cycle=cycle, part=trial.part,
                        onset_s=trial.onset_s, window_s=duration, fault=fault, level=level,
                        main_mso1_mean_c=saved.mso1_mean_c,
                        main_mso1_delta_mean_c=saved.mso1_mean_c - saved.healthy_mean_c,
                        mso2_mean_c=float(reconstruction['residual_c'][take].mean()),
                        mso2_healthy_mean_c=float(control['residual_c'][take].mean()),
                        mso2_delta_mean_c=float(difference.mean()),
                        mso2_delta_rms_c=float(np.sqrt(np.mean(difference ** 2))),
                        mso5_mean_c=float(residual5[take].mean()),
                        mso5_delta_mean_c=float((residual5[take] - control5[take]).mean()),
                        inferred_leak_current_mean_a=float(reconstruction['leak_current_a'][take].mean()),
                        inferred_leak_heat_mean_w=float(reconstruction['leak_heat_w'][take].mean()),
                        inverse_soc_outside_samples=int(reconstruction['outside_ocv'][1:int(duration) + 1].sum())))
        print(f'{temperature}C {cycle}: true MSO2 paired characterization complete', flush=True)
    data = pd.DataFrame(rows)
    assert len(data) == len(scores)
    assert not data.duplicated([*columns, 'window_s', 'fault', 'level']).any()
    data.to_csv(output / 'mso2_window_trials.csv', index=False)
    grouping = ['temperature_c', 'cycle', 'window_s', 'fault', 'level']
    data.groupby(grouping).agg(windows=('onset_s', 'size'),
        median_mso1_delta_c=('main_mso1_delta_mean_c', 'median'),
        median_mso2_delta_c=('mso2_delta_mean_c', 'median'),
        median_mso2_delta_rms_c=('mso2_delta_rms_c', 'median'),
        median_mso2_healthy_mean_c=('mso2_healthy_mean_c', 'median'),
        median_mso5_delta_c=('mso5_delta_mean_c', 'median'),
        inverse_soc_outside_windows=('inverse_soc_outside_samples', lambda x: int(x.gt(0).sum()))
        ).reset_index().to_csv(output / 'mso2_sensitivity_summary.csv', index=False)
    pd.DataFrame(trace).to_csv(output / 'mso2_example_trace.csv', index=False)
    (output / 'mso2_settings.json').write_text(json.dumps(dict(
        input_scores=Path(input_directory).as_posix(), input_sha256=file_digest(Path(input_directory) / 'scores.csv'),
        equation='Icell=(OCV-v1-v2-v)/R0; is_hat=Icell-yi; q=Icell*(OCV-v)+is_hat*v',
        lookup='model-v1 resistance uses measured T at the same sample; thermal prediction is never reset to measured T',
        negative_leakage='retained, not clipped; current bias must remain signed',
        evaluation='same onsets, initial states, faults and paired controls as main; no threshold or classifier fitted',
        bias_response_check='all real-window pairs match the signed analytic thermal response to reading bias',
        sources=sources), ensure_ascii=False, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    run(args.input, args.output)
