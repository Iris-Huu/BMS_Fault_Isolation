"""December 10 supervisor revision: healthy-only recalibration, no fault simulation.

Rebuild only healthy calibration templates. Reuse every saved evaluation score,
window, injected amplitude and prior sensitivity. Never overwrite the old runs.
"""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import norm, binom

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.protocol import PREP
from src.preparation import file_digest
from src.io import load_panasonic_data
from src.experiment_data import standardize
from src.window_diagnosis import windows_for, segment, feature
from experiments.run_design_voltage_revision import window_data, local_voltage
from src.diagnoser import thermal_glr_projections, thermal_window_glr
from src.design_baseline import voltage_glr_projections, voltage_glr

OLD_T = ROOT/'results/window_diagnosis/required_revision_20261208'
OLD_V = ROOT/'results/window_diagnosis/design_voltage_revision_20261208'
KEY = ['temperature_c', 'domain', 'window_s', 'bound_c']
ID = ['source', 'part', 'onset_s', 'window_s']


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, default=str)+'\n')


def healthy_templates(output):
    cache = output/'healthy_template_projections.npz'
    meta_path = output/'healthy_template_manifest.csv'
    if cache.exists():
        return pd.read_csv(meta_path), dict(np.load(cache))
    prior = json.loads((OLD_T/'settings.json').read_text())
    pretest = pd.read_csv(PREP/'pretest_ambient_estimates.csv').set_index(['temperature_c','cycle'])
    manifest = pd.read_csv(OLD_T/'window_manifest.csv')
    manifest = manifest[manifest.role == 'healthy_calibration'].copy()
    sources = {r['source']:r for r in prior['sources']}
    arrays, rows = {}, []
    for source, group in manifest.groupby('source', sort=False):
        # Rest calibration is inside the evaluation source, but only the frozen
        # reserved blocks are read here. No evaluation outcome enters calibration.
        if source not in sources:
            from src.experiment_data import datasets
            sources.update({r['source']:r for r,_,_ in datasets()})
        record = sources[source]
        expected = record.get('sha256', record.get('source_sha256'))
        if expected and file_digest(ROOT/source) != expected:
            raise ValueError(f'Raw input changed: {source}')
        frame = standardize(load_panasonic_data(ROOT/source,
            ambient_setpoint_c=None if record['cycle'] == 'Trise_pause' else record['temperature_c']))
        parts, p, ocv = window_data(record, frame, pretest)
        p['_temperature_label'] = int(record['temperature_c'])
        for row in group.to_dict('records'):
            part = parts[int(row['part'])]
            starts = np.flatnonzero(part[0] == row['onset_s'])
            if len(starts) != 1:
                raise ValueError('Frozen calibration onset not found')
            window = segment(part, int(starts[0]), int(row['window_s']))
            tcols,_ = feature(window,p,ocv,int(row['temperature_c']),int(row['window_s']))
            vcols,*_ = local_voltage(window,p,ocv)
            index = len(rows)
            for name, cols in [('thermal',tcols),('voltage',vcols)]:
                y = cols[0]
                basis = np.column_stack((cols[1],cols[2]) if name == 'thermal'
                                        else (cols[3],cols[1],cols[2]))
                arrays[f'{name}_gram_{index}'] = basis.T@basis
                arrays[f'{name}_proj_{index}'] = y@basis
                # Retain exact direct scores and nuisance fits, not rounded CSV.
                for bound in (.2,.35,.5):
                    fit = (thermal_window_glr(*cols,bound) if name == 'thermal'
                           else voltage_glr(cols,bound))
                    arrays[f'{name}_fit_{index}_{bound}'] = np.asarray(fit)
            rows.append(row)
        print(f'Healthy templates only: {record["temperature_c"]}C {record["cycle"]}, {len(rows)} windows',flush=True)
    pd.DataFrame(rows).to_csv(meta_path,index=False)
    np.savez_compressed(cache, **arrays)
    return pd.DataFrame(rows), arrays


def calibrate(output, meta, arrays, exponent=18):
    """Gaussian upper tolerance quantiles at +Delta; zero/fitted bias for V.

    The positive endpoint is the requested temperature least-favourable null.
    For voltage, include both the existing healthy fitted current offset and
    zero offset: do not make weak-null protection depend on a large fitted bias.
    A binomial upper order statistic protects the true 99% quantile against
    finite simulation error, with familywise failure probability at most .001
    over <=3*len(meta)*3 null configurations. The one-sided analytic floor is
    retained as extra protection. No evaluation outcome enters this rule.
    Separate independent MC checks evaluate the entire ambient grid afterwards.
    """
    details, summaries = [], []
    analytic_floor = float(norm.isf(.01)**2)
    count=2**exponent
    family_configurations=3*len(meta)*3
    failure_per_configuration=.001/family_configurations
    order=int(binom.ppf(1-failure_per_configuration,count,.99))
    if order>=count:
        raise ValueError('Not enough simulations for the tolerance bound')
    for name in ('thermal','voltage'):
        old = pd.read_csv((OLD_T/'calibration_summary.csv') if name == 'thermal'
                          else (OLD_V/'voltage_calibration_summary.csv'))
        dimension = 2 if name == 'thermal' else 3
        z = np.random.default_rng(20261210+dimension).standard_normal((count,dimension))
        for item in old.to_dict('records'):
            bound = item['bound_c']
            chosen = meta[(meta.temperature_c == item['temperature_c'])
                & (meta.domain == item['domain']) & (meta.window_s == item['window_s'])]
            group_details = []
            for index, row in chosen.iterrows():
                gram = arrays[f'{name}_gram_{index}']
                fit = arrays[f'{name}_fit_{index}_{bound}']
                vals,vecs = np.linalg.eigh(gram)
                root = vecs*np.sqrt(np.maximum(vals,0.))
                noise = z@root.T
                means = [0.] if name == 'thermal' else list(dict.fromkeys([float(fit[1]),0.]))
                quantiles, raw_quantiles = [], []
                for bias in means:
                    samples = noise+bound*gram[0]
                    if name == 'voltage':
                        samples = samples+bias*gram[1]
                    values = (thermal_glr_projections(samples,gram,bound) if name == 'thermal'
                              else voltage_glr_projections(samples,(gram,bound)))
                    raw_quantiles.append(float(np.quantile(values,.99,method='higher')))
                    quantiles.append(float(np.partition(values,order)[order]))
                detail = dict(row, method=name,bound_c=bound,score=float(fit[0]),
                    fitted_offset_c=float(fit[1] if name == 'thermal' else fit[2]),
                    fitted_bias_a=np.nan if name == 'thermal' else float(fit[1]),
                    gaussian_center_c=bound,gaussian_q99=max(quantiles),
                    gaussian_raw_q99=max(raw_quantiles),
                    endpoint_fitted_bias_q99=quantiles[0],
                    endpoint_zero_bias_q99=quantiles[-1],calibration_samples=len(z),
                    upper_order_index_zero_based=order,
                    family_failure_probability=.001,family_configurations=family_configurations)
                group_details.append(detail)
            if group_details:
                empirical = float(np.quantile([r['score'] for r in group_details],.99,method='higher'))
                gaussian = max(r['gaussian_q99'] for r in group_details)
                threshold = max(empirical,gaussian,analytic_floor)
            else:
                empirical = gaussian = threshold = np.nan
            summaries.append({**{k:item[k] for k in KEY},'method':name,
                'old_threshold':item['threshold'],'threshold':threshold,
                'empirical_q99':empirical,'gaussian_endpoint_q99':gaussian,
                'one_sided_floor':analytic_floor,'healthy_windows':len(group_details),
                'calibrated':len(group_details)>0})
            for detail in group_details:
                details.append(dict(detail,threshold=threshold))
            print(f'Endpoint null: {name} {item["temperature_c"]}C {item["domain"]} {item["window_s"]}s {bound}: {threshold:.6g}',flush=True)
    pd.DataFrame(details).to_csv(output/'calibration_windows.csv',index=False)
    summary = pd.DataFrame(summaries)
    summary.to_csv(output/'calibration_summary.csv',index=False)
    return summary


def rejudge(output, summary):
    for name,old,filename in [('thermal',OLD_T,'scores.csv'),('voltage',OLD_V,'voltage_scores.csv')]:
        data = pd.read_csv(old/filename)
        lookup = summary[summary.method == name].set_index(KEY).threshold
        data['old_threshold'] = data.threshold
        data['threshold'] = [lookup.loc[tuple(r[k] for k in KEY)] for r in data.to_dict('records')]
        # Preserve the frozen validity mask (OCV support / missing calibration).
        data['isc_alarm'] = [bool(r.score>r.threshold) if r.valid else None for r in data.itertuples()]
        data['healthy_alarm'] = [bool(r.healthy_score>r.threshold) if r.valid else None for r in data.itertuples()]
        data['paired_identification'] = [bool(r.isc_alarm and not r.healthy_alarm)
            if r.valid and r.fault == 'fisc' else None for r in data.itertuples()]
        if name == 'thermal':
            data['delta_c'] = np.sqrt(data.threshold)/data.ambient_whitened_norm
            for column,denominator in [
                ('benign_boundary_ohm',data.bound_c-data.b0_healthy_c+data.delta_c),
                ('canonical_worst_boundary_ohm',2*data.bound_c+data.delta_c),
                ('background_stress_boundary_ohm',2*data.bound_c-data.b0_healthy_c+data.delta_c)]:
                data[column] = np.where(denominator>0,data.kappa_c_ohm/denominator,np.inf)
            data['prior_center_boundary_ohm'] = data.kappa_c_ohm/(data.bound_c+data.delta_c)
            data['prior_worst_boundary_ohm'] = data.canonical_worst_boundary_ohm
            data['prior_boundary_ohm'] = np.where(data.scenario == 'benign',data.benign_boundary_ohm,data.canonical_worst_boundary_ohm)
            for flag,reference in [('predicted_isc','prior_boundary_ohm'),
                ('background_adjusted_predicted_isc',None)]:
                boundary = (data[reference] if reference else np.where(data.scenario == 'benign',
                    data.benign_boundary_ohm,data.background_stress_boundary_ohm))
                data[flag] = np.where((data.fault == 'fisc') & data.valid,data.level<boundary,None)
            data['prediction_agrees'] = [bool(r.predicted_isc == r.isc_alarm)
                if r.valid and r.fault == 'fisc' else None for r in data.itertuples()]
            data['background_adjusted_agrees'] = [bool(r.background_adjusted_predicted_isc == r.isc_alarm)
                if r.valid and r.fault == 'fisc' else None for r in data.itertuples()]
        data.to_csv(output/filename,index=False)


def main(output, exponent):
    output.mkdir(parents=True,exist_ok=True)
    if (output/'settings.json').exists():
        raise ValueError('Completed output exists; use a new directory.')
    # Refuse to treat changed inputs/code as the old saved-score experiment.
    previous=json.loads((OLD_T/'settings.json').read_text())
    for folder in (OLD_T,OLD_V):
        version=json.loads((folder/'settings.json').read_text())
        for path,sha in version['code_sha256'].items():
            if file_digest(ROOT/path)!=sha:
                raise ValueError(f'Original numerical code changed: {path}')
    for temperature,sha in previous['model_sha256'].items():
        if file_digest(PREP/f'model_v1/{temperature}C.json')!=sha:
            raise ValueError('Frozen model changed')
    for temperature,sha in previous['covariance_sha256'].items():
        if file_digest(PREP/f'noise/{temperature}C/cycle3_colored_autocovariance.npz')!=sha:
            raise ValueError('Frozen covariance changed')
    baseline = {}
    for folder in (OLD_T,OLD_V):
        for path in folder.glob('*'):
            if path.is_file():
                baseline[str(path.relative_to(ROOT))] = file_digest(path)
    meta,arrays = healthy_templates(output)
    summary = calibrate(output,meta,arrays,exponent)
    rejudge(output,summary)
    dump(output/'settings.json',dict(completed=True,created_utc=datetime.now(timezone.utc).isoformat(),
        old_thermal=str(OLD_T.relative_to(ROOT)),old_voltage=str(OLD_V.relative_to(ROOT)),
        calibration='Healthy-only Gaussian null centered at +Delta. Voltage uses max of healthy fitted bias and zero-bias centers. Max empirical q99, endpoint Gaussian 99% upper tolerance order statistic, analytic one-sided 5.411894431 floor. Binomial order gives familywise Monte Carlo quantile-undercoverage risk <=0.001 over <=9*healthy_windows configurations.',
        samples_per_null=2**exponent,seed=20261210,
        null_uncertainty='Upper tolerance is conditional on the Gaussian covariance and chosen endpoint/bias nulls; not a guarantee of real-world 1% false alarms or a proof over all nuisance parameters. Independent ambient-grid checks are reported separately.',
        fault_injection_rerun=False,old_files_sha256=baseline,
        model_sha256={str(t):file_digest(PREP/f'model_v1/{t}C.json') for t in (0,10,25)},
        covariance_sha256={str(t):file_digest(PREP/f'noise/{t}C/cycle3_colored_autocovariance.npz') for t in (0,10,25)},
        code_sha256={str(Path(__file__).relative_to(ROOT)):file_digest(Path(__file__))}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--exponent',type=int,default=18)
    args = parser.parse_args()
    main(args.output.resolve(),args.exponent)
