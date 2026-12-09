"""R3/R4 on the exact frozen R1/R2 manifest; no changes to R1/R2 results."""
import argparse
from datetime import datetime,timezone
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.protocol import PREP,THRESHOLD,BIASES
from src.preparation import file_digest
from src.io import load_panasonic_data
from src.experiment_data import datasets,standardize,parameters,noise_factor
from src.window_diagnosis import configure,windows_for,segment,feature
from src.distinguishability import window_signatures,whiten,short_boundary,profile
from src.design_baseline import (prior_temperature_resolution,environmental_precision,
                                 voltage_glr,calibrate_voltage)
from src.revision_validation import interval
from experiments.run_required_revision import RESISTANCES,BOUNDS

SEED = 20261209
SWEEP = (0.,.1,.2,.35,.5)
TARGETS = (50,70,100,150,200,300,1000)
ID = ['source','onset_s','window_s']


def dump(path,value):
    path.write_text(json.dumps(value,indent=2,ensure_ascii=False,default=str)+'\n')


def window_data(record,frame,pretest):
    if record['temperature_c'] == 25 and record['cycle'] == 'LA92':
        p,ocv = parameters(record)
    else:
        frame,p,ocv,_ = configure(record,frame,pretest)
    return list(windows_for(frame,p,ocv)),p,ocv


def local_voltage(window,p,ocv):
    t,i,a,v,y,initial = window
    signatures,nominal = window_signatures(t,i,a,p,ocv,initial)
    duration = int(t[-1])
    stride = 1 if duration == 600 else 5
    factor = noise_factor(int(p['_temperature_label']),duration,stride,'cycle3_colored',(0,))
    sig = whiten(signatures[stride::stride],factor,[0],False)
    target = solve_triangular(factor,(v-nominal[:,0])[stride::stride],lower=True)
    return (target,sig[:,0],sig[:,1],sig[:,2]),signatures,nominal,factor


def design_rows(window,p,ocv,meta,voltage_cols,signatures,effective):
    t,i,a,v,y,initial = window
    temp,duration = int(meta['temperature_c']),int(meta['window_s'])
    stride = 1 if duration == 600 else 5
    with np.load(PREP/f'noise/{temp}C/cycle3_colored_autocovariance.npz') as data:
        sigma = float(np.sqrt(data['gamma'][0,1,1]))
    neff = float(effective.loc[(temp,duration),'effective_samples'])
    delta_mean = prior_temperature_resolution(sigma,neff)
    cols,_ = feature(window,p,ocv,temp,duration)
    _,ambient_mso,short_mso = cols
    delta_shape = np.sqrt(2*THRESHOLD)/np.linalg.norm(ambient_mso)
    kappa = float(np.mean(v[:-1]**2)/p['hA_W_K'])
    joint = noise_factor(temp,duration,stride,'cycle3_colored',(0,1))
    joint_sig = whiten(signatures[stride::stride],joint,[0,1],False)
    _,bias_v,short_v,ambient_v = voltage_cols
    boundary_rows,engineering = [],[]
    for bound in SWEEP:
        joint_r,joint_state = short_boundary(*joint_sig.T,2*bound,THRESHOLD)
        voltage_r,voltage_state = short_boundary(bias_v,short_v,ambient_v,2*bound,THRESHOLD)
        mso_r,mso_state = short_boundary(np.zeros_like(short_mso),short_mso,
                                        ambient_mso,2*bound,THRESHOLD)
        mean_r = kappa/(2*bound+delta_mean)
        shape_r = kappa/(2*bound+delta_shape)
        boundary_rows.append(dict(meta,bound_c=bound,kappa_c_ohm=kappa,
            sigma_temperature_c=sigma,effective_samples=neff,delta_mean_prior_c=delta_mean,
            delta_shape_prior_c=float(delta_shape),nominal_kl_threshold=THRESHOLD,
            mean_rule_worst_boundary_ohm=mean_r,shape_rule_worst_boundary_ohm=shape_r,
            mean_rule_centered_boundary_ohm=kappa/(bound+delta_mean),
            voltage_kl_boundary_ohm=voltage_r,voltage_kl_status=voltage_state,
            joint_kl_boundary_ohm=joint_r,joint_kl_status=joint_state,
            mso1_kl_boundary_ohm=mso_r,mso1_kl_status=mso_state,
            mean_vs_joint_relative_error=abs(mean_r-joint_r)/joint_r if joint_state == 'within_grid' else np.nan,
            mean_vs_mso_relative_error=abs(mean_r-mso_r)/mso_r if mso_state == 'within_grid' else np.nan,
            shape_vs_mso_relative_error=abs(shape_r-mso_r)/mso_r if mso_state == 'within_grid' else np.nan,
            **{f'voltage_D_R{r}':profile(short_v/r,bias_v,ambient_v,2*bound)[0] for r in RESISTANCES}))
    for resistance in TARGETS:
        worst,feasible = environmental_precision(kappa,resistance,delta_mean,2.)
        centered,centered_feasible = environmental_precision(kappa,resistance,delta_mean,1.)
        shape,shape_feasible = environmental_precision(kappa,resistance,delta_shape,2.)
        engineering.append(dict(meta,target_resistance_ohm=resistance,kappa_c_ohm=kappa,
            sigma_temperature_c=sigma,effective_samples=neff,delta_mean_prior_c=delta_mean,
            delta_shape_prior_c=float(delta_shape),worst_environment_max_halfwidth_c=worst,
            feasible_with_known_environment=feasible,centered_max_halfwidth_c=centered,
            centered_feasible=centered_feasible,shape_worst_max_halfwidth_c=shape,
            shape_feasible=shape_feasible))
    return boundary_rows,engineering


def run(input_dir,output):
    input_dir,output = input_dir.resolve(),output.resolve()
    output.mkdir(parents=True,exist_ok=True)
    if (output/'settings.json').exists():
        raise ValueError('Use a new output directory; do not overwrite a run.')
    previous = json.loads((input_dir/'settings.json').read_text())
    if not previous.get('completed'):
        raise ValueError('R1/R2 has not completed')
    # Verify frozen input and numerical code before collecting any new result.
    for filename,digest in previous['code_sha256'].items():
        if file_digest(ROOT/filename) != digest:
            raise ValueError(f'R1 code changed: {filename}')
    for temp,digest in previous['model_sha256'].items():
        if file_digest(PREP/f'model_v1/{temp}C.json') != digest:
            raise ValueError('Frozen model changed')
    for temp,digest in previous['covariance_sha256'].items():
        if file_digest(PREP/f'noise/{temp}C/cycle3_colored_autocovariance.npz') != digest:
            raise ValueError('Frozen covariance changed')
    settings = dict(started_utc=datetime.now(timezone.utc).isoformat(),seed=SEED,completed=False,
        input_directory=str(input_dir.relative_to(ROOT)),
        input_sha256={f:file_digest(input_dir/f) for f in ('settings.json','window_manifest.csv','scores.csv','calibration_summary.csv')},
        prior_alpha=1/3600,prior_power=.9,nominal_kl_threshold=THRESHOLD,
        r3_delta='(Phi^-1(1-alpha)+Phi^-1(power))*sigma_T/sqrt(neff); sigma from Cycle3 lag zero, neff from frozen preparation table; no injection outcomes or tuned GLR c',
        r3_environment='report worst two-hypothesis bound 2*Delta and centered background separately; Delta includes environment errors and systematic model offsets, not sensor spec alone',
        r4='positive 2log LR of separate H_i: free signed current offset+bounded ambient versus H_isc: nonnegative conductance+bounded ambient; not a generic anomaly detector',
        r4_bias='inject b/1000 into measured current, leave measured voltage/temperature unchanged; reconstruct nominal and local templates around this observed current, no true label given to GLR',
        r4_calibration='exact R1 healthy window manifest, same healthy empirical/Gaussian q99 maximum rule, independently calibrated voltage thresholds; fitted H_i Gaussian null, 8192 draws/window',
        r4_stress='R1 pressure changes only temperature observations; voltage GLR inputs and scores identical, retained in comparison as such',
        limitations='conditional on reference initial states (including initial temperature), ambient inputs and frozen model; same cell, semi-synthetic injections; local Gaussian templates',
        code_sha256={str(path.relative_to(ROOT)):file_digest(path) for path in
            [Path(__file__),ROOT/'src/design_baseline.py',ROOT/'src/distinguishability.py',ROOT/'src/model.py']},
        effective_samples_sha256=file_digest(PREP/'cycle3_effective_samples.csv'))
    dump(output/'settings.json',settings)
    pretest = pd.read_csv(PREP/'pretest_ambient_estimates.csv').set_index(['temperature_c','cycle'])
    effective = pd.read_csv(PREP/'cycle3_effective_samples.csv')
    effective = effective[effective.channel == 'temperature_C'].set_index(['temperature_c','window_s'])
    manifest = pd.read_csv(input_dir/'window_manifest.csv')
    evaluation_data = {r['source']:(r,f) for r,f,_ in datasets() if r['cycle'] in ('US06','UDDS','Trise_pause')}
    source_records = {r['source']:r for r in previous['sources']}
    cal_pools,cal_meta = {},{}
    evaluation = []
    prior_rows,engineering_rows = [],[]
    for source,group in manifest.groupby('source',sort=False):
        if source in evaluation_data:
            record,frame = evaluation_data[source]
        else:
            record = source_records[source]
            expected = record.get('sha256',record.get('source_sha256'))
            if expected and file_digest(ROOT/source) != expected:
                raise ValueError(f'Input source changed: {source}')
            frame = standardize(load_panasonic_data(ROOT/source,ambient_setpoint_c=record['temperature_c']))
        parts,p,ocv = window_data(record,frame,pretest)
        p['_temperature_label'] = int(record['temperature_c'])
        for row in group.itertuples(index=False):
            part = parts[int(row.part)]
            start = np.flatnonzero(part[0] == row.onset_s)
            if len(start) != 1:
                raise ValueError('R1 window not found exactly')
            window = segment(part,int(start[0]),int(row.window_s))
            meta = {name:getattr(row,name) for name in manifest.columns}
            cols,signatures,nominal,factor = local_voltage(window,p,ocv)
            key = (int(row.temperature_c),row.domain,int(row.window_s))
            if row.role == 'healthy_calibration':
                cal_pools.setdefault(key,[]).append(cols)
                cal_meta.setdefault(key,[]).append(meta)
            else:
                boundary,engineering = design_rows(window,p,ocv,meta,cols,signatures,effective)
                prior_rows.extend(boundary)
                engineering_rows.extend(engineering)
                evaluation.append((meta,window,p.copy(),ocv,cols,nominal,factor))
        pd.DataFrame(prior_rows).to_csv(output/'prior_boundary_windows.csv',index=False)
        pd.DataFrame(engineering_rows).to_csv(output/'engineering_precision_windows.csv',index=False)
        print(f'Prepared R3/R4: {record["temperature_c"]}C {record["cycle"]}, {len(group)} frozen windows',flush=True)
    thresholds,cal_rows,cal_summaries = {},[],[]
    keys = [(t,domain,d) for t,domain in [(0,'driving'),(10,'driving'),(25,'driving'),(10,'rest')]
            for d in (600,1800,3600)]
    for temperature,domain,duration in keys:
        key = temperature,domain,duration
        for bound_id,bound in enumerate(BOUNDS):
            threshold,details,summary = calibrate_voltage(cal_pools.get(key,[]),bound,
                SEED+temperature*100+duration+bound_id*10000+(domain == 'rest')*100000)
            thresholds[key+(bound,)] = threshold
            cal_summaries.append(dict(temperature_c=temperature,domain=domain,window_s=duration,
                bound_c=bound,threshold=threshold,calibrated=threshold is not None,**summary))
            for meta,detail in zip(cal_meta.get(key,[]),details):
                cal_rows.append(dict(meta,bound_c=bound,threshold=threshold,**detail))
    pd.DataFrame(cal_rows).to_csv(output/'voltage_calibration_windows.csv',index=False)
    pd.DataFrame(cal_summaries).to_csv(output/'voltage_calibration_summary.csv',index=False)
    scores = []
    current_source = None
    for count,(meta,window,p,ocv,cols,nominal,factor) in enumerate(evaluation):
        t,i,a,v,y,initial = window
        duration,temp = int(meta['window_s']),int(meta['temperature_c'])
        stride = 1 if duration == 600 else 5
        if meta['source'] != current_source:
            current_source = meta['source']
            print(f'Evaluating voltage GLR: {temp}C {meta["cycle"]}',flush=True)
        cases = [('healthy',0,cols,0)]
        for resistance in RESISTANCES:
            from src.model import simulate
            fault = simulate(t,i,a,p,ocv,soc0=initial[0],polarization0=initial[1:3],
                             temperature0=initial[3],faults={'fisc':1/resistance})
            vm = v+fault.voltage_v.to_numpy()-nominal[:,0]
            target = solve_triangular(factor,(vm-nominal[:,0])[stride::stride],lower=True)
            cases.append(('fisc',resistance,(target,*cols[1:]),int(fault.ocv_outside_supported_soc.sum())))
        for bias in BIASES:
            observed_current = i+bias/1000
            perturbed = (t,observed_current,a,v,y,initial)
            # Templates depend on observed input, not on the unknown true fault.
            bias_cols,_,_,_ = local_voltage(perturbed,p,ocv)
            cases.append(('fi',bias,bias_cols,0))
        for bound in BOUNDS:
            threshold = thresholds[(temp,meta['domain'],duration,bound)]
            healthy_fit = voltage_glr(cols,bound)
            healthy_alarm = healthy_fit[0]>threshold if threshold is not None else None
            for kind,level,values,outside in cases:
                fit = voltage_glr(values,bound)
                valid = threshold is not None and outside == 0
                alarm = bool(fit[0]>threshold) if valid else None
                scores.append(dict(meta,bound_c=bound,fault=kind,level=level,score=fit[0],
                    threshold=threshold,valid=valid,isc_alarm=alarm,healthy_alarm=healthy_alarm,
                    healthy_score=healthy_fit[0],paired_identification=bool(alarm and not healthy_alarm)
                    if valid and kind == 'fisc' else None,outside_ocv_samples=outside,
                    fitted_bias_a=fit[1],h_i_ambient_c=fit[2],fitted_conductance_s=fit[3],h_s_ambient_c=fit[4]))
        if count%10 == 0:
            pd.DataFrame(scores).to_csv(output/'voltage_scores.csv',index=False)
            print(f'Voltage evaluation {count+1}/{len(evaluation)} windows',flush=True)
    pd.DataFrame(scores).to_csv(output/'voltage_scores.csv',index=False)
    settings['completed_utc'] = datetime.now(timezone.utc).isoformat()
    settings['completed'] = True
    dump(output/'settings.json',settings)
    summarize(input_dir,output)


def summarize(input_dir,output):
    engineering = pd.read_csv(output/'engineering_precision_windows.csv')
    engineering_summary = []
    for keys,group in engineering.groupby(['window_s','target_resistance_ohm']):
        feasible = group[group.feasible_with_known_environment]
        values = feasible.worst_environment_max_halfwidth_c
        engineering_summary.append(dict(zip(['window_s','target_resistance_ohm'],keys),
            windows=len(group),feasible_windows=len(feasible),
            required_halfwidth_min_c=values.min(),required_halfwidth_median_c=values.median(),
            required_halfwidth_max_c=values.max(),
            delta_mean_min_c=group.delta_mean_prior_c.min(),delta_mean_max_c=group.delta_mean_prior_c.max()))
    pd.DataFrame(engineering_summary).to_csv(output/'engineering_precision_summary.csv',index=False)
    voltage = pd.read_csv(output/'voltage_scores.csv')
    thermal = pd.read_csv(input_dir/'scores.csv')
    comparison = []
    for scenario in ('benign','stress'):
        for name,frame in [('voltage_glr',voltage),('thermal_mso1_glr',thermal[thermal.scenario == scenario])]:
            frame = frame[frame.valid]
            for keys,group in frame[frame.fault == 'fisc'].groupby(['window_s','bound_c','level']):
                k,n = int(group.paired_identification.sum()),len(group)
                low,high = interval(k,n)
                comparison.append(dict(zip(['window_s','bound_c','resistance_ohm'],keys),
                    method=name,scenario=scenario,paired_k=k,n=n,fraction=k/n,ci_low=low,ci_high=high))
    pd.DataFrame(comparison).to_csv(output/'baseline_comparison.csv',index=False)
    health = []
    for name,frame in [('voltage_glr',voltage),('thermal_mso1_glr',thermal[thermal.scenario == 'benign'])]:
        for keys,group in frame[(frame.fault == 'healthy') & frame.valid].groupby(['window_s','bound_c']):
            alarms = int(group.isc_alarm.sum())
            n = len(group)
            low,high = interval(n-alarms,n)
            health.append(dict(zip(['window_s','bound_c'],keys),method=name,
                false_isc=alarms,n=n,specificity=(n-alarms)/n,ci_low=low,ci_high=high))
    pd.DataFrame(health).to_csv(output/'baseline_healthy_specificity.csv',index=False)
    false_bias = []
    for keys,group in voltage[(voltage.fault == 'fi') & voltage.valid].groupby(['window_s','bound_c','level']):
        false_bias.append(dict(zip(['window_s','bound_c','bias_ma'],keys),
            false_isc=int(group.isc_alarm.sum()),comparisons=len(group)))
    pd.DataFrame(false_bias).to_csv(output/'voltage_bias_false_isc.csv',index=False)
    # Raw per-window join verifies identical enrolled windows and marks all
    # uncalibrated combinations instead of dropping them silently.
    key = ID+['bound_c','fault','level']
    main = thermal[thermal.scenario == 'benign']
    joined = main.merge(voltage,on=key,how='outer',suffixes=('_thermal','_voltage'),indicator=True)
    if not joined['_merge'].eq('both').all():
        raise AssertionError('Voltage baseline did not use exactly the R1 windows/amplitudes')
    if not joined.valid_thermal.eq(joined.valid_voltage).all():
        raise AssertionError('Baseline calibration availability differs; report explicitly before comparison')
    joined.to_csv(output/'matched_method_comparison.csv',index=False)
    settings = json.loads((output/'settings.json').read_text())
    untouched = {f:file_digest(input_dir/f) == digest for f,digest in settings['input_sha256'].items()}
    if not all(untouched.values()):
        raise AssertionError('R1/R2 outputs changed')
    receipt = dict(r1_inputs_unchanged=untouched,exact_window_and_amplitude_join=True,
        matched_benign_rows=len(joined),voltage_physical_windows=len(voltage[voltage.fault == 'healthy'])//len(BOUNDS),
        prior_design_windows=len(engineering)//len(TARGETS),
        uncalibrated_rows=int((~voltage.valid).sum()))
    dump(output/'run_receipt.json',receipt)
    print(json.dumps(receipt,indent=2),flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=ROOT/'results/window_diagnosis/required_revision_20261208')
    parser.add_argument('--output',type=Path,default=ROOT/'results/window_diagnosis/design_voltage_revision_20261208')
    args = parser.parse_args()
    run(args.input,args.output)
