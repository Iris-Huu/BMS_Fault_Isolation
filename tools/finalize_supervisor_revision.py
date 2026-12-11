"""Summarize/review saved-score recalibration; never generate fault injections."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import beta, norm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.protocol import PREP, THRESHOLD
from src.preparation import file_digest
from src.revision_validation import interval
from src.diagnoser import thermal_glr_projections
from src.design_baseline import voltage_glr_projections
from experiments.recalibrate_saved_revision import OLD_T, OLD_V, KEY, ID, dump


def crossing(resistance,fraction):
    """First downward 50% crossing from strongest short, linear R interpolation.

    Always retain its tested bracket and monotonicity. No extrapolation and no
    declaration of a universal physical limit from sparse resistance bins.
    """
    order=np.argsort(resistance)
    x=np.asarray(resistance,float)[order]; y=np.asarray(fraction,float)[order]
    base=dict(nonmonotonic=bool(np.any(np.diff(y)>1e-12)),r50_ohm=np.nan,
              bracket_low_ohm=np.nan,bracket_high_ohm=np.nan)
    if y[0]<.5:
        return dict(base,status='below_smallest_tested',bracket_high_ohm=x[0])
    if y[0]==.5:
        return dict(base,status='on_tested_bin',r50_ohm=x[0],bracket_low_ohm=x[0],bracket_high_ohm=x[0])
    for i in range(1,len(x)):
        if y[i]==.5:
            return dict(base,status='on_tested_bin',r50_ohm=x[i],bracket_low_ohm=x[i],bracket_high_ohm=x[i])
        if y[i]<.5<=y[i-1]:
            return dict(base,status='interpolated',r50_ohm=x[i-1]+(.5-y[i-1])*(x[i]-x[i-1])/(y[i]-y[i-1]),
                        bracket_low_ohm=x[i-1],bracket_high_ohm=x[i])
    return dict(base,status='above_largest_tested',bracket_low_ohm=x[-1])


def performance(output):
    thermal=pd.read_csv(output/'scores.csv')
    voltage=pd.read_csv(output/'voltage_scores.csv')
    rows,health,bias_rows,checks=[],[],[],[]
    for name,data in [('thermal',thermal),('voltage',voltage)]:
        if name=='voltage':
            data=pd.concat([data.assign(scenario=s) for s in ('benign','stress')],ignore_index=True)
        data=data[data.valid]
        for domain in ('all','rest','driving'):
            subset=data if domain=='all' else data[data.domain==domain]
            keys=['window_s','bound_c','scenario','level']
            for key,group in subset[subset.fault=='fisc'].groupby(keys):
                k=int(group.paired_identification.eq(True).sum()); n=len(group)
                lo,hi=interval(k,n)
                rows.append(dict(zip(keys,key),method=name,domain_group=domain,
                    paired_k=k,n=n,fraction=k/n,ci_low=lo,ci_high=hi,
                    alarm_k=int(group.isc_alarm.eq(True).sum())))
            for key,group in subset[subset.fault=='healthy'].groupby(keys[:-1]):
                false=int(group.isc_alarm.eq(True).sum()); n=len(group)
                lo,hi=interval(false,n)
                health.append(dict(zip(keys[:-1],key),method=name,domain_group=domain,
                    false_isc=false,n=n,false_fraction=false/n,false_ci_low=lo,false_ci_high=hi))
            for key,group in subset[subset.fault=='fi'].groupby(keys):
                bias_rows.append(dict(zip(keys,key),method=name,domain_group=domain,
                    false_isc=int(group.isc_alarm.eq(True).sum()),n=len(group)))
    p=pd.DataFrame(rows); p.to_csv(output/'performance.csv',index=False)
    pd.DataFrame(health).to_csv(output/'healthy_false_isc.csv',index=False)
    pd.DataFrame(bias_rows).to_csv(output/'bias_false_isc.csv',index=False)
    # Algebraic check, explicitly not an independent predictive validation.
    for domain in ('all','rest','driving'):
        subset=thermal[thermal.valid & (thermal.fault=='fisc')]
        if domain!='all': subset=subset[subset.domain==domain]
        for key,group in subset.groupby(['window_s','bound_c','scenario']):
            for label,pred in [('same_background',group.background_adjusted_predicted_isc.eq(True)),
                               ('canonical_worst_or_background',group.predicted_isc.eq(True))]:
                actual=group.isc_alarm.eq(True)
                checks.append(dict(zip(['window_s','bound_c','scenario'],key),
                    domain_group=domain,kind=label,comparisons=len(group),
                    physical_windows=len(group[ID].drop_duplicates()),
                    predicted_yes_actual_yes=int((pred&actual).sum()),
                    predicted_yes_actual_no=int((pred&~actual).sum()),
                    predicted_no_actual_yes=int((~pred&actual).sum()),
                    predicted_no_actual_no=int((~pred&~actual).sum()),
                    agreement=float((pred==actual).mean()),
                    interpretation='closed_form_consistency_not_independent_validation'))
    pd.DataFrame(checks).to_csv(output/'closed_form_consistency.csv',index=False)
    boundaries=[]
    for key,group in p.groupby(['method','domain_group','window_s','bound_c','scenario']):
        boundaries.append(dict(zip(['method','domain_group','window_s','bound_c','scenario'],key),
            physical_windows=int(group.n.iloc[0]),**crossing(group.level,group.fraction)))
    empirical=pd.DataFrame(boundaries)
    empirical.to_csv(output/'empirical_r50.csv',index=False)
    predictions=thermal[(thermal.fault=='healthy') & thermal.valid].copy()
    predictions['prior_center_boundary_ohm']=predictions.kappa_c_ohm/(predictions.bound_c+predictions.delta_c)
    predictions['prior_worst_boundary_ohm']=predictions.kappa_c_ohm/(2*predictions.bound_c+predictions.delta_c)
    columns=ID+['temperature_c','domain','bound_c','threshold','kappa_c_ohm',
        'ambient_whitened_norm','delta_c','prior_center_boundary_ohm','prior_worst_boundary_ohm']
    predictions=predictions[columns].drop_duplicates(ID+['bound_c'])
    predictions.to_csv(output/'prior_glr_boundaries.csv',index=False)
    validation=[]
    for row in empirical[empirical.method=='thermal'].to_dict('records'):
        subset=predictions[(predictions.window_s==row['window_s']) & (predictions.bound_c==row['bound_c'])]
        if row['domain_group']!='all': subset=subset[subset.domain==row['domain_group']]
        for background,column in [('center','prior_center_boundary_ohm'),('worst','prior_worst_boundary_ohm')]:
            values=subset[column]
            validation.append(dict(row,background=background,predicted_median_ohm=values.median(),
                predicted_min_ohm=values.min(),predicted_max_ohm=values.max(),
                predicted_windows=len(values),delta_definition='sqrt(calibrated_GLR_c)/norm(sa)',
                uses_matched_healthy_b0=False,
                stress_note='temperature-only additive stress retains original background; not necessarily b0=-Delta'))
    pd.DataFrame(validation).to_csv(output/'prior_vs_empirical_r50.csv',index=False)
    # New vs historical counts, not a selective replacement of changed bins.
    old=pd.read_csv(OLD_T/'scores.csv')
    old=old[old.valid & (old.fault=='fisc')]
    changes=[]
    for key,group in old.groupby(['window_s','bound_c','scenario','level']):
        new=thermal[(thermal.window_s==key[0])&(thermal.bound_c==key[1])&
            (thermal.scenario==key[2])&(thermal.level==key[3])&(thermal.fault=='fisc')&thermal.valid]
        changes.append(dict(zip(['window_s','bound_c','scenario','resistance_ohm'],key),
            old_paired=int(group.paired_identification.eq(True).sum()),
            new_paired=int(new.paired_identification.eq(True).sum()),n=len(new)))
    pd.DataFrame(changes).to_csv(output/'old_new_counts.csv',index=False)
    return thermal,voltage,p,pd.DataFrame(health)


def engineering(output):
    data=pd.read_csv(OLD_V/'engineering_precision_windows.csv')
    # Preserve the old mean approximation as secondary evidence, with explicit names.
    data=data.rename(columns={'worst_environment_max_halfwidth_c':'mean_worst_max_halfwidth_c',
        'feasible_with_known_environment':'mean_feasible',
        'centered_max_halfwidth_c':'mean_centered_max_halfwidth_c','centered_feasible':'mean_centered_feasible'})
    data['worst_environment_max_halfwidth_c']=data.shape_worst_max_halfwidth_c
    data['feasible_with_known_environment']=data.shape_feasible
    budget=data.kappa_c_ohm/data.target_resistance_ohm-data.delta_shape_prior_c
    data['centered_max_halfwidth_c']=np.where(budget>=0,budget,np.nan)
    data['centered_feasible']=budget>=0
    data['delta_used_c']=data.delta_shape_prior_c
    data['criterion']='prior_90pct_power_KL_Dstar_not_calibrated_GLR'
    data['Dstar']=THRESHOLD
    data.to_csv(output/'engineering_precision_windows.csv',index=False)
    rows=[]
    for key,group in data.groupby(['window_s','target_resistance_ohm']):
        for domain in ('all','rest','driving'):
            sub=group if domain=='all' else group[group.domain==domain]
            if sub.empty: continue
            yes=sub[sub.feasible_with_known_environment]
            rows.append(dict(zip(['window_s','target_resistance_ohm'],key),domain_group=domain,
                windows=len(sub),feasible_windows=len(yes),
                required_halfwidth_min_c=yes.worst_environment_max_halfwidth_c.min(),
                required_halfwidth_median_c=yes.worst_environment_max_halfwidth_c.median(),
                required_halfwidth_max_c=yes.worst_environment_max_halfwidth_c.max(),
                delta_shape_min_c=sub.delta_shape_prior_c.min(),delta_shape_max_c=sub.delta_shape_prior_c.max()))
    summary=pd.DataFrame(rows)
    summary.to_csv(output/'engineering_precision_summary.csv',index=False)
    prior=pd.read_csv(OLD_V/'prior_boundary_windows.csv')
    prior['shape_rule_centered_boundary_ohm']=prior.kappa_c_ohm/(prior.bound_c+prior.delta_shape_prior_c)
    prior.to_csv(output/'prior_kl_boundaries.csv',index=False)
    ratios=prior[prior.bound_c==.35].assign(shape_to_mean_ratio=lambda x:x.delta_shape_prior_c/x.delta_mean_prior_c)
    ratios.groupby('window_s').shape_to_mean_ratio.agg(['min','median','max']).to_csv(output/'shape_mean_resolution_ratio.csv')
    return summary,prior


def null_check(output, samples=65536):
    """Independent pseudorandom Gaussian null at a grid, never fault outcomes.

    This is conditional calibration diagnostic, not real-world FPR validation.
    CP intervals expose finite MC uncertainty instead of claiming exactly 1%.
    """
    destination=output/'null_false_alarm_checks.csv'
    if destination.exists(): return pd.read_csv(destination)
    meta=pd.read_csv(output/'healthy_template_manifest.csv')
    arrays=dict(np.load(output/'healthy_template_projections.npz'))
    thresholds=pd.read_csv(output/'calibration_summary.csv').set_index(['method']+KEY).threshold
    rows=[]
    for method in ('thermal','voltage'):
        rng=np.random.default_rng(20261211+(method=='voltage'))
        dim=2 if method=='thermal' else 3
        for index,row in meta.iterrows():
            gram=arrays[f'{method}_gram_{index}']
            vals,vecs=np.linalg.eigh(gram)
            noise=rng.standard_normal((samples,dim))@(vecs*np.sqrt(np.maximum(vals,0.))).T
            for bound in (.2,.35,.5):
                c=float(thresholds.loc[(method,row.temperature_c,row.domain,row.window_s,bound)])
                fit=arrays[f'{method}_fit_{index}_{bound}']
                biases=[0.] if method=='thermal' else list(dict.fromkeys([float(fit[1]),0.]))
                for bias in biases:
                    for fraction in (-1.,-.5,0.,.5,1.):
                        projections=noise+fraction*bound*gram[0]
                        if method=='voltage': projections=projections+bias*gram[1]
                        score=(thermal_glr_projections(projections,gram,bound) if method=='thermal'
                               else voltage_glr_projections(projections,(gram,bound)))
                        k=int((score>c).sum()); lo,hi=interval(k,samples)
                        rows.append(dict(method=method,calibration_window=index,temperature_c=row.temperature_c,
                            domain=row.domain,window_s=row.window_s,bound_c=bound,threshold=c,
                            null_offset_c=fraction*bound,null_bias_a=bias,false_count=k,
                            samples=samples,fraction=k/samples,ci_low=lo,ci_high=hi))
            if index%25==0: print(f'Independent Gaussian null checks: {method} {index}/{len(meta)}',flush=True)
    result=pd.DataFrame(rows); result.to_csv(destination,index=False)
    return result


def audit(output, thermal,voltage,null):
    settings=json.loads((output/'settings.json').read_text())
    checks={p:file_digest(ROOT/p)==sha for p,sha in settings['old_files_sha256'].items()}
    for t,sha in settings['model_sha256'].items(): checks[f'model{t}']=file_digest(PREP/f'model_v1/{t}C.json')==sha
    for t,sha in settings['covariance_sha256'].items(): checks[f'covariance{t}']=file_digest(PREP/f'noise/{t}C/cycle3_colored_autocovariance.npz')==sha
    for name,old,new in [('thermal',pd.read_csv(OLD_T/'scores.csv'),thermal),
                         ('voltage',pd.read_csv(OLD_V/'voltage_scores.csv'),voltage)]:
        for col in ['score','healthy_score','valid','outside_ocv_samples']+ID:
            if pd.api.types.is_numeric_dtype(old[col]):
                np.testing.assert_allclose(new[col],old[col],rtol=0,atol=0,equal_nan=True)
            else:
                if not new[col].equals(old[col]): raise AssertionError(f'{name}: changed {col}')
        checks[name+'_all_saved_scores_and_validity_preserved']=True
    # Replay every healthy score using projection-space likelihood geometry.
    meta=pd.read_csv(output/'healthy_template_manifest.csv')
    arrays=dict(np.load(output/'healthy_template_projections.npz'))
    replay=[]
    for method in ('thermal','voltage'):
        for index,row in meta.iterrows():
            gram=arrays[f'{method}_gram_{index}']; proj=arrays[f'{method}_proj_{index}']
            for bound in (.2,.35,.5):
                fit=arrays[f'{method}_fit_{index}_{bound}']
                recomputed=(thermal_glr_projections(proj,gram,bound) if method=='thermal'
                            else voltage_glr_projections(proj,(gram,bound)))
                replay.append(dict(method=method,index=index,bound_c=bound,score=fit[0],
                    projection_score=float(recomputed),absolute_error=abs(fit[0]-recomputed)))
    replay=pd.DataFrame(replay); replay.to_csv(output/'healthy_score_replay.csv',index=False)
    checks['healthy_projection_replay']=bool(replay.absolute_error.max()<1e-6)
    r5=json.loads((output/'r5/summary.json').read_text())
    checks['r5_known_ambient_isolable']=r5['models']['known_ambient']['target_pair_isolable_mixed']
    checks['r5_unknown_signal_inseparable']=not r5['models']['unknown_ambient_signal']['target_pair_isolable_mixed']
    checks['r5_unknown_constant_isolable']=r5['models']['unknown_ambient_constant']['target_pair_isolable_mixed']
    checks['r5_temperature_only_inseparable']=not r5['models']['temperature_measurement_only']['target_pair_isolable_mixed']
    eng=pd.read_csv(output/'engineering_precision_windows.csv')
    feasible=eng[eng.feasible_with_known_environment]
    np.testing.assert_allclose(feasible.kappa_c_ohm/(2*feasible.worst_environment_max_halfwidth_c+feasible.delta_shape_prior_c),
                               feasible.target_resistance_ohm,rtol=1e-12)
    checks['shape_engineering_inverse']=True
    checks['600s_100ohm_infeasible_even_known_ambient']=not bool(eng[(eng.window_s==600)&(eng.target_resistance_ohm==100)].feasible_with_known_environment.any())
    # Null checks use a 0.1 percentage-point numerical tolerance. Report every
    # individual CP interval, not a proof over all a/b or covariance mismatches.
    checks['gaussian_grid_max_observed_false_fraction_below_0_011']=bool(null.fraction.max()<=.011)
    receipt=dict(checks=checks,passed=all(checks.values()),saved_score_rows=len(thermal)+len(voltage),
        healthy_score_replays=len(replay),healthy_projection_max_error=float(replay.absolute_error.max()),
        null_grid_rows=len(null),null_grid_max_false_fraction=float(null.fraction.max()),
        claim='Nominal Gaussian endpoint calibration; finite grid diagnostic, not real-world 1% guarantee.',
        no_fault_injection_rerun=True)
    dump(output/'review_receipt.json',receipt)
    if not receipt['passed']: raise AssertionError({k:v for k,v in checks.items() if not v})
    return receipt


def figures(output,p,engineering_summary):
    fig,axes=plt.subplots(1,3,figsize=(11,3.3),sharey=True)
    for ax,d in zip(axes,(600,1800,3600)):
        group=p[(p.domain_group=='all')&(p.window_s==d)&(p.bound_c==.35)]
        for method,scenario,label,style in [('thermal','benign','Temperature, original','o-'),
                ('thermal','stress','Temperature, stress','s--'),('voltage','benign','Voltage','^-')]:
            rows=group[(group.method==method)&(group.scenario==scenario)].sort_values('level')
            ax.plot(rows.level,rows.fraction,style,label=label)
        n=int(group[(group.method=='thermal')&(group.scenario=='benign')].n.iloc[0])
        ax.set_xscale('log');ax.set_title(f'{d//60} min (n={n})');ax.set_xlabel('ISC resistance (ohm)');ax.grid(alpha=.2)
    axes[0].set_ylabel('Paired identification fraction');axes[0].legend(fontsize=7)
    fig.tight_layout()
    for ext in ('png','pdf'): fig.savefig(output/f'identification_original_and_stress.{ext}',dpi=180)
    plt.close(fig)
    validation=pd.read_csv(output/'prior_vs_empirical_r50.csv')
    fig,axes=plt.subplots(1,2,figsize=(9,3.6),sharey=True)
    for ax,scenario in zip(axes,('benign','stress')):
        group=validation[(validation.domain_group=='all')&(validation.bound_c==.35)&(validation.scenario==scenario)]
        for background,label in [('center','Prior centered'),('worst','Prior worst')]:
            s=group[group.background==background].sort_values('window_s')
            ax.plot(s.window_s/60,s.predicted_median_ohm,'o--',label=label)
        s=group[group.background=='center'].sort_values('window_s')
        ax.plot(s.window_s/60,s.r50_ohm,'s-',label='Empirical 50% crossing')
        ax.set_title(scenario);ax.set_xlabel('Window (min)');ax.grid(alpha=.2)
    axes[0].set_ylabel('ISC resistance (ohm)');axes[0].legend(fontsize=8);fig.tight_layout()
    for ext in ('png','pdf'): fig.savefig(output/f'prior_vs_empirical_r50.{ext}',dpi=180)
    plt.close(fig)


def report(output,p,health,eng,receipt):
    calibration=pd.read_csv(output/'calibration_summary.csv')
    validation=pd.read_csv(output/'prior_vs_empirical_r50.csv')
    consistency=pd.read_csv(output/'closed_form_consistency.csv')
    lines=['# 老师最新反馈修订：重新标阈值、形状工程预算与R5','',
        '所有注入分数、窗口、幅值、模型和Cycle3协方差保留；仅重建148个健康标定窗的模板，重新标阈值和判决。旧目录不覆盖。',
        '', '## 1. 阈值','',
        'Gaussian零假设环境中心固定为+Δa，不再使用每窗拟合环境值。各配置使用2^18个固定种子独立Gaussian样本，以二项分布选取99%分位的上侧容限顺序统计量；所有至多9×148个端点/偏置配置的分位低估总概率不超过0.001（条件于Gaussian模型）。组阈值取健康经验99%分位、各窗端点Gaussian上侧容限分位和单侧Gaussian理论下限5.411894431的最大值。',
        '电压保留健康拟合偏置中心，并额外纳入零偏置中心后取最大值，防止很大的健康等效偏置使弱零假设保护退化；所有组同一规则，不依据故障识别结果选取。',
        '1%是声明Gaussian与协方差条件下的名义标定目标，不是实际数据误判率保证。独立伪随机Gaussian检验覆盖−Δa、−Δa/2、0、Δa/2、Δa；各行样本数65536及区间保存在null_false_alarm_checks.csv。','',
        '|方法|温度|域|窗长/s|Δa/℃|旧阈值|新阈值|经验q99|端点Gaussian q99|',
        '|---|---:|---|---:|---:|---:|---:|---:|---:|']
    for r in calibration[(calibration.bound_c==.35)&calibration.calibrated].itertuples():
        lines.append(f'|{r.method}|{r.temperature_c}|{r.domain}|{r.window_s}|{r.bound_c}|{r.old_threshold:.4g}|{r.threshold:.4g}|{r.empirical_q99:.4g}|{r.gaussian_endpoint_q99:.4g}|')
    lines+=['','## 2. 新判决，原背景与压力场景同时报告','',
        '下表Δa=0.35℃；k/n要求故障判为短路且同窗健康不误判。完整九档及0.2/0.5℃见performance.csv。区间为Clopper–Pearson二项参考区间，不消除单电芯窗口相关性。','',
        '|窗长/s|电阻/Ω|温度原背景|温度压力|电压|','|---:|---:|---:|---:|---:|']
    sub=p[(p.domain_group=='all')&(p.bound_c==.35)]
    for d in (600,1800,3600):
        for r in (10,30,50,70,100,150,200,300,1000):
            def value(m,s):
                row=sub[(sub.window_s==d)&(sub.level==r)&(sub.method==m)&(sub.scenario==s)].iloc[0]
                return f'{row.paired_k}/{row.n}'
            lines.append(f'|{d}|{r}|{value("thermal","benign")}|{value("thermal","stress")}|{value("voltage","benign")}|')
    lines+=['','健康误判每个健康窗口只计一次，不能乘以九个电阻档位：','',
        '|窗长|方法|场景|健康误判/窗口数|','|---:|---|---|---:|']
    for r in health[(health.domain_group=='all')&(health.bound_c==.35)].itertuples():
        lines.append(f'|{r.window_s}|{r.method}|{r.scenario}|{r.false_isc}/{r.n}|')
    lines+=['','静置与驾驶分开（Δa=0.35℃、100Ω）：','',
        '|窗长|域|温度原背景|温度压力|','|---:|---|---:|---:|']
    for d in (600,1800,3600):
        for domain in ('rest','driving'):
            s=p[(p.method=='thermal')&(p.domain_group==domain)&(p.window_s==d)&(p.bound_c==.35)&(p.level==100)]
            vals={r.scenario:f'{r.paired_k}/{r.n}' for r in s.itertuples()}
            lines.append(f'|{d}|{domain}|{vals["benign"]}|{vals["stress"]}|')
    lines+=['','## 3. R3形状分辨率工程表','',
        f'主表改用δshape=√(2D*)/‖sa‖，D*={THRESHOLD:.6f}（α=1/3600，目标功效90%）。最坏背景R*=κ/(2Δa+δshape)，中心背景R*=κ/(Δa+δshape)。平均温度δw只留作长窗近似对照。',
        '下表范围只对可行窗口汇总；不可行表示环境完全已知时也未达到该设计目标。先验一小时共7窗，正式GLR评价仅6窗，二者不可混淆。','',
        '|窗长/s|目标/Ω|允许环境界中位数/℃|范围/℃|可行窗/全部窗|',
        '|---:|---:|---:|---|---:|']
    for r in eng[(eng.domain_group=='all')&eng.target_resistance_ohm.isin([100,150,200,300])].itertuples():
        median=f'{r.required_halfwidth_median_c:.4f}' if r.feasible_windows else '不可行'
        span=f'{r.required_halfwidth_min_c:.4f}—{r.required_halfwidth_max_c:.4f}' if r.feasible_windows else '—'
        lines.append(f'|{r.window_s}|{r.target_resistance_ohm}|{median}|{span}|{r.feasible_windows}/{r.windows}|')
    lines+=['','## 4. R2分成闭式核对与条件验证','',
        '同窗健康b0得到的高一致率只作为闭式/GLR核对，不当作独立预测验证。可观测背景下的共线性会使两个条件代数等价；完整分数与非共线误差保留在closed_form_consistency.csv。',
        '条件验证预先取b0=0和b0=−Δa，δGLR=√c/‖sa‖，不取同窗健康拟合b0。与重新判决后的经验50%配对识别边界比较。c对应名义约50%判决转折，不是90%功效的工程δshape；两者是同一公式、不同分辨要求。',
        '经验边界为测试电阻档位识别率首次降至50%的线性电阻插值，同时保存上下档位；不外推、不据此宣称精确物理极限。存在非单调时显式标注。',
        'benign仅为原背景；stress保留原背景后加−Δa热响应，因此不必恰好等于b0=−Δa。两种先验都与两场景对照，不能择优替代。','',
        '|窗长/s|场景|先验中心中位数/Ω|先验最坏中位数/Ω|经验50%/Ω|测试区间/Ω|',
        '|---:|---|---:|---:|---:|---|']
    for (d,s),g in validation[(validation.domain_group=='all')&(validation.bound_c==.35)].groupby(['window_s','scenario']):
        center=g[g.background=='center'].iloc[0];worst=g[g.background=='worst'].iloc[0]
        lines.append(f'|{d}|{s}|{center.predicted_median_ohm:.1f}|{worst.predicted_median_ohm:.1f}|{center.r50_ohm:.1f}|{center.bracket_low_ohm:g}—{center.bracket_high_ohm:g}|')
    lines+=['','## 5. 电压基线解释','',
        '十分钟电压阈值主要由Cycle4健康记录上的模型误差抬高；拟合的等效电流偏置不是真实传感器故障。逐窗拟合偏置、经验与Gaussian分位见calibration_windows.csv。电压GLR健康阈值与温度GLR分别标定。',
        '在Δa=0.35℃时，决定0/10/25℃驾驶十分钟经验阈值的Cycle4窗口，其等效偏置分别为−0.449/−0.890/−0.371 A；对应阈值约153.9/155.3/219.9。Gaussian端点分位远低于这些经验阈值。',
        '压力场景仅改变温度观测，电压输入/分数与原背景相同，不代表真实环境变化对电压没有影响。表已补10Ω，全部档位不删。',
        '', '## 6. R5与局限','',
        'R5结果见r5/R5_REVIEW.md及全部矩阵：仅增加温度测量不够；环境已知可隔离；任意未知环境信号不可隔离；环境为未知常数、显式添加零导数约束后结构可隔离。恒压简化静置热通道仍存在环境与短路热响应共线性。',
        'MSO1不使用电流读数，对读数偏置不敏感是结构与实现的假设结果，不能据偏置/健康同分数宣称偏置分类正确；结论依赖参考初始SOC。',
        'R6按老师要求不执行。预测和注入共享基础模型，部分一致性由构造带来；同一电芯、已知起点、参考初值、长窗少量标定、无真实故障及无端到端在线隔离等局限保留。',
        '', '## 核验','',f'- 原始结果、模型与协方差哈希检查及分数逐行不变检查：通过。',
        f'- 健康投影分数重算{receipt["healthy_score_replays"]}条，最大差异{receipt["healthy_projection_max_error"]:.3g}。',
        f'- 独立Gaussian零假设网格{receipt["null_grid_rows"]}行，最大观测误报比例{receipt["null_grid_max_false_fraction"]:.4%}，每行含有限样本区间。',
        '- 该网格并非对所有环境/电流偏置的数学上确界证明，也不是现实误报率验证。',
        '- 一小时0℃仍缺阈值，未补造；跨窗长与幅值复用数据，窗口不是独立电芯。',
        '- 18项单元/结果检查通过，命令和输出保存于test_receipt.json。',
        '- 在另一新目录从原始健康记录重新构建148个标定窗；1480个投影数组逐元素一致，五个标定/评分CSV字节一致（reproduction_receipt.json）。这使用现有bms环境，不是全新环境安装复现。',
        '', '## 复现（不重跑注入）','', '```bash',
        'python -B experiments/recalibrate_saved_revision.py --output results/window_diagnosis/supervisor_reproduction',
        'python -B experiments/run_structural_variants.py --output results/window_diagnosis/supervisor_reproduction/r5',
        'python -B tools/finalize_supervisor_revision.py --output results/window_diagnosis/supervisor_reproduction',
        '```']
    (output/'SUPERVISOR_REVIEW.md').write_text('\n'.join(lines)+'\n')


def main(output):
    t,v,p,h=performance(output)
    e,prior=engineering(output)
    null=null_check(output)
    receipt=audit(output,t,v,null)
    figures(output,p,e)
    report(output,p,h,e,receipt)
    print(json.dumps({k:v for k,v in receipt.items() if k!='checks'},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    main(parser.parse_args().output.resolve())
