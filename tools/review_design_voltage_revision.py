"""Review R3/R4 outputs against frozen inputs and constrained fits, then report."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import lsq_linear

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.preparation import file_digest
from src.protocol import PREP
from src.experiment_data import datasets
from src.window_diagnosis import configure,windows_for,segment
from src.design_baseline import prior_temperature_resolution
from experiments.run_design_voltage_revision import local_voltage


def review(output):
    settings = json.loads((output/'settings.json').read_text())
    if not settings['completed']:
        raise ValueError('Run not completed')
    original = ROOT/settings['input_directory']
    hashes = {f:file_digest(original/f) == sha for f,sha in settings['input_sha256'].items()}
    hashes.update({f:file_digest(ROOT/f) == sha for f,sha in settings['code_sha256'].items()})
    if not all(hashes.values()):
        raise AssertionError(hashes)
    engineering = pd.read_csv(output/'engineering_precision_windows.csv')
    for r in engineering.itertuples():
        delta = prior_temperature_resolution(r.sigma_temperature_c,r.effective_samples)
        np.testing.assert_allclose(delta,r.delta_mean_prior_c,rtol=1e-12)
        if r.feasible_with_known_environment:
            np.testing.assert_allclose(r.kappa_c_ohm/(2*r.worst_environment_max_halfwidth_c+delta),
                                       r.target_resistance_ohm,rtol=1e-12)
        elif np.isfinite(r.worst_environment_max_halfwidth_c):
            raise AssertionError('An infeasible target was assigned finite precision')
    calibration = pd.read_csv(output/'voltage_calibration_windows.csv')
    cal_summary = pd.read_csv(output/'voltage_calibration_summary.csv')
    for r in cal_summary[cal_summary.calibrated].itertuples():
        group = calibration[(calibration.temperature_c == r.temperature_c)
            & (calibration.domain == r.domain) & (calibration.window_s == r.window_s)
            & (calibration.bound_c == r.bound_c)]
        expected = max(float(np.quantile(group.score,.99,method='higher')),group.gaussian_q99.max())
        np.testing.assert_allclose(expected,r.threshold,atol=1e-12)
    scores = pd.read_csv(output/'voltage_scores.csv')
    pretest = pd.read_csv(PREP/'pretest_ambient_estimates.csv').set_index(['temperature_c','cycle'])
    audited = []
    for record,frame,_ in datasets():
        selected = scores[(scores.source == record['source']) & (scores.bound_c == .35)]
        if selected.empty:
            continue
        frame,p,ocv,_ = configure(record,frame,pretest)
        p['_temperature_label'] = int(record['temperature_c'])
        parts = list(windows_for(frame,p,ocv))
        # Audit one first-onset physical window per source, longest available
        # duration, and both actual ISC and injected current-reading offset.
        duration = int(selected.window_s.max())
        onset = selected[selected.window_s == duration].onset_s.min()
        for kind,level in [('healthy',0),('fisc',100),('fi',-50)]:
            row = selected[(selected.window_s == duration) & (selected.onset_s == onset)
                           & (selected.fault == kind) & (selected.level == level)].iloc[0]
            part = parts[int(row.part)]
            start = int(np.flatnonzero(part[0] == onset)[0])
            t,i,a,v,y,initial = segment(part,start,duration)
            observed = i+level/1000 if kind == 'fi' else i
            cols,_,nominal,factor = local_voltage((t,observed,a,v,y,initial),p,ocv)
            if kind == 'fisc':
                from src.model import simulate
                from scipy.linalg import solve_triangular
                fault = simulate(t,i,a,p,ocv,soc0=initial[0],polarization0=initial[1:3],
                                 temperature0=initial[3],faults={'fisc':1/level})
                vm = v+fault.voltage_v.to_numpy()-nominal[:,0]
                stride = 1 if duration == 600 else 5
                target = solve_triangular(factor,(vm-nominal[:,0])[stride::stride],lower=True)
                cols = (target,*cols[1:])
            target,bias,short,ambient = cols
            # Independent optimizer rather than the profile implementation used
            # in the experiment; model H_i and H_s separately, with same bound.
            fit_i = lsq_linear(np.column_stack((bias,ambient)),target,
                bounds=([-np.inf,-.35],[np.inf,.35]),tol=1e-12)
            fit_s = lsq_linear(np.column_stack((short,ambient)),target,
                bounds=([0.,-.35],[np.inf,.35]),tol=1e-12)
            expected = max(0.,2*(fit_i.cost-fit_s.cost)-1e-10*(1+float(target@target)))
            np.testing.assert_allclose(row.score,expected,rtol=1e-6,atol=1e-6)
            audited.append(dict(source=record['source'],window_s=duration,onset_s=onset,
                fault=kind,level=level,saved_score=row.score,independent_lsq_score=expected,
                absolute_error=abs(row.score-expected)))
    pd.DataFrame(audited).to_csv(output/'independent_voltage_fit_readback.csv',index=False)
    receipt = dict(hashes_unchanged=hashes,engineering_inversion_checked_rows=len(engineering),
        calibration_q99_readback=True,independent_constrained_voltage_fits=len(audited),
        max_score_error=max([r['absolute_error'] for r in audited],default=0.))
    (output/'review_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    return receipt


def make_report(output,receipt):
    engineering = pd.read_csv(output/'engineering_precision_summary.csv')
    prior = pd.read_csv(output/'prior_boundary_windows.csv')
    comparison = pd.read_csv(output/'baseline_comparison.csv')
    health = pd.read_csv(output/'baseline_healthy_specificity.csv')
    cal = pd.read_csv(output/'voltage_calibration_summary.csv')
    lines = ['# R3/R4：先验热通道设计准则与电压GLR对照','',
        '本轮使用R1/R2冻结的全部128个评价窗及同一批不重叠健康标定窗；不改变R1/R2的阈值、窗口或结果。',
        '', '## R3：先验计算','',
        '温升分辨要求 δw=(Φ⁻¹(1−1/3600)+Φ⁻¹(0.9))σT/√neff。σT来自Cycle3温度残差的滞后零方差，neff来自冻结的有效样本数表。它包括模型误差，不是单独的温度传感器精度。',
        'κ=mean(V²)/hA；最坏背景/两种有界解释的设计式为R*=κ/(2Δa+δw)，中心背景式为R*=κ/(Δa+δw)。两种口径分别保存；不使用故障判决拟合δw。',
        '另保存温度响应形状加权的先验δshape=√(2D*)/‖sa‖及完整KL结果，以核查均值近似和驾驶工况的形状失配。名义KL功效设计与已标定GLR阈值不是同一判据。','',
        '|窗长/s|先验可分辨温升范围/℃|','|---:|---:|']
    for duration,group in prior.groupby('window_s'):
        lines.append(f'|{duration}|{group.delta_mean_prior_c.min():.3f}–{group.delta_mean_prior_c.max():.3f}|')
    lines += ['', '## 工程对照：目标电阻→最大允许环境偏差界','',
        '下面汇总各窗的最坏背景均值近似；Δa表示±Δa范围，越小要求越严格。范围仅对可行窗口汇总，必须同时看可行数。负的温度预算记为不可行，而不是负的精度。','',
        '|窗长/s|目标/Ω|环境偏差界中位数/℃|范围/℃|环境已知时可行窗数|',
        '|---:|---:|---:|---|---:|']
    for r in engineering[engineering.target_resistance_ohm.isin([100,150,200,300,1000])].itertuples():
        median = f'{r.required_halfwidth_median_c:.3f}' if r.feasible_windows else '不可行'
        span = f'{r.required_halfwidth_min_c:.3f}–{r.required_halfwidth_max_c:.3f}' if r.feasible_windows else '—'
        lines.append(f'|{r.window_s}|{r.target_resistance_ohm}|{median}|{span}|{r.feasible_windows}/{r.windows}|')
    lines += ['', '该表是模型与先验噪声假设下的设计预算，不是传感器选型的硬性精度保证；Δa还包含环境代理误差与系统模型偏移。',
        '', '## 与完整KL的核对','',
        '在环境界0.35℃下，只对扫描范围内有有限根的窗计算相对误差；below_10表示边界低于10Ω，at_least_1000表示达到扫描上限。','',
        '|窗长/s|均值准则对联合KL：相对误差中位数|均值准则对MSO1 KL|形状准则对MSO1 KL|',
        '|---:|---:|---:|---:|']
    for duration,group in prior[prior.bound_c == .35].groupby('window_s'):
        vals = [group[c].median() for c in ('mean_vs_joint_relative_error','mean_vs_mso_relative_error','shape_vs_mso_relative_error')]
        cells = [f'{x:.3%}' if np.isfinite(x) else '无范围内根' for x in vals]
        lines.append(f'|{duration}|'+ '|'.join(cells)+'|')
    lines += ['', '不将近似准则与完整计算的差异压成“全部误差在20%以内”；逐窗误差及扫描状态均保留在prior_boundary_windows.csv。',
        '', '## 电压与联合通道的名义KL边界','',
        '以下为一小时、0.35℃环境界；这是名义Gaussian可区分度门槛下的预测，不是GLR的实测识别电阻。',
        '', '|温度/℃|工况|仅电压边界/Ω|电压与温度联合边界/Ω|',
        '|---:|---|---|---|']
    for (temp,cycle),group in prior[(prior.bound_c == .35) & (prior.window_s == 3600)].groupby(['temperature_c','cycle']):
        def display(column,status):
            values = group.loc[group[status] == 'within_grid',column]
            if values.empty:
                return '低于10（扫描下限）' if group[status].eq('below_10').all() else '见逐窗状态'
            return f'{values.min():.1f}–{values.max():.1f}' if len(values)>1 else f'{values.iloc[0]:.1f}'
        lines.append(f'|{temp}|{cycle}|{display("voltage_kl_boundary_ohm","voltage_kl_status")}|{display("joint_kl_boundary_ohm","joint_kl_status")}|')
    lines += [
        '', '## R4：同窗电压GLR','',
        'H_i允许任意有符号电流偏置与有界环境偏移；H_isc允许非负短路电导与相同环境界。统计量为支持短路解释的正部2倍对数似然比，阈值由健康数据单独标定。它不是将任意电压异常都判为短路的检测器。',
        '电流偏置直接加到电流读数，再用该读数重算无故障预测与局部灵敏度；不向检验器提供真实故障标签或幅值。',
        '电压统计量在窗口内不使用测得温度，但仍以参考初始状态（含初温）、环境输入及冻结参数为条件，不能宣称完全不需要热信息的工程系统。',
        'R1压力测试只改变温度观测，电压基线分数因此不变；这不代表真实环境变化对电压没有物理影响。','',
        '静置组部分电压阈值为零：在当前局部近共线几何下，短路解释不能优于自由偏置解释，健康经验与拟合零假设分位均可退化为零。该退化不表示检验具有稳定的零误报保证。','',
        '以下为0.35℃环境界、原健康背景，跨工况合并后的配对识别k/n：','',
        '|窗长/s|电阻/Ω|仅电压GLR|MSO1温度GLR|','|---:|---:|---:|---:|']
    main = comparison[(comparison.bound_c == .35) & (comparison.scenario == 'benign')]
    for (duration,resistance),group in main[main.resistance_ohm.isin([30,50,100,150,300])].groupby(['window_s','resistance_ohm']):
        values = {r.method:f'{r.paired_k}/{r.n}' for r in group.itertuples()}
        lines.append(f'|{duration}|{resistance}|{values["voltage_glr"]}|{values["thermal_mso1_glr"]}|')
    lines += ['', '健康特异度（同一健康窗只计一次）：','',
        '|窗长/s|方法|健康误判/窗口数|特异度|','|---:|---|---:|---:|']
    for r in health[health.bound_c == .35].itertuples():
        lines.append(f'|{r.window_s}|{r.method}|{r.false_isc}/{r.n}|{r.specificity:.3f}|')
    lines += ['', '## 验证、限制与完成状态','',
        f'- R1/R2输入结果与本轮代码哈希核对通过；工程逆算核对{receipt["engineering_inversion_checked_rows"]}行。',
        f'- 用独立约束最小二乘重新计算{receipt["independent_constrained_voltage_fits"]}条电压分数，最大差异{receipt["max_score_error"]:.3g}；阈值分位数读回核对通过。',
        '- 电压与温度结果在原始记录、起点、窗长、环境界、故障类型和幅值上逐条匹配；没有重新挑窗。',
        '- 0℃一小时组仍缺少健康标定，未给正式性能判决。短路识别率、健康误判及偏置误判内短路分别保存；不报告偏置分类正确率。',
        '- 一小时健康标定量很小，单电芯窗口也不能提供跨电芯泛化保证。置信区间只是二项参考区间，不消除数据依赖。',
        '- 全部故障为健康实测背景上的模型差分注入；未完成真实内短路实验、在线端到端隔离或可选R5/R6。',
        '- R3、R4计算已完成，不代表W1全文修订与W2文献核验已完成。',
        '', '## 复现','', '```bash',
        'python -B -m unittest tests.check_design_baseline',
        'python -B experiments/run_design_voltage_revision.py --input results/window_diagnosis/required_revision_20261208 --output results/window_diagnosis/design_voltage_reproduction',
        'python -B tools/review_design_voltage_revision.py --output results/window_diagnosis/design_voltage_reproduction',
        '```']
    (output/'R3_R4_REVIEW.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    receipt = review(args.output)
    make_report(args.output,receipt)
    print(json.dumps(receipt,indent=2))
