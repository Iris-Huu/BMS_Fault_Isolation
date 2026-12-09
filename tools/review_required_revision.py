"""Independent numerical readback and concise R1/R2 report; no threshold tuning."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.protocol import PREP
from src.preparation import file_digest
from src.experiment_data import datasets
from src.window_diagnosis import configure, windows_for, segment, feature
from src.diagnoser import thermal_window_glr
from src.model import simulate


def readback(output):
    settings = json.loads((output/'settings.json').read_text())
    if not settings.get('completed'):
        raise ValueError('Run has not completed; report must not label partial results final.')
    checks = {}
    for path,digest in settings['code_sha256'].items():
        checks[path] = file_digest(ROOT/path) == digest
    for temp,digest in settings['model_sha256'].items():
        checks[f'model_{temp}'] = file_digest(PREP/f'model_v1/{temp}C.json') == digest
    for temp,digest in settings['covariance_sha256'].items():
        checks[f'covariance_{temp}'] = file_digest(PREP/f'noise/{temp}C/cycle3_colored_autocovariance.npz') == digest
    for source in settings['sources']:
        expected = source.get('sha256',source.get('source_sha256'))
        if expected:
            checks[source['source']] = file_digest(ROOT/source['source']) == expected
    if not all(checks.values()):
        raise AssertionError(checks)
    scores = pd.read_csv(output/'scores.csv')
    calibration = pd.read_csv(output/'calibration_windows.csv')
    summary = pd.read_csv(output/'calibration_summary.csv')
    for row in summary[summary.calibrated].itertuples():
        group = calibration[(calibration.temperature_c == row.temperature_c)
            & (calibration.domain == row.domain) & (calibration.window_s == row.window_s)
            & np.isclose(calibration.bound_c,row.bound_c)]
        expected = max(float(np.quantile(group.score,.99,method='higher')),group.gaussian_q99.max())
        np.testing.assert_allclose(row.threshold,expected,rtol=1e-12,atol=1e-12)
    pretest = pd.read_csv(PREP/'pretest_ambient_estimates.csv').set_index(['temperature_c','cycle'])
    audited = []
    for record,frame,_ in datasets():
        temp,cycle = record['temperature_c'],record['cycle']
        rows = scores[(scores.temperature_c == temp) & (scores.cycle == cycle)
            & (scores.fault == 'fisc') & (scores.level == 100) & (scores.bound_c == .35)]
        if rows.empty:
            continue
        frame,p,ocv,environment = configure(record,frame,pretest)
        parts = list(windows_for(frame,p,ocv))
        # One preselected first-onset window per available duration per source.
        for duration,group in rows.groupby('window_s'):
            start_s = group.onset_s.min()
            row = group[(group.onset_s == start_s) & (group.scenario == 'benign')].iloc[0]
            part = parts[int(row.part)]
            start = int(np.flatnonzero(part[0] == start_s)[0])
            t,i,a,v,y,initial = segment(part,start,int(duration))
            kwargs = dict(soc0=initial[0],polarization0=initial[1:3],temperature0=initial[3])
            healthy = simulate(t,i,a,p,ocv,**kwargs)
            fault = simulate(t,i,a,p,ocv,**kwargs,faults={'fisc':.01})
            vm = v+(fault.voltage_v-healthy.voltage_v).to_numpy()
            ym = y+(fault.temperature_c-healthy.temperature_c).to_numpy()
            cols,_ = feature((t,i,a,vm,ym,initial),p,ocv,temp,int(duration))
            base_cols,_ = feature((t,i,a,v,y,initial),p,ocv,temp,int(duration))
            for scenario,shift in [('benign',0.),('stress',-.35)]:
                # Reconstruct the stated stress in raw temperature space rather
                # than reusing the runner's whitened shift implementation.
                raw_shift = shift*(1-np.exp(-t*p['hA_W_K']/p['Cth_J_K']))
                stress_cols,_ = feature((t,i,a,vm,ym+raw_shift,initial),p,ocv,temp,int(duration))
                fit = thermal_window_glr(*stress_cols,.35)
                saved = group[(group.onset_s == start_s) & (group.scenario == scenario)].iloc[0]
                np.testing.assert_allclose(fit[0],saved.score,rtol=1e-9,atol=1e-8)
                # Check that the closed rule was not obtained by fitting outcomes.
                b0 = float(base_cols[0]@base_cols[1]/(base_cols[1]@base_cols[1]))
                kappa = float(np.mean(v[:-1]**2)/p['hA_W_K'])
                np.testing.assert_allclose([b0,kappa],[saved.b0_healthy_c,saved.kappa_c_ohm],rtol=1e-12)
                audited.append(dict(temperature_c=temp,cycle=cycle,window_s=duration,
                    onset_s=start_s,scenario=scenario,saved_score=saved.score,
                    recalculated_score=fit[0],absolute_error=abs(fit[0]-saved.score)))
    pd.DataFrame(audited).to_csv(output/'numerical_readback.csv',index=False)
    receipt = dict(source_hashes_unchanged=checks,uniform_threshold_readback_passed=True,
        raw_temperature_stress_readbacks=len(audited),
        max_score_absolute_error=max([r['absolute_error'] for r in audited],default=0.))
    (output/'review_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    return scores,summary,receipt


def report(output,scores,calibration,receipt):
    coverage = pd.read_csv(output/'coverage.csv')
    health = pd.read_csv(output/'healthy_specificity.csv')
    performance = pd.read_csv(output/'performance_by_window.csv')
    agreement = pd.read_csv(output/'prediction_agreement.csv')
    audit = json.loads((output/'audit.json').read_text())
    confusion = []
    for keys,group in scores[(scores.fault == 'fisc') & scores.valid].groupby(
        ['window_s','bound_c','scenario']):
        predicted = group.predicted_isc.astype(bool)
        actual = group.isc_alarm.astype(bool)
        confusion.append(dict(zip(['window_s','bound_c','scenario'],keys),
            predicted_yes_actual_yes=int((predicted & actual).sum()),
            predicted_yes_actual_no=int((predicted & ~actual).sum()),
            predicted_no_actual_yes=int((~predicted & actual).sum()),
            predicted_no_actual_no=int((~predicted & ~actual).sum())))
    pd.DataFrame(confusion).to_csv(output/'prediction_confusion.csv',index=False)
    # Condition-level tables supplement the required pooled-by-duration tables.
    condition = []
    for keys,group in scores[(scores.fault == 'fisc') & scores.valid].groupby(
        ['temperature_c','cycle','window_s','bound_c','scenario','level']):
        condition.append(dict(zip(['temperature_c','cycle','window_s','bound_c','scenario','resistance_ohm'],keys),
            alarms=int(group.isc_alarm.sum()),paired=int(group.paired_identification.sum()),
            n=len(group),agreed=int(group.prediction_agrees.sum())))
    pd.DataFrame(condition).to_csv(output/'performance_by_condition.csv',index=False)
    lines = ['# R1/R2 必做实验：不重叠窗口与设计准则逐窗验证','',
        '本报告来自真实健康记录上的模型差分故障注入，不是真实内短路硬件试验。旧结果未覆盖。',
        '', '## 协议与范围','',
        '- 固定种子20261208；每个原始记录、每种窗长内不共享采样点。不同窗长、故障档位、环境界与压力场景复用记录，不能合并当作独立重复。',
        '- 电阻10/30/50/70/100/150/200/300/1000 Ω；偏置±10/25/50/100 mA；窗长600/1800/3600 s。',
        '- 环境界为预先声明的0.2/0.35/0.5 ℃，全部报告；0.35 ℃仅作为预先指定的阅读示例，不据结果选择最优环境界。',
        '- 驾驶组健康标定采用Cycle4与LA92；10℃静置组预留Trise第1、3长静置块，所有窗长均禁止用这两个块评价。Cycle3只提供既有有色协方差。',
        '- 各组统一采用健康经验99%分位与拟合零假设Gaussian 99%分位的较大者。健康数据少时分位不稳定；该规则不保证未来虚警率1%。',
        '- 25℃LA92没有冻结的试验前静置代理，采用原记录设定值加冻结模型环境偏移；该差异记入settings.json，未为结果重新估计。',
        '- 窗口起点已知、参考初始电状态、同一电芯；偏置不单独报告分类正确率，MSO1对电流读数偏置不敏感。',
        '', '## 窗口覆盖','',
        '|温度/℃|工况|600 s|1800 s|3600 s|','|---:|---|---:|---:|---:|']
    for (temp,cycle),group in coverage.groupby(['temperature_c','cycle']):
        counts = group.set_index('window_s').nonoverlapping_windows
        lines.append(f'|{temp}|{cycle}|{counts.get(600,0)}|{counts.get(1800,0)}|{counts.get(3600,0)}|')
    lines += ['',f"合计{audit['physical_evaluation_windows']}个按窗长计的评价窗口；这不是独立电芯数量。",
        '其中127个窗口有阈值，可作正式判决；0℃ UDDS的1个3600 s窗口没有同温度、同窗长的健康标定，未给正式判决。US06缺少的长窗不补齐。',
        '长窗健康标定量很小：10℃驾驶3600 s为2窗，25℃驾驶3600 s为1窗，10℃静置3600 s为3窗。一小时结果仅作个例，不能作为稳定性能保证。',
        '', '## R1：0.35℃环境界下的结果示例','',
        '按窗长合并工况；短路识别要求报警，配对识别另要求同窗健康不误报。表中区间为配对识别的Clopper–Pearson 95%二项参考区间。单电芯、相邻窗口与模型依赖限制其总体推断。','',
        '|窗口/s|电阻/Ω|短路报警 k/n|配对识别 k/n|95%参考区间|',
        '|---:|---:|---:|---:|---|']
    main = performance[(performance.bound_c == .35) & (performance.scenario == 'benign')]
    for r in main.itertuples():
        lines.append(f'|{r.window_s}|{r.resistance_ohm}|{r.isc_alarm_k}/{r.isc_alarm_n}|{r.paired_identification_k}/{r.paired_identification_n}|[{r.paired_identification_ci_low:.3f}, {r.paired_identification_ci_high:.3f}]|')
    lines += ['', '健康特异度每个窗口只计一次，不乘故障幅值数：','',
        '|窗口/s|场景|健康正确 k/n|健康误判|特异度|','|---:|---|---:|---:|---:|']
    for r in health[health.bound_c == .35].itertuples():
        lines.append(f'|{r.window_s}|{r.scenario}|{r.healthy_correct_k}/{r.healthy_n}|{r.false_isc}|{r.specificity:.3f}|')
    lines += ['', '## R2：逐窗预测与压力测试','',
        '使用先验κ=mean(V²)/hA、健康背景拟合b0、δ=√c/‖sa‖，计算R*=κ/(Δa−b0+δ)。不读取故障GLR结果来拟合准则。',
        'b0来自同窗配对健康背景，是本轮离线准则核查可用的参考量；真实故障发生后不一定能取得同一窗口的无故障背景，不能据此声称在线可直接获得b0。',
        '', 'benign表示原健康背景，未表示环境误差必为零；stress在故障及健康对照温度上同时减去Δa(1−exp(−t/τ))。',
        '必须区分：规定的最坏先验取b0=−Δa；实际压力测试保留已有健康背景，所以总环境形状偏移为b0−Δa。两者不总是相同。canonical_worst一致率与背景修正预测分别保留，不能选择其中较好者冒充唯一验证。',
        '', '|窗口/s|场景|规定准则一致次数/比较数|比例|对应物理窗口数|',
        '|---:|---|---:|---:|---:|']
    for r in agreement[agreement.bound_c == .35].itertuples():
        lines.append(f'|{r.window_s}|{r.scenario}|{r.agreed}/{r.comparisons}|{r.fraction:.3f}|{r.physical_windows}|')
    lines += ['', '每个物理窗口含9个短路电阻比较，因此比较次数不能当作独立窗口数。一致率同时包含“预测能识别且报警”和“预测不能识别且未报警”，不等于短路识别率；四类对照计数见prediction_confusion.csv。健康背景拟合超出设计环境界的记录仍保留，并用healthy_offset_inside_bound标记；准则在驾驶窗的共线近似误差另列，不承诺所有窗口均精确。',
        '', '## 核验与限制','',
        f"- 非重叠及标定/评价交叉检查：{audit['overlap_check_passed']}。",
        f"- 模型、协方差与运行代码哈希核对通过；统一阈值读回核对通过。",
        f"- 从原始记录重建{receipt['raw_temperature_stress_readbacks']}条代表性判分，包含原温度空间的压力响应；最大分数误差{receipt['max_score_absolute_error']:.3g}。",
        f"- 电流偏置与健康的MSO1分数差最大为{audit['bias_mso1_score_difference_max']:.3g}。这不代表偏置分类器有效。",
        '- 先验设计准则与注入使用同一基础模型，部分一致性由模型构造带来，不能替代真实故障或跨电芯检验。',
        '- 不重叠窗口仍可能相关；置信区间没有解决单电芯泛化问题。每小时误报率、在线完整隔离链未在此验证。',
        '- 本轮只完成R1、R2。R3工程对照、R4电压基线、R5结构变体、R6失配尚未在本轮执行。',
        '', '## 复现','', '```bash',
        'python -B -m unittest tests.check_required_revision tests.check_window_repair',
        'python -B experiments/run_required_revision.py --output results/window_diagnosis/required_revision_reproduction',
        'python -B tools/review_required_revision.py --output results/window_diagnosis/required_revision_reproduction',
        '```','', '主结果见performance_by_window.csv与healthy_specificity.csv；分工况见performance_by_condition.csv；R2见prior_predictions.csv、prediction_agreement.csv与scores.csv。']
    (output/'R1_R2_REVIEW.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    scores,calibration,receipt = readback(args.output)
    report(args.output,scores,calibration,receipt)
    print(json.dumps(receipt,indent=2))
