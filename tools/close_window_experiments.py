"""Final tables, figures and offline gap analysis for the original MSO1 method.

No thresholds are fitted or adjusted here. Counterfactuals use paired healthy
records only to investigate differences; they are not deployable diagnostics.
"""
import argparse
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.protocol import KEY, RESISTANCES, PREP
from src.evaluation import highest_contiguous
from src.experiment_data import datasets, nominal
from src.window_diagnosis import configure, windows_for, segment, feature
from src.diagnoser import thermal_window_glr
from src.model import simulate

CORE = [(10, 'Trise_pause'), (0, 'UDDS'), (10, 'UDDS'), (25, 'UDDS')]


def select(frame, temperature, cycle, duration=None):
    out = frame[frame.temperature_c.eq(temperature) & frame.cycle.eq(cycle)]
    return out if duration is None else out[out.window_s.eq(duration)]


def save(fig, folder, name):
    for extension in ('png', 'pdf'):
        fig.savefig(folder / f'{name}.{extension}', dpi=200)
    plt.close(fig)


def plots(folder, rates, bounds):
    fig, axes = plt.subplots(2, 2, figsize=(8.5, 6), sharex=True, sharey=True, layout='constrained')
    for ax, (temperature, cycle) in zip(axes.flat, CORE):
        group = select(rates, temperature, cycle)
        for duration, color in [(600, '#237c95'), (1800, '#b9582b'), (3600, '#6d5994')]:
            part = group[group.window_s.eq(duration) & group.fault.eq('fisc')].sort_values('level')
            ax.plot(part.level, part.paired_correct_fraction, 'o-', color=color,
                    label=f'{duration}s')
        ax.axhline(.9, color='.6', linestyle=':', linewidth=1)
        ax.set(title=f'{temperature} C {cycle}', xscale='log', ylim=(-.03, 1.03),
               xticks=RESISTANCES, xticklabels=[str(r) for r in RESISTANCES],
               xlabel='Short resistance (ohm)', ylabel='Paired correct fraction')
        ax.grid(alpha=.2)
    axes[0, 0].legend(fontsize=8)
    save(fig, folder, 'isolation_vs_resistance')
    fig, axes = plt.subplots(2, 2, figsize=(8.5, 6), sharex=True, sharey=True, layout='constrained')
    for ax, (temperature, cycle) in zip(axes.flat, CORE):
        group = select(rates, temperature, cycle)
        for resistance in RESISTANCES:
            part = group[group.fault.eq('fisc') & group.level.eq(resistance)].sort_values('window_s')
            ax.plot(part.window_s / 60, part.paired_correct_fraction, 'o-', label=f'{resistance} ohm')
        ax.axhline(.9, color='.6', linestyle=':', linewidth=1)
        ax.set(title=f'{temperature} C {cycle}', ylim=(-.03, 1.03), xticks=[10, 30, 60],
               xlabel='Window (min)', ylabel='Paired correct fraction')
        ax.grid(alpha=.2)
    axes[0, 0].legend(fontsize=7)
    save(fig, folder, 'isolation_vs_window')
    fig, axes = plt.subplots(2, 2, figsize=(8.5, 6), sharex=True, sharey=True, layout='constrained')
    for ax, (temperature, cycle) in zip(axes.flat, CORE):
        group = select(bounds, temperature, cycle).sort_values('window_s')
        for field, offset, color, label in [
            ('predicted', -.045, '#237c95', 'Eq.(7) nominal KL'),
            ('gaussian', 0., '#6d5994', 'Calibrated GLR Gaussian'),
            ('estimated', .045, '#b9582b', 'Observed injection')]:
            x = np.arange(len(group)) + offset
            y = group[f'{field}_boundary_ohm'].to_numpy().copy()
            states = group[f'{field}_status'].to_numpy()
            below = states == 'below_10'
            y[below] = 10
            ax.plot(x, y, color=color, alpha=.7, label=label)
            for mask, marker in [(below, 'v'), (states == 'within_grid', 'o'),
                                  (states == 'at_least_1000', '^')]:
                ax.scatter(x[mask], y[mask], color=color, marker=marker, s=24)
        for k, row in enumerate(group.itertuples(index=False)):
            if row.estimated_status == 'uncalibrated':
                ax.text(k, 16, 'No threshold', ha='center', fontsize=7, color='.4')
        ax.set(title=f'{temperature} C {cycle}', yscale='log', ylim=(7, 1500),
               xticks=[0, 1, 2], xticklabels=['600', '1800', '3600'],
               yticks=RESISTANCES, yticklabels=[str(r) for r in RESISTANCES],
               xlabel='Window (s)', ylabel='Largest passing tested resistance (ohm)')
        ax.grid(alpha=.2)
    axes[0, 0].legend(fontsize=6.5)
    save(fig, folder, 'figure6_prediction_vs_injection')


def gap_analysis(folder, scores):
    """Replay median-health-residual onset per core cell, not a selected success.

    Fixed selection rule; no change to classifier. Compare actual residual,
    removal of its healthy ambient-like component, and full healthy subtraction.
    The last operation removes measurement noise as well as model error.
    """
    pretest = pd.read_csv(PREP / 'pretest_ambient_estimates.csv').set_index(['temperature_c', 'cycle'])
    healthy = scores[scores.fault.eq('healthy')]
    rows = []
    for record, frame, _ in datasets():
        temperature, cycle = record['temperature_c'], record['cycle']
        if (temperature, cycle) not in CORE:
            continue
        frame, p, ocv, _ = configure(record, frame, pretest)
        parts = list(windows_for(frame, p, ocv))
        for duration in (600, 1800, 3600):
            group = select(healthy, temperature, cycle, duration)
            if group.empty:
                continue
            order = (group.healthy_mean_c - group.healthy_mean_c.median()).abs().sort_values().index
            chosen = group.loc[order[0]]
            part = parts[int(chosen.part)]
            start = int(np.searchsorted(part[0], chosen.onset_s))
            window = segment(part, start, duration)
            time, current, ambient_input, voltage, measured, initial = window
            columns, healthy_residual = feature(window, p, ocv, temperature, duration)
            yh, a, _ = columns
            offset = float(yh @ a / (a @ a))
            base = nominal(time, current, ambient_input, p, ocv, initial)
            for resistance in RESISTANCES:
                fault = simulate(time, current, ambient_input, p, ocv, soc0=initial[0],
                                 polarization0=initial[1:3], temperature0=initial[3],
                                 faults={'fisc': 1 / resistance})
                vm = voltage + fault.voltage_v.to_numpy() - base.voltage_v.to_numpy()
                ym = measured + fault.temperature_measurement_c.to_numpy() - base.temperature_measurement_c.to_numpy()
                (yf, af, sf), fault_residual = feature(
                    (time, current, ambient_input, vm, ym, initial), p, ocv, temperature, duration)
                limit = float(chosen.bound_c)
                full = thermal_window_glr(yf, af, sf, limit)[0]
                no_ambient_background = thermal_window_glr(yf - offset * a, af, sf, limit)[0]
                signal_only = thermal_window_glr(yf - yh, af, sf, limit)[0]
                adverse_environment = thermal_window_glr(yf - yh - limit * a, af, sf, limit)[0]
                original = select(scores, temperature, cycle, duration)
                original = original[original.onset_s.eq(chosen.onset_s) & original.fault.eq('fisc')
                                    & original.level.eq(resistance)].iloc[0]
                np.testing.assert_allclose(full, original.score, rtol=1e-7, atol=1e-7)
                threshold = float(chosen.threshold)
                def classified(value):
                    return None if np.isnan(threshold) else bool(value > threshold)
                delta = yf - yh
                _, _, healthy_short = columns
                relative_error = np.linalg.norm(delta - healthy_short / resistance) / max(np.linalg.norm(delta), 1e-12)
                rows.append(dict(temperature_c=temperature, cycle=cycle, window_s=duration,
                    onset_s=chosen.onset_s, resistance_ohm=resistance,
                    healthy_mean_c=float(healthy_residual[1:].mean()),
                    fault_increment_mean_c=float((fault_residual - healthy_residual)[1:].mean()),
                    healthy_unbounded_ambient_fit_c=offset, bound_c=limit, threshold=threshold,
                    full_score=full, score_without_healthy_ambient_component=no_ambient_background,
                    score_without_entire_healthy_residual=signal_only,
                    signal_only_score_at_negative_ambient_bound=adverse_environment,
                    full_classified_isc=classified(full),
                    without_ambient_classified_isc=classified(no_ambient_background),
                    signal_only_classified_isc=classified(signal_only),
                    linear_signature_relative_whitened_error=relative_error))
            print(f'Gap audit: {temperature}C {cycle} {duration}s', flush=True)
    result = pd.DataFrame(rows)
    result.to_csv(folder / 'representative_gap_audit.csv', index=False)
    return result


def write_report(folder, scores, rates, bounds, background, gap, overlap):
    coverage = pd.read_csv(folder / 'coverage.csv')
    healthy = scores[scores.fault.eq('healthy')]
    def show(value, state):
        return ({'within_grid': f'{value:g}Ω', 'at_least_1000': '达到扫描上限1000Ω',
                 'below_10': '从10Ω起未连续通过', 'uncalibrated': '未标定',
                 'insufficient_coverage': '样本不足', 'no_eligible_windows': '无合格窗口',
                 'insufficient_valid_injections': '有效注入不足'}.get(state, state))
    classified = healthy.threshold.notna()
    false = healthy.decision.eq('fisc')
    lines = ['# 原MSO1方案全量实验与收尾分析', '',
        '## 执行范围', '',
        f'已完成{len(coverage)}个温度／工况／窗口组合的可用数据计算，共{len(scores)}条评分、{len(healthy)}个健康配对窗。内短路10/30/100/300/1000Ω，电流偏置±10/25/50/100mA；窗口600/1800/3600秒。只包含两类目标故障，未运行在线检测或引入其他诊断方案。', '',
        f'其中{int(coverage.enrolled.eq(20).sum())}组有20个起点；{int((coverage.enrolled.eq(20) & coverage.calibrated).sum())}组同时有阈值。未标定和数据不足的格子均保留，不补造数据。已分类健康窗中误判{int(false.sum())}/{int(classified.sum())}；这是逐窗口比例，不是每小时误报率，重叠窗口也不是独立样本。', '',
        '## 论点3可以支持的结论', '',
        '结构模型支持两类故障在加入热通道后可隔离；本实验在真实健康记录上进行模型差分故障注入，验证方法在具体工况下能达到的经验隔离范围。实际通过不等于任意条件下可靠，未通过不等于物理上不可区分。', '',
        '经验边界按至少20个有效起点、配对正确率≥90%，从10Ω起连续通过的最大已测试电阻确定。配对正确要求短路窗判对且同窗健康不误判。边界是离散档位，不能当作精确物理极限。MSO1对电流读数偏置不敏感，偏置判决以已知两类目标故障之一发生为条件。', '',
        '| 条件 | 窗口/s | N | 式(7)名义KL边界 | 实际GLR的Gaussian参照 | 注入经验边界 |',
        '| --- | ---: | ---: | --- | --- | --- |']
    for row in bounds.itertuples(index=False):
        lines.append(f'| {row.temperature_c}℃ {row.cycle} | {row.window_s} | {row.enrolled} | '
                     f'{show(row.predicted_boundary_ohm, row.predicted_status)} | '
                     f'{show(row.gaussian_boundary_ohm, row.gaussian_status)} | '
                     f'{show(row.estimated_boundary_ohm, row.estimated_status)} |')
    lines += ['', '## 预测与实际为什么不同', '',
        '当前式(7)列使用同窗MSO1温度响应、Cycle3温度边缘有色协方差及2Δa相对环境界；原第3周V+T／0.70℃预测保留在predictions.csv的week3_reference字段，不混为同一条边界。', '',
        '式(7)名义KL门槛沿用原设计值；实际检验使用健康窗经验阈值。因此另列实际GLR的Gaussian功效参照：每窗8192次，在环境偏移{-Δa,0,+Δa}三点取最差配对功效，至少90%的起点达到90%功效才算通过。三点并非连续环境范围的严格最差证明。这些不同判据不能当作完全相同的统计指标。', '',
        '实际记录处于固定环境并包含健康模型残差，保守Gaussian预测则按三点最差环境和局部线性响应计算。差异不能直接归为理论公式错误，也不能仅凭温度偏差存在就全部归因于模型误差。', '',
        '### 健康背景的定量证据', '',
        '| 条件 | 窗口/s | 健康温度残差均值的中位数/℃ | 标定Δa/℃ | GLR阈值 |',
        '| --- | ---: | ---: | ---: | ---: |']
    for row in background.itertuples(index=False):
        if (row.temperature_c, row.cycle) in CORE:
            threshold = '未标定' if pd.isna(row.threshold) else f'{row.threshold:.6g}'
            lines.append(f'| {row.temperature_c}℃ {row.cycle} | {row.window_s} | {row.median_temperature_bias_c:+.4f} | {row.bound_c:.4f} | {threshold} |')
    valid_gap = gap[gap.threshold.notna()].copy()
    changed = valid_gap.full_classified_isc.ne(valid_gap.without_ambient_classified_isc)
    changed_all = valid_gap.full_classified_isc.ne(valid_gap.signal_only_classified_isc)
    lines += ['',
        f'对每个核心工况／窗口，按健康残差均值最接近组中位数的固定规则选择一个代表起点，共复核{len(gap)}个故障响应。重新计算的分数与全量记录一致；未按成功或失败挑样。', '',
        f'在{len(valid_gap)}个有阈值的代表性故障响应中，离线去掉健康残差的环境形状投影后，{int(changed.sum())}个判决改变；去掉整个同窗健康残差后，{int(changed_all.sum())}个判决改变。前者支持环境形状健康背景参与判决；后者同时去掉模型误差和测量噪声，不能解读成仅修正温度偏差后的性能。两种操作均使用健康对照，只用于解释，绝不计入报告正确率。', '',
        '详细逐次分数、平均故障温升、健康背景拟合及局部线性响应误差见representative_gap_audit.csv。代表性反事实不能外推为全体性能，也不能取代真实独立故障试验。', '',
        '### 两个具体复核例子', '']
    cold = gap[gap.temperature_c.eq(0) & gap.cycle.eq('UDDS') & gap.window_s.eq(1800)
               & gap.resistance_ohm.eq(1000)].iloc[0]
    rest = gap[gap.cycle.eq('Trise_pause') & gap.window_s.eq(3600)
               & gap.resistance_ohm.eq(100)].iloc[0]
    lines += [
        f'0℃ UDDS半小时1000Ω的代表窗：健康残差均值{cold.healthy_mean_c:+.4f}℃，故障增量均值{cold.fault_increment_mean_c:+.4f}℃。原分数{cold.full_score:.4f}高于阈值{cold.threshold:.4f}；去掉健康背景的环境形状投影后降至{cold.score_without_healthy_ambient_component:.4f}，判决改变。这为该样本的表面远边界受到健康背景促进提供了直接的离线证据，不能将1000Ω结果泛化。', '',
        f'Trise一小时100Ω代表窗：原分数{rest.full_score:.4f}，去掉整个健康残差后仍有{rest.score_without_entire_healthy_residual:.4f}，均超过阈值{rest.threshold:.4f}。因此该样本并非仅靠健康背景才判对。将同一故障增量置于-Δa环境响应的无噪声离线压力场景，分数变为{rest.signal_only_score_at_negative_ambient_bound:.4f}。这展示了实际记录条件与最差环境参照的差别；该场景是诊断分析，不是新增实测结果。', '',
        '## 必须保留的限制', '',
        '- 0℃、25℃ UDDS一小时没有阈值，不作正式隔离结论。US06长窗口按coverage.csv标注缺失或不足。',
        '- 0℃ UDDS半小时达到1000Ω扫描上限，但起点高度重叠且健康温度背景明显，不能宣称普遍能隔离1000Ω。重叠量见window_overlap.csv。',
        '- Trise半小时与一小时采用不同健康标定：不同Δa和阈值会改变弱短路通过率，不能把一小时边界较低解释成物理信息随时间减少。',
        '- Trise一小时的130个标定窗来自两个预留静置块；重叠取窗扩展相位覆盖，没有增加独立电芯或独立静置块数量。',
        '- 其一小时阈值为健康实测GLR的99%分位与健康拟合零故障Gaussian模拟99%分位的较大者；不是健康虚警率1%的实证保证。其他窗口保留原健康经验标定。',
        '- 同一电芯、已知故障起点、参考初始电状态、半合成注入构成当前验证条件，不能宣称真实内短路实测、跨电芯泛化或在线端到端诊断已验证。', '',
        '## 可用于论文的表述', '',
        '在已知故障起点且候选为电流偏置与内短路的条件下，基于MSO1温度残差的有色噪声窗口检验在部分工况中实现了目标故障的条件隔离。经验边界随工况、窗口及健康标定变化。离线诊断表明健康背景可以改变部分判决，实际环境与最差环境参照也有差别；局部响应近似误差已单独记录，其贡献尚不能与其他因素完全分离。现有数据支持方法特定的经验能力范围，尚不支持统一的物理不可区分极限。', '',
        '## 文件与图', '',
        '- isolation_performance.csv：所有故障幅值的正确率；healthy_false_isc.csv：健康误判。',
        '- boundary_comparison_all_criteria.csv与图6：三种判据的边界对比。',
        '- isolation_vs_resistance、isolation_vs_window：正确率随电阻及窗口变化。',
        '- representative_gap_audit.csv：代表性残差反事实与线性近似诊断。',
        '- closing_audit.json：结果审计及已审阅小批一致性。', '',
        '原main目录、小批结果和旧图保留；本目录是修复后的全量结果。不上传GitHub，不重新运行次要在线实验。']
    (folder / 'FULL_REVIEW.md').write_text('\n'.join(lines) + '\n')


def close(folder):
    folder = Path(folder)
    scores = pd.read_csv(folder / 'scores.csv')
    predictions = pd.read_csv(folder / 'predictions.csv')
    coverage = pd.read_csv(folder / 'coverage.csv')
    rates = pd.read_csv(folder / 'isolation_performance.csv')
    bounds = pd.read_csv(folder / 'predicted_observed_boundary.csv')
    healthy = scores[scores.fault.eq('healthy')]
    gaussian = []
    for cell in coverage.itertuples(index=False):
        part = select(predictions, cell.temperature_c, cell.cycle, cell.window_s)
        if part.empty:
            boundary, state = np.nan, 'no_eligible_windows'
        elif not cell.calibrated:
            boundary, state = np.nan, 'uncalibrated'
        else:
            passing = [(part[f'paired_power_R{r}'] >= .9).mean() >= .9 for r in RESISTANCES]
            boundary, state = highest_contiguous(passing)
        gaussian.append(dict(zip(KEY, (cell.temperature_c, cell.cycle, cell.window_s)),
                             gaussian_boundary_ohm=boundary, gaussian_status=state))
    bounds = bounds.merge(pd.DataFrame(gaussian), on=KEY, validate='one_to_one')
    bounds.to_csv(folder / 'boundary_comparison_all_criteria.csv', index=False)
    background = healthy.groupby(KEY).agg(n=('score', 'size'),
        median_temperature_bias_c=('healthy_mean_c', 'median'), min_temperature_bias_c=('healthy_mean_c', 'min'),
        max_temperature_bias_c=('healthy_mean_c', 'max'), median_h0_offset_c=('h0_offset_c', 'median'),
        bound_c=('bound_c', 'first'), threshold=('threshold', 'first')).reset_index()
    background.to_csv(folder / 'healthy_background_summary.csv', index=False)
    overlap = []
    for values, group in healthy.groupby(KEY):
        union = 0.
        for _, part in group.groupby('part'):
            end = -np.inf
            for row in part.sort_values('onset_s').itertuples(index=False):
                stop = row.onset_s + row.window_s
                union += max(0., stop - max(row.onset_s, end))
                end = max(end, stop)
        overlap.append(dict(zip(KEY, values), windows=len(group), unique_time_s=union,
                            sum_window_time_s=float(group.window_s.sum()),
                            unique_time_fraction=union / group.window_s.sum()))
    overlap = pd.DataFrame(overlap)
    overlap.to_csv(folder / 'window_overlap.csv', index=False)
    plots(folder, rates, bounds)
    gap = gap_analysis(folder, scores)
    # Full run must reproduce the previously reviewed subset on identical onsets.
    pilot = pd.read_csv(ROOT / 'results/window_diagnosis/pilot_repair_20261207/scores.csv')
    paired = pilot.merge(scores, on=[*KEY, 'onset_s', 'fault', 'level'],
                         suffixes=('_pilot', '_full'), validate='one_to_one')
    assert len(paired) == len(pilot)
    np.testing.assert_allclose(paired.score_pilot, paired.score_full, rtol=1e-10, atol=1e-10, equal_nan=True)
    assert paired.decision_pilot.equals(paired.decision_full)
    write_report(folder, scores, rates, bounds, background, gap, overlap)
    (folder / 'closing_audit.json').write_text(json.dumps(dict(passed=True,
        reviewed_subset_rows_matched=len(paired), representative_counterfactuals=len(gap),
        representative_scores_reproduce_full_run=True, thresholds_changed_during_analysis=False,
        counterfactuals_are_offline_only=True, online_rerun=False), indent=2) + '\n')
    print(bounds[[*KEY, 'estimated_boundary_ohm', 'estimated_status', 'gaussian_boundary_ohm', 'gaussian_status']].to_string(index=False))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    close(parser.parse_args().output)
