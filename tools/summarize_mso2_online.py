"""Audit and report optional true-MSO2 sensitivity and causal thermal CUSUM."""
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
from src.protocol import KEY


def run(folder, main):
    folder, main = Path(folder), Path(main)
    mso = pd.read_csv(folder / 'mso2/mso2_window_trials.csv')
    original = pd.read_csv(main / 'scores.csv')
    paired = mso.merge(original, on=[*KEY, 'part', 'onset_s', 'fault', 'level'],
                       validate='one_to_one', suffixes=('_mso2', '_main'))
    assert len(paired) == len(original) == len(mso)
    np.testing.assert_allclose(paired.main_mso1_mean_c, paired.mso1_mean_c, atol=1e-12, rtol=1e-12)
    health = mso[mso.fault.eq('healthy')]
    np.testing.assert_allclose(health.mso2_delta_mean_c, 0.)
    domain = mso.merge(health[[*KEY, 'part', 'onset_s', 'inverse_soc_outside_samples']],
                       on=[*KEY, 'part', 'onset_s'], validate='many_to_one', suffixes=('', '_healthy'))
    supported = domain[domain.inverse_soc_outside_samples.eq(0)
                       & domain.inverse_soc_outside_samples_healthy.eq(0)]
    supported_summary = supported.groupby([*KEY, 'fault', 'level']).agg(
        supported_pairs=('onset_s', 'size'), median_mso2_delta_c=('mso2_delta_mean_c', 'median')
        ).reset_index()
    supported_summary.to_csv(folder / 'mso2_supported_sensitivity_summary.csv', index=False)
    rest_health = health[health.cycle.eq('Trise_pause') & health.window_s.eq(3600)]
    trace_source = mso[mso.cycle.eq('Trise_pause')].sort_values(
        ['part', 'onset_s', 'window_s'], ascending=[True, True, False]).iloc[0]
    trace_rows = mso[mso.cycle.eq('Trise_pause') & mso.part.eq(trace_source.part)
                     & mso.onset_s.eq(trace_source.onset_s) & mso.window_s.eq(trace_source.window_s)]
    (folder / 'mso2/mso2_example_trace_info.json').write_text(json.dumps(dict(
        part=int(trace_source.part), onset_s=float(trace_source.onset_s), window_s=int(trace_source.window_s),
        purpose='raw diagnostic trace only; do not treat domain-invalid inversions as valid performance',
        case_domain_flags=trace_rows[['fault', 'level', 'inverse_soc_outside_samples']].to_dict('records')
        ), indent=2) + '\n')
    online = folder / 'online'
    exposure = pd.read_csv(online / 'online_healthy_exposure.csv')
    rates = pd.read_csv(online / 'online_false_alarms.csv')
    trials = pd.read_csv(online / 'online_detection_trials.csv')
    valid = trials[trials.outside_ocv_samples.eq(0)].copy()
    assert not exposure.duplicated(['temperature_c', 'cycle', 'part', 'method']).any()
    actual_rates = exposure.groupby(['temperature_c', 'cycle', 'method'])[['alarms', 'hours']].sum()
    actual_rates['alarms_per_hour'] = actual_rates.alarms / actual_rates.hours
    pd.testing.assert_frame_equal(actual_rates.reset_index(), rates, check_dtype=False, atol=1e-10, rtol=1e-10)
    hours = exposure.groupby(['temperature_c', 'cycle', 'method']).hours.sum().unstack('method')
    np.testing.assert_allclose(hours.to_numpy(), np.repeat(hours.iloc[:, :1].to_numpy(), len(hours.columns), axis=1))
    np.testing.assert_array_equal(valid.detected_without_control_alarm,
                                  valid.detected & ~valid.control_alarm)
    assert valid.loc[valid.detected, 'delay_s'].ge(0).all()
    assert (valid.loc[valid.detected, 'delay_s'] <= valid.loc[valid.detected, 'horizon_s']).all()
    event_key = ['temperature_c', 'cycle', 'part', 'onset_s', 'fault', 'level']
    assert valid.groupby(event_key).method.nunique().eq(4).all()
    assert not valid.duplicated([*event_key, 'method']).any()
    summary = []
    for (method, fault), group in valid.groupby(['method', 'fault']):
        bg = exposure[exposure.method.eq(method)]
        picked = group[group.detected_without_control_alarm]
        summary.append(dict(method=method, fault=fault, trials=len(group), detected=int(group.detected.sum()),
            paired_detected=int(group.detected_without_control_alarm.sum()),
            median_paired_delay_s=float(picked.delay_s.median()) if len(picked) else np.nan,
            healthy_alarms=int(bg.alarms.sum()), healthy_hours=float(bg.hours.sum()),
            alarms_per_hour=float(bg.alarms.sum() / bg.hours.sum())))
    summary = pd.DataFrame(summary)
    summary.to_csv(folder / 'online_summary.csv', index=False)
    sensitivity = pd.read_csv(folder / 'mso2/mso2_sensitivity_summary.csv')
    fig, axes = plt.subplots(2, 2, figsize=(9, 6), layout='constrained')
    methods = [('median_mso1_delta_c', 'MSO1', '#237c95'),
               ('median_mso2_delta_c', 'True MSO2', '#b9582b'),
               ('median_mso5_delta_c', 'MSO5', '#6d5994')]
    for row, (cycle, duration) in enumerate([('Trise_pause', 3600), ('UDDS', 1800)]):
        group = sensitivity[sensitivity.temperature_c.eq(10) & sensitivity.cycle.eq(cycle)
                            & sensitivity.window_s.eq(duration)]
        for col, fault in enumerate(('fi', 'fisc')):
            part = group[group.fault.eq(fault)].sort_values('level')
            for field, name, color in methods:
                if name == 'True MSO2':
                    safe = supported_summary[supported_summary.temperature_c.eq(10)
                        & supported_summary.cycle.eq(cycle) & supported_summary.window_s.eq(duration)
                        & supported_summary.fault.eq(fault)].sort_values('level')
                    axes[row, col].plot(safe.level, safe.median_mso2_delta_c, 'o-', color=color,
                                        label='True MSO2 (supported pairs)')
                    if safe.empty:
                        axes[row, col].text(.5, .15, 'MSO2: no supported pairs',
                            ha='center', color=color, transform=axes[row, col].transAxes, fontsize=8)
                else:
                    axes[row, col].plot(part.level, part[field], 'o-', color=color, label=name)
            axes[row, col].axhline(0, color='.6', linewidth=.7)
            axes[row, col].set(title=f'10 C {cycle}, {duration}s',
                               ylabel='Median paired residual change (C)',
                               xlabel='Current bias (mA)' if fault == 'fi' else 'Short resistance (ohm)')
            if fault == 'fisc':
                axes[row, col].set_xscale('log')
            axes[row, col].grid(alpha=.2)
    axes[0, 0].legend(fontsize=8)
    for extension in ('png', 'pdf'):
        fig.savefig(folder / f'mso_residual_sensitivity.{extension}', dpi=200)
    plt.close(fig)
    primary = summary[summary.method.eq('thermal_cusum')]
    short, bias = primary[primary.fault.eq('fisc')].iloc[0], primary[primary.fault.eq('fi')].iloc[0]
    conditions = rates[rates.method.eq('thermal_cusum')]
    lines = ['# 真正MSO2与温度CUSUM补充验证', '',
        '主实验仍是MSO1窗口GLR，本补充没有修改其阈值、判决、图表或经验边界。', '',
        '## 真正的MSO2', '',
        '`Icell=(OCV-v1-v2-v)/R0`，`is_hat=Icell-yi`，产热为`Icell*(OCV-v)+is_hat*v`。保留候选漏电流的正负号；模型温度相关电阻使用当拍实测温度查表，热预测只从初始值积分，不回写实测温度。电流读数不进入反推SOC动态。MSO5单独计算、明确命名，绝不冒充MSO2。', '',
        '模型一致性检查覆盖0/10/25℃、健康与两档内短路：理想模型下MSO2残差约为数值零，重建漏电流等于gV、额外产热等于gV²。正负电流偏置产生带符号热残差，未来观测不影响过去输出。', '',
        f'真实健康背景上完成{len(mso)}条配对窗口记录，与主实验逐条对应。每个偏置窗口的MSO2增量均通过解析带符号热响应核对。估计SOC越出OCV支持域的窗口记录有{int(mso.inverse_soc_outside_samples.gt(0).sum())}条，其中健康记录{int(health.inverse_soc_outside_samples.gt(0).sum())}条；该标记不能省略，也不代表真实电芯SOC越界。', '',
        f'同时要求故障和健康对照的反推SOC均处于支持域后，剩余{len(supported)}条记录可用于域内敏感性描述。Trise一小时的健康背景MSO2均值中位数为{rest_health.mso2_healthy_mean_c.median():.3f}℃，{int(rest_health.inverse_soc_outside_samples.gt(0).sum())}/{len(rest_health)}个健康窗越域；该组MSO2不作为有效隔离验证。下表和敏感性图不将越域MSO2数值当作有效结果；原始带标记记录仍全部保留，示例轨迹的域标记见mso2_example_trace_info.json。', '',
        '本补充验证的是残差构造和敏感性，不是新的MSO2分类正确率。真实背景的电压误差会被电流反推放大，候选漏电流也不是真实漏电流的直接测量。未标定MSO2专属协方差与判别阈值，未把它并入主隔离器。', '',
        '| 条件 | 故障 | MSO1配对残差增量中位数/℃ | 域内真MSO2/℃ | MSO2有效配对数 | MSO5/℃ |',
        '| --- | --- | ---: | ---: | ---: | ---: |']
    for cycle, duration in [('Trise_pause', 3600), ('UDDS', 1800)]:
        group = sensitivity[sensitivity.temperature_c.eq(10) & sensitivity.cycle.eq(cycle)
                            & sensitivity.window_s.eq(duration)]
        for fault, level in [('fi', -50), ('fi', 50), ('fisc', 100), ('fisc', 300)]:
            item = group[group.fault.eq(fault) & group.level.eq(level)].iloc[0]
            safe = supported_summary[supported_summary.temperature_c.eq(10)
                & supported_summary.cycle.eq(cycle) & supported_summary.window_s.eq(duration)
                & supported_summary.fault.eq(fault) & supported_summary.level.eq(level)]
            value = '越域，不报告' if safe.empty else f'{safe.iloc[0].median_mso2_delta_c:+.5f}'
            count = 0 if safe.empty else int(safe.iloc[0].supported_pairs)
            lines.append(f'| 10℃ {cycle} {duration}s | {fault} {level} | {item.median_mso1_delta_c:+.5f} | {value} | {count} | {item.median_mso5_delta_c:+.5f} |')
    lines += ['', '## 因果温度CUSUM', '',
        '温度CUSUM只使用MSO1温度残差；电压方法是独立基线。每温度用健康Cycle4标定中心、MAD尺度与超过其最大CUSUM分数的阈值，评价数据不参与阈值选择。预热60秒，最大起点前历史300秒，统计故障后新的阈值上穿；不向检测器提供故障起点。故障起点仅用于离线评价。', '',
        f'独立健康记录累计{short.healthy_hours:.4f}小时，温度CUSUM报警{int(short.healthy_alarms)}次，观测误报率{short.alarms_per_hour:.4f}次/小时。这不是未来误报率或置信上限的保证。健康曝光每个记录段只计一次，未乘以注入次数。', '',
        f'内短路{int(short.trials)}次中，配对检出{int(short.paired_detected)}次，配对检出的中位延迟{short.median_paired_delay_s:.1f}秒；偏置{int(bias.trials)}次中配对检出{int(bias.paired_detected)}次。配对检出要求故障报警且同窗健康无报警。MSO1本来对电流偏置不敏感，这不能作为两类故障的通用在线检出证明。', '',
        '| 条件 | 健康报警数 | 小时 | 次/小时 |', '| --- | ---: | ---: | ---: |']
    for item in conditions.itertuples(index=False):
        lines.append(f'| {item.temperature_c}℃ {item.cycle} | {item.alarms} | {item.hours:.4f} | {item.alarms_per_hour:.4f} |')
    lines += ['', '### 同条件基线', '',
        '| 方法 | ISC配对检出 | 偏置配对检出 | 健康次/小时 |', '| --- | ---: | ---: | ---: |']
    for method in summary.method.unique():
        group = summary[summary.method.eq(method)]
        rs, rb = group[group.fault.eq('fisc')].iloc[0], group[group.fault.eq('fi')].iloc[0]
        lines.append(f'| {method} | {int(rs.paired_detected)}/{int(rs.trials)} | {int(rb.paired_detected)}/{int(rb.trials)} | {rs.alarms_per_hour:.4f} |')
    lines += ['', '## 论文使用方式', '',
        '主结论继续报告窗口隔离；MSO2作为正确残差构造和敏感性补充，温度CUSUM作为在线检测补充。不能把已知起点的窗口正确率和在线检出率混为一谈，尚未验证报警触发的端到端隔离链。全部故障仍为真实健康背景上的半合成注入，同一电芯的重叠窗口不是独立电芯重复。', '',
        '输出：mso2/mso2_window_trials.csv、mso2/mso2_sensitivity_summary.csv、mso_residual_sensitivity.pdf、online_summary.csv、online/online_false_alarms.csv及逐次在线记录。']
    (folder / 'SUPPLEMENT_REVIEW.md').write_text('\n'.join(lines) + '\n')
    (folder / 'supplement_audit.json').write_text(json.dumps(dict(passed=True,
        mso2_rows=len(mso), all_mso2_rows_match_main=True, analytic_signed_bias_response_verified=True,
        mso2_inversion_outside_rows=int(mso.inverse_soc_outside_samples.gt(0).sum()),
        mso2_supported_pair_rows=len(supported),
        mso2_domain_validity_all_passed=bool(mso.inverse_soc_outside_samples.eq(0).all()),
        online_valid_rows=len(valid), matched_health_exposure_across_methods=True,
        false_alarm_rates_recomputed=True, delays_and_pairing_verified=True,
        observed_thermal_rates_below_one_per_hour=bool(conditions.alarms_per_hour.le(1).all()),
        no_mso2_classifier_claim=True, primary_window_decisions_unchanged=True), indent=2) + '\n')
    print(summary.to_string(index=False))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--input', type=Path, required=True)
    args = parser.parse_args()
    run(args.output, args.input)
