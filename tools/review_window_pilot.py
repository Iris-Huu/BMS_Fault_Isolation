"""Read and audit the requested MSO1 small batch; never starts experiments."""
import argparse
import json
import os
from pathlib import Path
import sys
import tempfile

os.environ.setdefault('MPLCONFIGDIR', tempfile.mkdtemp(prefix='bms_pilot_mpl_'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.protocol import BIASES, KEY


def review(folder):
    folder = Path(folder)
    scores = pd.read_csv(folder / 'scores.csv')
    predictions = pd.read_csv(folder / 'predictions.csv')
    coverage = pd.read_csv(folder / 'coverage.csv')
    healthy = scores[scores.fault.eq('healthy')]
    assert not scores.duplicated([*KEY, 'onset_s', 'fault', 'level']).any()
    assert scores.groupby([*KEY, 'onset_s']).size().eq(11).all()
    assert set(scores[scores.fault.eq('fi')].level) == set(BIASES)
    assert set(scores[scores.fault.eq('fisc')].level) == {100, 300}
    paired = scores.merge(healthy[[*KEY, 'onset_s', 'score']],
                          on=[*KEY, 'onset_s'], validate='many_to_one', suffixes=('', '_control'))
    np.testing.assert_array_equal(paired.healthy_score, paired.score_control)
    bias = scores[scores.fault.eq('fi')]
    np.testing.assert_array_equal(bias.score, bias.healthy_score)
    assert len(healthy) == coverage.enrolled.sum()
    assert not predictions.duplicated([*KEY, 'onset_s']).any()
    assert set(map(tuple, predictions[[*KEY, 'onset_s']].to_numpy())) == set(
        map(tuple, healthy[[*KEY, 'onset_s']].to_numpy()))
    valid = scores.threshold.notna() & scores.score.notna()
    np.testing.assert_array_equal(scores.loc[valid, 'decision'].eq('fisc'),
                                  scores.loc[valid, 'score'] > scores.loc[valid, 'threshold'])
    assert scores.loc[scores.threshold.isna(), 'decision'].isin(['uncalibrated', 'outside_ocv']).all()
    previous = pd.read_csv(ROOT / 'results/window_diagnosis/main/scores.csv')
    previous = previous[previous.fault.eq('healthy')]
    settings = json.loads((folder / 'settings.json').read_text())
    reserved = [source for source in settings['sources']
                if source.get('role') == 'healthy_calibration' and source.get('cycle') == 'Trise_pause']
    for row in healthy[healthy.cycle.eq('Trise_pause')].itertuples(index=False):
        assert all(row.onset_s + row.window_s < source['start_s'] or row.onset_s > source['end_s']
                   for source in reserved), 'Calibration/evaluation block overlap'
    rows = []
    for cell in coverage.to_dict('records'):
        def select(frame):
            return frame[np.logical_and.reduce([frame[k].eq(cell[k]) for k in KEY])]
        sample, old, pred = select(scores), select(previous), select(predictions)
        h = sample[sample.fault.eq('healthy')]
        assert set(h.onset_s) == set(old.onset_s), 'Evaluation onset cohort changed'
        for fault, level in [('fisc', 100), ('fisc', 300), *[('fi', b) for b in BIASES]]:
            part = sample[sample.fault.eq(fault) & sample.level.eq(level)]
            valid = part.threshold.notna() & part.score.notna()
            correct = part.decision.eq('fisc' if fault == 'fisc' else 'fi_if_fault_known') & valid
            paired_correct = correct & part.healthy_isc.eq(False)
            row = {k: cell[k] for k in KEY}
            row.update(fault=fault, level=level, enrolled=len(part), valid=int(valid.sum()),
                       correct=int(correct.sum()), paired_correct=int(paired_correct.sum()),
                       paired_fraction=float(paired_correct.sum() / valid.sum()) if valid.any() else np.nan,
                       healthy_false_isc=int(h.decision.eq('fisc').sum()),
                       healthy_classified=int(h.threshold.notna().sum()),
                       old_healthy_false_isc=int(old.decision.eq('fisc').sum()),
                       bound_c=cell['bound_c'], threshold=cell['threshold'])
            if fault == 'fisc':
                row.update(predicted_D_median=pred[f'D_R{level}'].median(),
                           gaussian_paired_power_median=pred[f'paired_power_R{level}'].median())
            rows.append(row)
    rates = pd.DataFrame(rows)
    rates.to_csv(folder / 'focused_performance.csv', index=False)
    subset = rates[rates.fault.eq('fisc')]
    fig, axes = plt.subplots(2, 2, figsize=(8.5, 6), sharex=True, sharey=True, layout='constrained')
    for ax, (cycle, temperature) in zip(axes.flat, [('Trise_pause', 10), ('UDDS', 0), ('UDDS', 10), ('UDDS', 25)]):
        group = subset[subset.cycle.eq(cycle) & subset.temperature_c.eq(temperature)]
        for resistance, color in [(100, '#236d87'), (300, '#b95e28')]:
            part = group[group.level.eq(resistance)].sort_values('window_s')
            ax.plot(part.window_s / 60, part.paired_fraction, 'o-', color=color,
                    label=f'{resistance} ohm observed')
            ax.plot(part.window_s / 60, part.gaussian_paired_power_median, 'x--', color=color,
                    label=f'{resistance} ohm Gaussian prediction')
        ax.axhline(.9, color='.6', linestyle=':', linewidth=1)
        ax.set(title=f'{temperature} C {cycle}', xticks=[30, 60], ylim=(-.03, 1.03),
               xlabel='Window (min)', ylabel='Paired correct fraction')
        ax.grid(alpha=.2)
        if cycle == 'UDDS' and temperature in (0, 25):
            ax.text(.98, .5, '60 min: not calibrated', transform=ax.transAxes,
                    ha='right', color='.4', fontsize=9)
    axes[0, 0].legend(fontsize=7)
    for suffix in ('png', 'pdf'):
        fig.savefig(folder / f'focused_prediction_vs_observed.{suffix}', dpi=180)
    plt.close(fig)
    checks = dict(passed=True, score_rows=len(scores), healthy_pairs=len(healthy),
                  same_evaluation_onsets_as_original=True, all_faults_share_controls=True,
                  biases_equal_healthy_mso1=True, calibrated_decisions_match_scores=True,
                  full_resistance_grid_run=False, online_run=False)
    (folder / 'focused_audit.json').write_text(json.dumps(checks, indent=2) + '\n')
    lines = ['# MSO1重点组小批验证', '',
             '本次只运行Trise 3600秒与UDDS 1800/3600秒；仅注入100/300Ω、8档电流偏置并配同窗健康对照。没有运行其他电阻、US06或在线实验。', '',
             '评价起点与原实验一致。Trise第1、3长静置块共同用于健康标定，60秒间隔取窗；第2、4块用于评价。重叠窗口不是独立重复，健康标定仍只有两个独立静置块。', '',
             'Δa取健康拟合|a|的99%分位。阈值取健康实测GLR的99%分位与健康拟合零故障模型在原Cycle3协方差下模拟99%分位中的较大值。零故障模拟8192次/窗，未向实测残差额外叠加噪声。这不是健康虚警率1%的实证保证。', '',
             '预测使用同一MSO1温度协方差、同窗gV²响应和2Δa相对环境界；原第3周V+T预测仅保留在week3_reference字段。Gaussian功效采用实际GLR阈值与配对共同噪声，在{-Δa,0,+Δa}三点取最差，不是连续环境范围的严格最差功效。', '',
             '| 条件 | 窗口/s | 电阻/Ω | 有效/N | 原始正确 | 配对正确 | 健康误判（原→现） |',
             '| --- | ---: | ---: | ---: | ---: | ---: | ---: |']
    for row in subset.to_dict('records'):
        count = str(row['correct']) if row['valid'] else '未标定'
        paired_count = str(row['paired_correct']) if row['valid'] else '未标定'
        false_count = f"{row['old_healthy_false_isc']}→{row['healthy_false_isc']}" if row['healthy_classified'] else '未标定'
        lines.append(f"| {row['temperature_c']}C {row['cycle']} | {row['window_s']} | {row['level']} | {row['valid']}/{row['enrolled']} | {count} | {paired_count} | {false_count} |")
    lines += ['', '未标定组不报告隔离率。只测100/300Ω不能确定完整电阻扫描边界。偏置判决以已知两类目标故障之一发生为条件；MSO1本身不能区分健康与电流偏置。实际健康残差包含均值与模型迁移误差；预测功效只是在Gaussian与局部响应假设下的参照。', '',
              '下一步先查看本小批结果，再决定是否运行全量；本脚本不会启动全量实验。']
    trise = subset[subset.cycle.eq('Trise_pause')].set_index('level')
    first, second = trise.loc[100], trise.loc[300]
    lines += ['', '## 本批发现', '',
              f"Trise一小时100Ω配对正确{int(first.paired_correct)}/{int(first.valid)}，300Ω为{int(second.paired_correct)}/{int(second.valid)}；同窗健康误判由原{int(first.old_healthy_false_isc)}/20变为{int(first.healthy_false_isc)}/20。Δa={first.bound_c:.6f}℃，阈值={first.threshold:.6f}。标定变化全部来自预留健康块及固定Cycle3零故障模型，未用评价结果选择。", '',
              f"Trise100Ω三点最差Gaussian预测功效中位数为{first.gaussian_paired_power_median:.1%}，实际配对正确率为{first.paired_fraction:.1%}。两者分别是环境最差参照和实际固定环境及健康残差下的记录结果，不是同一总体概率。当前不能声称理论边界已准确验证，不能单独归因于某个模型误差。"]
    (folder / 'FOCUSED_REVIEW.md').write_text('\n'.join(lines) + '\n')
    print(subset[['temperature_c', 'cycle', 'window_s', 'level', 'valid', 'paired_correct',
                  'healthy_false_isc', 'old_healthy_false_isc']].to_string(index=False))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    review(parser.parse_args().output)
