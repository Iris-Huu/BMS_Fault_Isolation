"""Render review figures from frozen December 8 result tables; no new trials."""
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.preparation import file_digest

R12 = ROOT/'results/window_diagnosis/required_revision_20261208'
R34 = ROOT/'results/window_diagnosis/design_voltage_revision_20261208'
OUT = ROOT/'results/window_diagnosis/revision_figures_20261208'


def save(fig,name):
    fig.savefig(OUT/(name+'.png'),dpi=190,facecolor='white')
    fig.savefig(OUT/(name+'.pdf'),facecolor='white')
    plt.close(fig)


def performance():
    table = pd.read_csv(R34/'baseline_comparison.csv')
    table = table[(table.bound_c == .35)&(table.scenario == 'benign')]
    fig,axes = plt.subplots(1,3,figsize=(12,4.4))
    for ax,duration in zip(axes,(600,1800,3600)):
        for method,color,label in [('thermal_mso1_glr','#007f80','MSO1 temperature GLR'),
                                  ('voltage_glr','#bd5b19','Voltage-only GLR')]:
            group = table[(table.window_s == duration)&(table.method == method)].sort_values('resistance_ohm')
            ax.plot(group.resistance_ohm,100*group.fraction,'o-',color=color,label=label,lw=1.8,ms=4)
        n = int(group.n.iloc[0])
        ax.set(xscale='log',ylim=(-3,103),title=f'{duration//60} min | n = {n} windows',
               xlabel='Injected short resistance (ohm)')
        ax.set_xticks([10,30,100,300,1000],['10','30','100','300','1000'])
        ax.grid(alpha=.22)
    axes[0].set_ylabel('Paired ISC identification (%)')
    fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',
               bbox_to_anchor=(.5,.92),ncol=2,fontsize=9,frameon=False)
    fig.suptitle('Same-window comparison at ambient half-width 0.35 C',fontsize=13)
    fig.text(.5,.04,'Paired success: fault alarm AND no matched healthy alarm. Different durations reuse records.\n'
        'Single cell; model-differential injections. One-hour results have very small n. Confidence intervals are in the CSV.',
        ha='center',fontsize=8)
    fig.subplots_adjust(left=.07,right=.99,top=.81,bottom=.24,wspace=.24)
    save(fig,'r1_r4_same_window_identification')


def agreement():
    frame = pd.read_csv(R12/'prediction_confusion.csv')
    frame = frame[frame.bound_c == .35]
    fig,axes = plt.subplots(1,2,figsize=(9,5.2))
    for ax,scenario,title in zip(axes,('benign','stress'),('Original healthy background','Temperature stress')):
        s = frame[frame.scenario == scenario]
        matrix = np.array([[s.predicted_no_actual_no.sum(),s.predicted_no_actual_yes.sum()],
                           [s.predicted_yes_actual_no.sum(),s.predicted_yes_actual_yes.sum()]],dtype=int)
        ax.imshow(matrix,cmap='Blues',vmin=0,vmax=matrix.max()*1.25)
        total = matrix.sum()
        for (r,c),value in np.ndenumerate(matrix):
            ax.text(c,r,f'{value}\n({value/total:.1%})',ha='center',va='center',fontsize=12,
                    color='white' if value>matrix.max()*.65 else '#102d48')
        ax.set_xticks([0,1],['No ISC alarm','ISC alarm'])
        ax.set_yticks([0,1],['Below criterion','Meets criterion'])
        ax.set_title(f'{title}\nAgreement {np.trace(matrix)}/{total} ({np.trace(matrix)/total:.1%})',fontsize=11)
        ax.set_xlabel('Observed GLR decision')
        ax.set_ylabel('Design-rule prediction')
    fig.suptitle('R2 prediction agreement | ambient half-width 0.35 C',fontsize=13)
    fig.text(.5,.035,'Counts are window x resistance comparisons (127 windows x 9 levels), not independent replications.\n'
        'Stress uses the requested canonical prior b0 = -Delta; observed stress retains the original healthy background.\n'
        'A correct negative prediction counts as agreement; this is NOT the ISC identification rate.',ha='center',fontsize=8)
    fig.subplots_adjust(left=.1,right=.98,top=.81,bottom=.27,wspace=.35)
    save(fig,'r2_prediction_confusion')


def design():
    prior = pd.read_csv(R34/'prior_boundary_windows.csv')
    prior = prior[prior.window_s == 3600]
    engineering = pd.read_csv(R34/'engineering_precision_summary.csv')
    engineering = engineering[engineering.window_s == 3600]
    fig,axes = plt.subplots(1,3,figsize=(13,4.6))
    for ax,rest,title in zip(axes[:2],(False,True),('Driving | 3 conditional windows','Rest | 4 conditional windows')):
        group = prior[prior.cycle.eq('Trise_pause') == rest]
        med = group.groupby('bound_c')[['joint_kl_boundary_ohm','voltage_kl_boundary_ohm',
                                        'mean_rule_worst_boundary_ohm']].median()
        low = group.groupby('bound_c').joint_kl_boundary_ohm.min()
        high = group.groupby('bound_c').joint_kl_boundary_ohm.max()
        ax.fill_between(med.index,low,high,color='#007f80',alpha=.14,label='V+T window range')
        ax.plot(med.index,med.joint_kl_boundary_ohm,'o-',color='#007f80',label='V+T KL (median)',ms=4)
        ax.plot(med.index,med.mean_rule_worst_boundary_ohm,'s--',color='#6d4aa2',label='Prior mean rule (median)',ms=4)
        if rest:
            ax.axhline(10,color='#bd5b19',ls=':',label='V only: below 10 ohm scan floor')
        else:
            ax.plot(med.index,med.voltage_kl_boundary_ohm,'o-',color='#bd5b19',label='V-only KL (median)',ms=4)
        ax.set(xlabel='Ambient half-width Delta (C)',ylabel='Nominal resistance boundary (ohm)',
               title=title,ylim=(0,275))
        ax.grid(alpha=.2)
        ax.legend(fontsize=7,loc='upper right')
    ax = axes[2]
    feasible = engineering[engineering.feasible_windows > 0]
    ax.errorbar(feasible.target_resistance_ohm,feasible.required_halfwidth_median_c,
        yerr=[feasible.required_halfwidth_median_c-feasible.required_halfwidth_min_c,
              feasible.required_halfwidth_max_c-feasible.required_halfwidth_median_c],
        fmt='o-',color='#007f80',capsize=3)
    for row in engineering.itertuples():
        if row.feasible_windows:
            ax.annotate(f'{row.feasible_windows}/{row.windows}',
                (row.target_resistance_ohm,row.required_halfwidth_max_c),xytext=(0,6),
                textcoords='offset points',ha='center',fontsize=8)
        else:
            ax.plot(row.target_resistance_ohm,0.,'x',color='#bd5b19')
            ax.annotate(f'0/{row.windows}',(row.target_resistance_ohm,0.),xytext=(0,8),
                textcoords='offset points',ha='center',fontsize=8)
    ax.set(xscale='log',xlabel='Target short resistance (ohm)',
           ylabel='Maximum ambient half-width (C)',title='Prior engineering budget | 1 h',
           ylim=(-.025,1.12*float(feasible.required_halfwidth_max_c.max())))
    ax.set_xticks([50,100,200,300,1000],['50','100','200','300','1000'])
    ax.grid(alpha=.2)
    fig.suptitle('R3/R4 nominal design calculations, independent of injection outcomes',fontsize=13)
    fig.text(.5,.035,'Prior mean rule: R* = kappa / (2 Delta + delta_w). Right: range among feasible windows; labels show feasible / 7.\n'
        'Delta includes environmental and model offsets, not sensor accuracy alone. Nominal KL bounds are NOT measured GLR performance.\n'
        'Zero ambient budget is not enough for targets marked 0/7. One 0 C driving window lacks a GLR threshold but supports the nominal calculation.',
        ha='center',fontsize=8)
    fig.subplots_adjust(left=.06,right=.99,top=.80,bottom=.27,wspace=.33)
    save(fig,'r3_r4_design_and_channel_boundaries')


if __name__ == '__main__':
    OUT.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
                          'pdf.fonttype':42,'savefig.bbox':'tight'})
    performance()
    agreement()
    design()
    inputs = [R34/'baseline_comparison.csv',R12/'prediction_confusion.csv',
              R34/'prior_boundary_windows.csv',R34/'engineering_precision_summary.csv']
    (OUT/'figure_receipt.json').write_text(json.dumps(dict(
        script_sha256=file_digest(Path(__file__)),
        input_sha256={str(p.relative_to(ROOT)):file_digest(p) for p in inputs},
        description='Review figures only; no new trials, calibration or outcome selection.'),indent=2)+'\n')
    (OUT/'README.md').write_text('''# 12月8日修订实验审阅图

这些图直接读取R1—R4结果表，不修改实验设置，也不新增试验。每图提供PNG预览和PDF。

1. `r1_r4_same_window_identification`：同窗温度与电压GLR的配对识别率，环境界0.35℃。置信区间见原CSV；不同窗长复用记录。
2. `r2_prediction_confusion`：原背景与压力场景下的准则预测/检验对照。计数为窗口×9个电阻档位，并非独立重复。一致率不等于识别率；压力图采用方案规定的最坏先验，与保留健康背景的压力场景并非完全相同。
3. `r3_r4_design_and_channel_boundaries`：一小时名义KL边界、先验均值准则与环境精度预算。右图范围只汇总可行窗，同时标注可行窗数。

当前是审阅图，不替代最终论文要求的3图3表。结构条件表、模型图及最终版式仍需统一整理。

复现：`python -B tools/render_revision_figures.py`。
''',encoding='utf-8')
    print(OUT)
