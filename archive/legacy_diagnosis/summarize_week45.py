"""Generate fault-injection paper tables and figures from archived runs."""
import argparse
import json
import subprocess
import tempfile
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.run_week3 import INPUTS, STATES, datasets
from experiments.run_week45 import nominal, parameters, grid_parts
from src.diagnoser import residuals
from src.inject import inject

W4 = ROOT / 'results/week4'
W5 = ROOT / 'results/week5'


def figure5():
    table = pd.read_csv(W4 / 'injections.csv').query(
        "cycle=='Trise_pause' and method=='thermal_cusum'")
    if table.empty:
        return
    record, frame, _ = next(row for row in datasets() if row[0]['cycle']=='Trise_pause')
    p, ocv = parameters(record)
    raw_t, raw_i, raw_a = frame[INPUTS].to_numpy().T
    ref = nominal(raw_t, raw_i, raw_a, p, ocv,
                  [1., 0., 0., frame.measured_temperature_c.iloc[0]])
    fig, axes = plt.subplots(2, 2, figsize=(7, 4), layout='constrained', sharex=True)
    series = [('fisc', .01, '100 Ω short'), ('fi', -.05, '−50 mA offset')]
    for j, (fault, amplitude, title) in enumerate(series):
        row = table[(table.fault == fault) & np.isclose(table.magnitude, amplitude)].iloc[0]
        onset = row.onset_s
        for part in grid_parts(frame):
            t = part[0]
            start = np.searchsorted(t, onset-300)
            stop = np.searchsorted(t, onset+3600, side='right')
            if start < stop and t[start] == onset-300 and stop-start == 3901:
                t,i,a,v,y = (x[start:stop] for x in part)
                break
        else:
            raise ValueError('Checkpoint trace window is unavailable')
        initial = [float(np.interp(t[0], raw_t, ref[state])) for state in STATES]
        initial[3] = y[0]
        healthy = nominal(t,i,a,p,ocv,initial)
        im,vm,ym = inject(t,i,v,y,a,p,ocv,initial,healthy,fault,amplitude,onset)
        rv,r1,r2 = residuals(t,im,vm,ym,a,p,ocv,initial).T
        x = (t-onset)/60
        axes[0,j].plot(x,(v-healthy.voltage_v)*1000,color='.7',label='Matched healthy')
        axes[0,j].plot(x,rv*1000,color='#245377',label='Injected')
        axes[1,j].plot(x,r1,label='Voltage-driven heat',color='#a44830')
        axes[1,j].plot(x,r2,label='Current-driven heat',color='#14615e')
        axes[0,j].set_title(title)
        for ax in axes[:,j]:
            ax.axvline(0,ls=':',color='.45')
            if np.isfinite(row.delay_s):
                ax.axvline(row.delay_s/60,ls='--',color='.45')
        axes[1,j].set_xlabel('Minutes from injection')
    axes[0,0].set_ylabel('Voltage residual (mV)')
    axes[0,0].legend(fontsize=7)
    axes[1,0].set_ylabel('Temperature residual (°C)')
    axes[1,0].legend(fontsize=7)
    fig.savefig(W5/'figure5_residuals.pdf')
    plt.close(fig)


def summarize():
    runs = pd.read_csv(W5/'injections.csv')
    healthy = pd.read_csv(W5/'healthy.csv')
    stats = healthy.groupby(['method','temperature_c','cycle'])[['alarms','hours']].sum()
    stats['false_alarms_per_hour'] = stats.alarms/stats.hours
    stats.to_csv(W5/'false_alarm_summary.csv')
    runs['detected'] = runs.delay_s.notna()
    runs['correct'] = runs.fault.eq(runs.isolation)
    controls = runs[runs.fault == 'healthy'].drop(columns=['fault','magnitude','isolation'])
    controls = controls.rename(columns={'delay_s':'healthy_control_alarm_delay_s'})
    runs = runs[runs.fault != 'healthy'].merge(
        controls[['method','cycle','temperature_c','trial','healthy_control_alarm_delay_s']],
        on=['method','cycle','temperature_c','trial'], validate='many_to_one')
    runs['control_alarm'] = runs.healthy_control_alarm_delay_s.notna()
    runs['alarm_without_control_alarm'] = runs.detected & ~runs.control_alarm
    runs['correct_without_control_alarm'] = runs.correct & ~runs.control_alarm
    grouped = runs.groupby(['method','cycle','temperature_c','fault','magnitude'])
    performance = grouped.agg(trials=('trial','size'), detection_rate=('detected','mean'),
                              median_delay_s=('delay_s','median'), correct_fraction=('correct','mean'),
                             matched_healthy_alarm_rate=('control_alarm','mean'),
                             alarm_without_control_alarm=('alarm_without_control_alarm','mean'),
                             correct_without_control_alarm=('correct_without_control_alarm','mean'))
    performance.to_csv(W5/'table1_performance.csv')
    headline = runs[runs.fault.isin(['fi','fisc'])].groupby('method').agg(
        injections=('trial','size'), detection_rate=('detected','mean'),
        median_delay_s=('delay_s','median'), correct_fraction=('correct','mean'),
        matched_healthy_alarm_rate=('control_alarm','mean'))
    exposure = healthy.groupby('method')[['alarms','hours']].sum()
    headline = headline.join(exposure)
    headline['false_alarms_per_hour'] = headline.alarms/headline.hours
    headline.loc[headline.index != 'thermal_cusum', 'correct_fraction'] = np.nan
    headline.to_csv(W5/'table1_baselines.csv')

    runs.groupby(['method','cycle','temperature_c','fault','magnitude','isolation']).size().rename(
        'count').to_csv(W5/'confusion_counts.csv')
    data = performance.reset_index().query(
        "method=='thermal_cusum' and fault=='fisc' and cycle in ['UDDS','Trise_pause']")
    predicted = pd.concat([
        pd.read_csv(ROOT/'results/week3/quantitative/window_distinguishability.csv').query(
            "cycle=='Trise_pause'"),
        pd.read_csv(ROOT/'results/week3/quantitative/whole_driving_distinguishability.csv').query(
            "cycle=='UDDS'")]).query(
                "covariance=='cycle3_colored' and ambient_case=='profiled' and channels=='V+T' and window_s==3600")
    pred = predicted.groupby(['cycle','temperature_c']).boundary_ohm.median()
    axes = plt.subplots(1,2,figsize=(7,2.8),layout='constrained',sharey=True)[1]
    rows = []
    for ax, cycle in zip(axes,['Trise_pause','UDDS']):
        for temp, group in data[data.cycle==cycle].groupby('temperature_c'):
            resistance = 1/group.magnitude
            predicted_r = pred.get((cycle,temp),np.nan)
            passing = resistance[(group.trials >= 20) & (group.correct_without_control_alarm >= .9)]
            rows.append(dict(cycle=cycle,temperature_c=temp,predicted_boundary_ohm=predicted_r,
                             largest_tested_at_90pct_ohm=passing.max(),
                             minimum_trials_per_resistance=group.trials.min()))
            (line,) = ax.plot(resistance,group.correct_without_control_alarm,marker='o',label=f'{temp} °C')
            if np.isfinite(predicted_r):
                ax.axvline(predicted_r,color=line.get_color(),ls=':',lw=1)
        ax.axhline(.9,ls='--',color='.45')
        ax.set(xscale='log',xlabel='Injected short resistance (Ω)',title=cycle.replace('_pause',' rest'),
               ylim=(-.03,1.04))
        if ax.get_legend_handles_labels()[0]:
            ax.legend(fontsize=7)
    axes[0].set_ylabel('Correct isolation without control alarm')
    axes[0].figure.suptitle('Dotted lines: predicted KL boundaries')
    axes[0].figure.savefig(W5/'figure6_prediction_vs_injection.pdf')
    plt.close(axes[0].figure)
    pd.DataFrame(rows).to_csv(W5/'predicted_actual_boundary.csv',index=False)
    figure5()


def merge_shards(folder):
    shards = [folder/'0-retry', folder/'10', folder/'25', folder/'25-udds']
    configs = [json.loads((shard/'settings.json').read_text()) for shard in shards]
    for filename in ('injections.csv', 'healthy.csv'):
        frames = [pd.read_csv(shard/filename) for shard in shards]
        frames[2] = frames[2].query("cycle != 'UDDS'")
        df = pd.concat(frames, ignore_index=True)
        df.to_csv(W5/filename, index=False)
    (W5/'settings.json').write_text(json.dumps(
        {'execution': 'one independently seeded batch per temperature',
         'temperature_batches': dict(zip(('0 C', '10 C', '25 C US06', '25 C UDDS'), configs))}, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--shards-dir', type=Path)
    parser.add_argument('--reproduce', action='store_true', help='Rebuild the Week 4 and 5 results from inputs')
    args = parser.parse_args()
    if args.reproduce:
        runner = ROOT/'experiments/run_week45.py'
        subprocess.run([sys.executable, '-B', runner, '--checkpoint', '--output', W4],
                       cwd=ROOT, check=True)
        with tempfile.TemporaryDirectory(prefix='bms-week5-') as directory:
            folder = Path(directory)
            for name, temp, cycles in [
                ('0-retry', '0', ['US06', 'UDDS']),
                ('10', '10', ['US06', 'UDDS', 'Trise_pause']),
                ('25', '25', ['US06']),
                ('25-udds', '25', ['UDDS']),
            ]:
                subprocess.run([sys.executable, '-B', runner, '--temperature', temp,
                                '--cycles', *cycles, '--output', folder/name],
                               cwd=ROOT, check=True)
            merge_shards(folder)
        subprocess.run([sys.executable, '-B', ROOT/'experiments/week5_environment.py'],
                       cwd=ROOT, check=True)
    elif args.shards_dir:
        merge_shards(args.shards_dir)
    summarize()
