"""Recompute one-hour ambient sensitivity and compact quantitative figures."""
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.io import loadmat

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.run_week3 import (INPUTS, STATES, THRESHOLD, datasets, noise_factor,
                                   sample_outputs)
from experiments.run_week45 import parameters, nominal
from src.distinguishability import short_boundary, whiten, window_signatures

PREP = ROOT / 'results/week3/preparation'
QUANT = ROOT / 'results/week3/quantitative'
OUT = ROOT / 'results/week5'


def pretest_pairs():
    rows = []
    for row in pd.read_csv(PREP / 'pretest_ambient_estimates.csv').query('qualified').itertuples():
        source = ROOT / row.rest_source.replace(chr(92), '/')
        data = loadmat(source, simplify_cells=True)['meas']
        stamp = pd.to_datetime(np.ravel(data['TimeStamp']), format='%m/%d/%Y %I:%M:%S %p',
                               errors='coerce')
        age = (pd.Timestamp(row.rest_end) - stamp).total_seconds()
        tail = (age >= 0) & (age <= 600) & ~stamp.duplicated()
        values = np.ravel(data.get('Chamber_Temp_degC', np.full(len(stamp), np.nan)))[tail]
        values = values[np.isfinite(values)]
        chamber = np.median(values) if len(values) else np.nan
        rows.append(dict(temperature_c=row.temperature_c, cycle=row.cycle, source=row.rest_source,
                         cell_tail_c=row.tail_median_temperature_c, chamber_tail_c=chamber,
                         cell_minus_chamber_c=row.tail_median_temperature_c-chamber,
                         chamber_samples=len(values), cell_tail_range_c=row.tail_range_c))
    return pd.DataFrame(rows)


def sweep(main, driving):
    rows = []
    for record, frame, _ in datasets():
        cyc = record['cycle']
        temp = record['temperature_c']
        if cyc not in ('Trise_pause', 'UDDS') or temp == 0:
            continue
        table = main if cyc == 'Trise_pause' else driving
        selected = table.query('cycle == @cyc and temperature_c == @temp and window_s == 3600')
        t, i, a = frame[INPUTS].to_numpy().T
        measured = frame.measured_temperature_c.to_numpy()
        p, ocv = parameters(record)
        ref = nominal(t, i, a, p, ocv, [1., 0., 0., measured[0]])[STATES].to_numpy()
        factor = noise_factor(temp, 3600, 5, 'cycle3_colored', (0, 1))
        for row in selected.itertuples():
            start = np.searchsorted(t, row.onset_s - 1e-7)
            end = np.searchsorted(t, t[start] + 3600)
            sl = slice(start, end+1)
            init = ref[start].copy()
            init[3] = measured[start]
            sig, _ = window_signatures(t[sl], i[sl], a[sl], p, ocv, init)
            sig = sample_outputs(t[sl], sig, t[start]+np.arange(5, 3601, 5))
            bias, short, ambient = whiten(sig, factor, [0, 1], False).T
            for halfwidth in (0., .1, .2, .35):
                r, status = short_boundary(bias, short, ambient, 2*halfwidth, THRESHOLD)
                if halfwidth == .35:
                    np.testing.assert_allclose(r, row.boundary_ohm, rtol=1e-5, equal_nan=True)
                rows.append(dict(cycle=cyc, temperature_c=temp, onset_s=t[start],
                                 ambient_halfwidth_c=halfwidth, relative_limit_c=2*halfwidth,
                                 boundary_ohm=r, status=status, hA_W_K=p['hA_W_K']))
    return pd.DataFrame(rows)


def save(fig, name):
    fig.savefig(OUT / f'{name}.pdf')
    fig.savefig(OUT / f'{name}.png', dpi=170)
    plt.close(fig)


def plots(main, driving, ambient):
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.75), layout='constrained', sharey=True)
    colors = {('Trise_pause', 10): '#14615e', ('UDDS', 25): '#a44830',
              ('UDDS', 10): '#416ea2', ('US06', 25): '#5c5349'}
    for ax, rows, title in [(axes[0], main.query("cycle=='Trise_pause'"), 'Trise rest'),
                            (axes[1], driving, 'Driving records with stops')]:
        for (cycle, temp), group in rows.groupby(['cycle','temperature_c']):
            if (cycle,temp) not in colors:
                continue
            for ch, vals in group.groupby('channels'):
                med = vals.groupby('window_s').D_R100.median()
                label = f'{cycle.replace("Trise_pause","Trise")} {temp} °C' if ch == 'V+T' else None
                ax.plot(med.index, med.clip(lower=1e-9), marker='.', color=colors[cycle,temp],
                        linestyle='-' if ch == 'V+T' else ':', label=label)
        ax.axhline(THRESHOLD, ls='--', lw=.8, color='.4')
        ax.set(title=title, xscale='log', yscale='log', xlabel='Window (s)')
        ax.legend(fontsize=7, loc='lower right')
    axes[0].set_ylabel('KL distance at 100 Ω')
    axes[0].text(.98, .92, 'Design threshold', ha='right', fontsize=7, transform=axes[0].transAxes)
    fig.suptitle('Voltage + temperature (solid) · voltage (dotted)')
    save(fig, 'figure3_compact')

    fig, (left, right) = plt.subplots(1, 2, figsize=(7.1, 3), layout='constrained')
    curves = pd.concat([main.query("cycle=='Trise_pause'"), driving]).query("channels=='V+T'")
    for (cycle,temp), group in curves.groupby(['cycle','temperature_c']):
        if (cycle,temp) in colors:
            med = group.assign(plot=group.boundary_ohm.fillna(10.)).groupby('window_s')['plot'].median()
            left.plot(med.index, med, marker='.', color=colors[cycle,temp],
                      label=f'{cycle.replace("Trise_pause","Trise")} {temp} °C')
            censored = med[med == 10]
            left.scatter(censored.index, censored.values, marker='v', s=18, color=colors[cycle,temp])
    thermal = pd.read_csv(QUANT/'thermal_scale_sensitivity.csv').query(
        "source_window=='Trise_pause' and 40 <= Cth_J_K <= 50")
    low, high = thermal.boundary_ohm.min(), thermal.boundary_ohm.max()
    left.fill_between([3000, 3600], low, high, alpha=.22, color='#14615e',
                      label='40–50 J/K benchmark at 3600 s')
    left.set(xscale='log', xlabel='Window (s)', ylabel='Resistance boundary (Ω)',
             title='Worst-case current offset')
    left.legend(fontsize=6)
    left.text(.02, .03, '▼ Below 10 Ω scan limit', fontsize=6, transform=left.transAxes)
    for (cycle,temp), group in ambient.groupby(['cycle','temperature_c']):
        med = group.groupby('ambient_halfwidth_c').boundary_ohm.median()
        right.plot(med.index, med, marker='o', markersize=3, color=colors[cycle,temp],
                   label=f'{cycle.replace("Trise_pause","Trise")} {temp} °C')
    x = np.linspace(.1, .35, 100)
    h = ambient.query("cycle=='Trise_pause'").hA_W_K.iloc[0]
    right.plot(x, 3.6**2/(2*h*x), ':', color='.35', label='3.6 V equilibrium approximation')
    right.set(xlabel='Ambient half-width per hypothesis (°C)', ylabel='Resistance boundary (Ω)',
              title='One-hour windows', xticks=[0,.1,.2,.35])
    right.legend(fontsize=6)
    save(fig, 'figure4_compact')


if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True)
    main = pd.read_csv(QUANT / 'window_distinguishability.csv').query("covariance=='cycle3_colored' and ambient_case=='profiled'")
    driving = pd.read_csv(QUANT / 'whole_driving_distinguishability.csv').query("ambient_case=='profiled'")
    pretest_pairs().to_csv(OUT / 'ambient_pretest_pairs.csv', index=False)
    ambient = sweep(main.query("channels=='V+T'"), driving.query("channels=='V+T'"))
    ambient.to_csv(OUT / 'ambient_boundary_sweep.csv', index=False)
    plots(main, driving, ambient)
