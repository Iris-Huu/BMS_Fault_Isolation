"""Audit and summarize the main window experiment and render paper Figures 5 and 6."""
import argparse
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.protocol import BIASES, KEY, OUTPUT, REPEATS, RESISTANCES, THRESHOLD, PREP
from src.experiment_data import datasets, nominal
from src.window_diagnosis import configure, segment, windows_for
from src.evaluation import audit, performance, highest_contiguous, boundaries
from src.diagnoser import voltage_driven_temperature
from src.inject import inject
from src.output_paths import working_output

CORE = [(10, 'Trise_pause'), (0, 'UDDS'), (10, 'UDDS'), (25, 'UDDS')]


def save(fig, output, stem):
    fig.savefig(output / f'{stem}.png', dpi=200)
    fig.savefig(output / f'{stem}.pdf')
    plt.close(fig)


def figure6(table, output):
    colors = {'predicted': '#236d87', 'estimated': '#ac4a32'}
    fig, axes = plt.subplots(2, 2, figsize=(7.1, 4.65), sharex=True, sharey=True, layout='constrained')
    for ax, (temperature, cycle) in zip(axes.flat, CORE):
        rows = table[(table.temperature_c == temperature) & (table.cycle == cycle)].sort_values('window_s')
        for field, offset, label in [('predicted', -.035, 'Predicted (Eq. 7)'),
                                     ('estimated', .035, 'Observed injection')]:
            x = np.arange(len(rows)) + offset
            status = rows[f'{field}_status'].to_numpy()
            y = rows[f'{field}_boundary_ohm'].to_numpy().copy()
            below = status == 'below_10'
            y[below] = 10
            ax.plot(x, y, color=colors[field], alpha=.72, lw=1.1, label=label)
            for mask, marker in [(below, 'v'), (status == 'at_least_1000', '^'),
                                 (status == 'within_grid', 'o')]:
                ax.scatter(x[mask], y[mask], color=colors[field], marker=marker, s=24, zorder=3)
            if field == 'estimated':
                for xpos, state in zip(x, status):
                    if state == 'uncalibrated':
                        ax.text(xpos, 15, 'No threshold', ha='right', color='.4', fontsize=6.5)
                    elif state.startswith('insufficient'):
                        ax.text(xpos, 15, 'Insufficient data', ha='right', color='.4', fontsize=6.5)
        ax.set(title=f'{"Trise rest" if cycle == "Trise_pause" else cycle} · {temperature} °C',
               yscale='log', ylim=(7, 1500), xlim=(-.2, 2.2), xticks=[0, 1, 2],
               xticklabels=['600', '1800', '3600'], yticks=RESISTANCES,
               yticklabels=[str(r) for r in RESISTANCES])
        ax.grid(axis='y', color='.88', lw=.6)
    axes[0, 0].legend(fontsize=7, loc='upper left', frameon=False)
    fig.supxlabel('Window length (s)', fontsize=10)
    fig.supylabel('Largest resistance at 90% criterion (Ω)', fontsize=10)
    save(fig, output, 'figure6_prediction_vs_injection')


def figure1(output):
    fig, ax = plt.subplots(figsize=(7.1, 3.15), layout='constrained')
    ax.set(xlim=(0, 10), ylim=(0, 5))
    ax.axis('off')
    edge = '#355568'
    fault = '#a6412b'
    box = dict(boxstyle='round,pad=.45', fc='#eef4f7', ec=edge, lw=.9)
    arrow = dict(arrowstyle='->', color=edge, lw=1.0, shrinkA=1, shrinkB=1)
    ax.text(1.0, 3.35, 'Terminal current\n$i$', ha='center', va='center', fontsize=9, bbox=box)
    ax.text(3.0, 3.35, 'Cell current\n$I_{cell}=i+i_s$', ha='center', va='center', fontsize=9, bbox=box)
    ax.text(5.25, 3.35, r'$\mathrm{SOC}$ and 2RC dynamics', ha='center', va='center',
            fontsize=9, bbox=box)
    ax.text(7.6, 3.35, 'Terminal voltage\n$v$', ha='center', va='center', fontsize=9, bbox=box)
    ax.text(5.25, 1.15, 'Lumped heat balance\n' r'$C_{th}\,\dot T=q-hA(T-T_{amb})$',
            ha='center', va='center', fontsize=9, bbox=box)
    ax.text(7.6, 1.15, 'Cell temperature\n$T$', ha='center', va='center', fontsize=9, bbox=box)
    for start, end in [((1.75, 3.35), (2.27, 3.35)), ((3.77, 3.35), (4.11, 3.35)),
                       ((6.37, 3.35), (6.82, 3.35)), ((6.63, 1.15), (6.83, 1.15)),
                       ((3.0, 2.98), (4.21, 1.57)), ((7.6, 2.98), (6.14, 1.56)),
                       ((8.36, 3.35), (8.95, 3.35)), ((8.36, 1.15), (8.95, 1.15)),
                       ((1.0, 3.76), (1.0, 4.30))]:
        ax.annotate('', xy=end, xytext=start, arrowprops=arrow)
    ax.annotate('', xy=(3.0, 3.75), xytext=(7.6, 3.75),
                arrowprops=dict(arrow, color=fault, connectionstyle='arc3,rad=.24'))
    ax.text(5.3, 4.57, r'Internal short $f_{isc}$:  $i_s=f_{isc}v$', color=fault, ha='center', fontsize=9)
    ax.text(5.27, 2.68, r'Capacity $f_Q$', color=fault, ha='center', fontsize=8)
    ax.text(8.43, 2.68, r'Ohmic resistance $f_R$', color=fault, ha='center', fontsize=8)
    ax.text(5.26, .40, r'$q=I_{cell}(\mathrm{OCV}-v)+f_{isc}v^2$', ha='center', fontsize=9)
    ax.text(1.0, 4.48, r'$y_i=i+f_i$', ha='center', fontsize=9)
    ax.text(9.03, 3.35, r'$y_v=v+f_v$', va='center', fontsize=9)
    ax.text(9.03, 1.15, r'$y_T=T+f_T$', va='center', fontsize=9)
    save(fig, output, 'figure1_model_and_faults')


def figure5(scores, output):
    group = scores[(scores.temperature_c == 10) & scores.cycle.eq('Trise_pause') & scores.window_s.eq(1800)]
    healthy = group[group.fault.eq('healthy')].sort_values('trial').iloc[0]
    record, frame, _ = next(row for row in datasets() if row[0]['cycle'] == 'Trise_pause')
    pretest = pd.read_csv(PREP / 'pretest_ambient_estimates.csv').set_index(['temperature_c', 'cycle'])
    frame, p, ocv, _ = configure(record, frame, pretest)
    part = list(windows_for(frame, p, ocv))[int(healthy.part)]
    start = int(np.searchsorted(part[0], healthy.onset_s))
    t, i, a, v, y, initial = segment(part, start, 1800)
    base = nominal(t, i, a, p, ocv, initial)
    fig, axes = plt.subplots(2, 2, figsize=(7.1, 3.8), sharex=True, sharey='row', layout='constrained')
    data = dict(time_s=t, healthy_voltage_residual_mv=1000 * (v - base.voltage_v),
                healthy_mso1_c=y - voltage_driven_temperature(t, v, a, p, ocv, initial))
    for k, (fault, magnitude, label) in enumerate([('fisc', .01, '100 Ω short'), ('fi', -.05, '−50 mA bias')]):
        im, vm, ym = inject(t, i, v, y, a, p, ocv, initial, base, fault, magnitude, 0.,
                            require_supported_soc=True)
        reference = nominal(t, im, a, p, ocv, initial) if fault == 'fi' else base
        data[f'{fault}_voltage_residual_mv'] = 1000 * (vm - reference.voltage_v)
        data[f'{fault}_mso1_c'] = ym - voltage_driven_temperature(t, vm, a, p, ocv, initial)
        axes[0, k].set_title(label)
        for ax, field in zip(axes[:, k], ('voltage_residual_mv', 'mso1_c')):
            ax.plot(t / 60, data[f'{fault}_{field}'], color='#236d87', lw=1.2, label='Injected')
            ax.plot(t / 60, data[f'healthy_{field}'], color='.45', ls='--', lw=1, label='Matched healthy')
    axes[0, 0].set_ylabel('Voltage residual (mV)')
    axes[1, 0].set_ylabel('MSO1 residual (°C)')
    axes[0, 0].legend(fontsize=7, frameon=False)
    fig.supxlabel('Time from injection (min)', fontsize=10)
    save(fig, output, 'figure5_residuals')
    pd.DataFrame(data).to_csv(output / 'figure5_trace.csv', index=False)
    return float(healthy.onset_s)


def summarize(output):
    output = working_output(output)
    scores = pd.read_csv(output / 'scores.csv')
    predictions = pd.read_csv(output / 'predictions.csv')
    coverage = pd.read_csv(output / 'coverage.csv')
    healthy = audit(scores, predictions, coverage)
    rates, false = performance(scores, healthy)
    confusion = scores.groupby([*KEY, 'fault', 'decision']).size().rename('windows').reset_index()
    boundary = boundaries(rates, predictions, coverage)
    for name, table in [('isolation_performance', rates), ('healthy_false_isc', false),
                        ('confusion_counts', confusion), ('predicted_observed_boundary', boundary)]:
        table.to_csv(output / f'{name}.csv', index=False)
    figure1(output)
    figure6(boundary, output)
    onset = figure5(scores, output)
    print(f'Audit passed for {len(scores)} score rows and {len(healthy)} paired healthy windows.', flush=True)
    print(f'Figure 5 onset: {onset:g} s', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUTPUT,
                        help='run directory; summary tables and figures may be overwritten')
    summarize(parser.parse_args().output)
