#!/usr/bin/env python3
"""Figure 4 of the v13 manuscript and Supplementary Figures S5 and S6, drawn from results/v13_results.json (run v13_validation.py first)."""
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
R = json.load(open(os.path.join(ROOT, 'results', 'v13_results.json')))
FIG = os.path.join(ROOT, 'figures')

S1, S2, S3 = '#2a78d6', '#eb6834', '#1baf7a'
INK, INK2, GRID = '#0b0b0b', '#52514e', '#d9d8d4'
plt.rcParams.update({'font.size': 7.4, 'font.family': 'DejaVu Sans', 'axes.edgecolor': INK2, 'axes.linewidth': 0.6,
                     'axes.labelcolor': INK, 'text.color': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'xtick.labelsize': 6.8, 'ytick.labelsize': 6.8, 'legend.fontsize': 6.8, 'axes.grid': True,
                     'grid.color': GRID, 'grid.linewidth': 0.5, 'grid.alpha': 0.9, 'axes.spines.top': False,
                     'axes.spines.right': False, 'figure.dpi': 300, 'savefig.dpi': 300, 'savefig.bbox': 'tight',
                     'savefig.pad_inches': 0.02, 'legend.frameon': False})


def save(fig, name):
    fig.savefig(os.path.join(FIG, name + '.png')); plt.close(fig); print('figures/' + name + '.png')


# ---------------------------------------------------------------- Figure 4: validation vs baselines
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.7), gridspec_kw=dict(width_ratios=[1.35, 1]))
a = ax[0]
rows = [('Thermal rule,\ndevelopment set', R['in_sample']['full'], S2),
        ('Thermal rule,\nleave-one-burn-out', R['lobo']['full'], S1),
        ('Timed from previous\naddition (needs\nartisan\'s record)', R['baselines_lobo']['full']['timed_from_previous_addition'], INK2),
        ('Fixed interval from\nfirst addition', R['baselines_lobo']['full']['fixed_from_first_addition'], INK2),
        ('Fixed interval from\nstart of log', R['baselines_lobo']['full']['fixed_from_log_start'], INK2),
        ('Refractory only\n(no temperature)', R['baselines_lobo']['full']['refractory_only'], INK2)]
y = np.arange(len(rows))[::-1]
for yi, (lab, d, c) in zip(y, rows):
    a.plot([d['ci95']['f1'][0], d['ci95']['f1'][1]], [yi, yi], color=c, lw=1.3, zorder=2)
    a.plot(d['f1'], yi, 'o', color=c, ms=5, mec='white', mew=0.8, zorder=3)
    a.text(d['f1'] + 0.0, yi + 0.27, f"{d['f1']:.2f}", ha='center', fontsize=6.2, color=c)
a.set_yticks(y); a.set_yticklabels([r[0] for r in rows], fontsize=6.2)
a.set(xlabel='F1, whole log scored (95 % burn-level bootstrap interval)', xlim=(0.4, 0.95))
a.set_title('(a) held-out agreement against time-only baselines', loc='left', fontsize=7.4)
b = ax[1]
nf = np.array(R['_null_f1_full'])
b.hist(nf, bins=np.arange(0.40, 0.90, 0.02), color=GRID, edgecolor='white', zorder=3)
b.axvline(R['signal_shift_null']['full']['observed_f1'], color=S2, lw=1.6, zorder=4,
          label=f"observed {R['signal_shift_null']['full']['observed_f1']:.2f}")
b.set(xlabel='F1 when TC1 is shifted in time', ylabel='Repeats (of 2,000)')
b.set_title('(b) alignment with additions matters', loc='left', fontsize=7.4)
b.legend(loc='upper left')
fig.tight_layout(pad=0.5)
save(fig, 'Figure_4_validation_and_baselines')

# ---------------------------------------------------------------- Supplementary Figure S5: timing uncertainty
fig, ax = plt.subplots(1, 3, figsize=(6.6, 2.15))
offs = sorted(int(k) for k in R['observer_offset'])
a = ax[0]
a.plot(offs, [R['observer_offset'][str(o)]['median_dt'] for o in offs], '-o', color=S1, ms=3.5, mec='white', mew=0.6, label='median Δt (s)')
a.axhline(0, color=INK2, lw=0.6)
a.set(xlabel='Shift applied to every recorded\naddition time (s)', ylabel='Median Δt (s)')
a2 = a.twinx(); a2.grid(False)
a2.plot(offs, [100 * R['observer_offset'][str(o)]['pct_after'] for o in offs], '--s', color=S2, ms=3, mec='white', mew=0.6)
a2.set_ylabel('Alerts after addition (%)', color=S2); a2.set_ylim(40, 100); a2.spines['right'].set_visible(True)
a.set_title('(a) marker offset', loc='left', fontsize=7.4)
a = ax[1]
sg = [0, 1, 2, 3, 5]
m = [R['observer_jitter'][str(s)]['pct_after'] for s in sg]
a.errorbar(sg, [100 * x[1] for x in m], yerr=[[100 * (x[1] - x[0]) for x in m], [100 * (x[2] - x[1]) for x in m]],
           fmt='o', color=S1, ms=4, capsize=2, lw=1.0, mec='white', mew=0.6)
a.axhline(50, color=INK2, lw=0.6, ls=(0, (3, 2)))
a.set(xlabel='Random marker error, SD (s)', ylabel='Alerts after addition (%)', ylim=(40, 100))
a.set_title('(b) random marker error', loc='left', fontsize=7.4)
a = ax[2]
taus = [0, 2, 4, 6, 8, 10]
a.plot(taus, [R['extra_sensor_lag'][str(t)]['median_dt'] for t in taus], '-o', color=S3, ms=3.5, mec='white', mew=0.6)
a.set(xlabel='Extra sensor lag (s)', ylabel='Median Δt (s)')
a.set_title('(c) slower sensor', loc='left', fontsize=7.4)
fig.tight_layout(pad=0.5, w_pad=1.0)
save(fig, 'SuppFigure_S5_timing_uncertainty')

# ---------------------------------------------------------------- Supplementary Figure S6: sensor position and early warning
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.3))
a = ax[0]
names = {'tc1': 'TC1 (41 cm)', 'tc2': 'TC2 (27 cm)', 'tc3': 'TC3 (13 cm)'}
for i, ch in enumerate(('tc1', 'tc2', 'tc3')):
    d = R['sensor_position'][ch]['full']
    a.bar(i - 0.18, d['recall'] * 100, 0.34, color=S1, zorder=3, label='recall' if i == 0 else None)
    a.bar(i + 0.18, d['precision'] * 100, 0.34, color=S2, zorder=3, label='precision' if i == 0 else None)
    a.text(i, max(d['recall'], d['precision']) * 100 + 3, f"F1 {d['f1']:.2f}", ha='center', fontsize=6.4, color=INK, zorder=5)
a.set_xticks(range(3)); a.set_xticklabels([names[c] for c in ('tc1', 'tc2', 'tc3')])
a.set(ylabel='Held-out per cent (whole log)', ylim=(0, 118)); a.legend(loc='upper right', ncol=2)
a.set_title('(a) the same rule on each probe', loc='left', fontsize=7.4)
a = ax[1]
sw = R['early_warning']['decline_threshold_sweep']
a.plot([100 * s['threshold'] for s in sw], [100 * s['early_warning_precision'] for s in sw], '-o', color=S2, ms=3.5, mec='white', mew=0.6,
       label='alerts followed by an addition 3-20 s later')
a.plot([100 * s['threshold'] for s in sw], [100 * s['matched_with_lead_ge3s'] for s in sw], '-s', color=S1, ms=3.2, mec='white', mew=0.6,
       label='matched alerts that precede the addition by ≥ 3 s')
a.set(xlabel='Decline threshold (%)', ylabel='Per cent', ylim=(0, 60))
a.legend(loc='upper right', fontsize=6.0)
a.set_title('(b) lowering the threshold buys little warning', loc='left', fontsize=7.4)
fig.tight_layout(pad=0.5)
save(fig, 'SuppFigure_S6_sensor_position_and_advance_warning')
