#!/usr/bin/env python3
"""
Shared functions for the Kon-Tiki addition-detector analysis (v13).

Everything here is a direct, behaviour-preserving copy of the v12 pipeline
(biochar_pipeline.py): loading, causal filter, the decline rule, one-to-one
matching and scoring.  The v13 scripts import this module so that every analysis
(nested leave-one-burn-out validation, baselines, sensor-position test, timing
uncertainty, etc.) uses exactly the same rule code that produced the v12 numbers.

Requires: numpy, pandas
"""
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, 'data') + '/'

NORMAL = [1, 2, 3, 4, 5, 6, 7, 8]
PERTURB = 9
ALL_BURNS = list(range(1, 10))
DEDUP_S = 5          # two marker presses closer than this = one physical addition
MED_W = MEAN_W = 3   # adopted causal filter (3 s trailing median, then 3 s trailing mean)
THR_GRID = [round(t / 1000, 3) for t in range(20, 405, 5)]   # 2.0 % ... 40.0 %, as in v12


# --------------------------------------------------------------------------- ingest
def load(b, data_dir=DATA):
    """Return (per-second channel table, de-duplicated event times, raw marks, dropped marks)."""
    d = pd.read_csv(f'{data_dir}Burn_{b}.csv')
    d['ts'] = pd.to_datetime(d['Date'] + ' ' + d['Time'], format='%d/%m/%Y %H:%M:%S')
    d['el'] = (d['ts'] - d['ts'].iloc[0]).dt.total_seconds().astype(int)
    g = d.groupby('el')[['Thermocouple_1_C', 'Thermocouple_2_C', 'Thermocouple_3_C']].mean()
    g = g.reindex(range(int(g.index.min()), int(g.index.max()) + 1))
    raw = sorted(d.loc[d.Event == 'BIOMASS_ADDED', 'el'].unique().tolist())
    ev, dropped = [], []
    for t in raw:
        (dropped if ev and t - ev[-1] < DEDUP_S else ev).append(t)
    return g, ev, raw, dropped


def smooth(s, mw=MED_W, aw=MEAN_W):
    """Causal filter: trailing median of width mw, then trailing mean of width aw."""
    return s.rolling(mw, min_periods=1).median().rolling(aw, min_periods=1).mean()


def load_all(data_dir=DATA):
    B = {}
    for b in ALL_BURNS:
        g, ev, raw, dropped = load(b, data_dir)
        B[b] = dict(tc1=g['Thermocouple_1_C'], tc2=g['Thermocouple_2_C'], tc3=g['Thermocouple_3_C'],
                    sm=smooth(g['Thermocouple_1_C']), ev=ev, raw=raw, dropped=dropped,
                    dur=int(g.index.max()) + 1)
    return B


# --------------------------------------------------------------------------- the rule
def run_rule(sm, thr, t_amb, refract, norm='ref'):
    """Causal decline rule.

    Keep the running maximum of the smoothed signal since the last alert.  Alert when the
    current value has fallen the fraction `thr` of the way from that maximum toward the
    reference temperature `t_amb` (norm='ref'), or the fraction `thr` of the maximum itself
    (norm='celsius', i.e. t_amb = 0).  After an alert the maximum is reset to the current
    value and no further alert is allowed for `refract` seconds.  The running maximum keeps
    updating during the refractory interval.  Uses no future samples and no addition times.
    """
    if norm == 'celsius':
        t_amb = 0.0
    v, idx = sm.values, sm.index.values
    peak, last, trig = v[0], -10 ** 9, []
    for i in range(len(v)):
        x, tt = v[i], int(idx[i])
        if x > peak:
            peak = x
        den = peak - t_amb
        if den > 0 and (peak - x) / den >= thr and tt - last >= refract:
            trig.append(tt)
            last = tt
            peak = x
    return trig


def match(real, trig, w):
    """One-to-one greedy nearest-neighbour matching within +/- w s (ties: earlier addition)."""
    pairs = sorted((abs(t - r), r, t) for r in real for t in trig if abs(t - r) <= w)
    ur, ut, out = set(real), set(trig), []
    for _, r, t in pairs:
        if r in ur and t in ut:
            out.append((r, t))
            ur.discard(r)
            ut.discard(t)
    return sorted(out)


def derive_constants(train, B):
    """Everything the v12 paper derived from the data, derived from the `train` burns only.

    refractory = (shortest inter-addition interval in training) - 1 s
    match window = largest multiple of 5 s that is <= half of (shortest interval - 1)
    reference temperature = median over training burns that start cold (<100 C) of the
                            lowest TC1 reading in the first 10 s
    """
    gaps = np.array([g for b in train for g in np.diff(B[b]['ev'])])
    min_gap = int(gaps.min())
    refract = min_gap - 1
    win = int(np.floor(((min_gap - 1) / 2.0) / 5.0) * 5)
    pre = [float(B[b]['tc1'].loc[:9].min()) for b in train]
    t_amb = float(np.median([p for p in pre if p < 100]))
    return dict(min_gap=min_gap, refract=refract, win=win, t_amb=t_amb)


def scope_end(b, B, w, scope):
    """Upper end of the scored interval.
    'full'    : whole log (every alert counts; the primary, pre-specified definition in v13)
    'disarm'  : scoring stops at final addition + w (v12 definition; assumes the operator
                disarms the device at the last layer)
    """
    return B[b]['dur'] + 10 ** 6 if scope == 'full' else B[b]['ev'][-1] + w


def score_burns(burns, B, thr, t_amb, refract, w, scope='full', norm='ref', sm_map=None,
                ev_map=None):
    """Pooled and per-burn scores of the rule on `burns`."""
    per, R, T, M, dts = {}, 0, 0, 0, []
    for b in burns:
        real = B[b]['ev'] if ev_map is None else ev_map[b]
        sm = B[b]['sm'] if sm_map is None else sm_map[b]
        trig = run_rule(sm, thr, t_amb, refract, norm)
        end = scope_end(b, B, w, scope)
        trig = [x for x in trig if x <= end]
        m = match(real, trig, w)
        d = [r - t for r, t in m]            # dt = t_addition - t_alert (negative = alert AFTER addition)
        per[b] = dict(real=len(real), trig=len(trig), matched=len(m), dt=d, pairs=m, trigs=trig)
        R += len(real); T += len(trig); M += len(m); dts += d
    rec = M / R if R else 0.0
    prec = M / T if T else 0.0
    f1 = 2 * rec * prec / (rec + prec) if rec + prec else 0.0
    return dict(real=R, trig=T, matched=M, recall=rec, precision=prec, f1=f1, per=per, dt=dts)


def choose_threshold(train, B, t_amb, refract, w, scope='full', norm='ref'):
    """Threshold maximising pooled F1 on the training burns (ties -> smaller threshold)."""
    grid = THR_GRID if norm == 'ref' else [round(t / 1000, 3) for t in range(20, 605, 5)]
    best = None
    for thr in grid:
        s = score_burns(train, B, thr, t_amb, refract, w, scope, norm)
        key = (round(s['f1'], 6), -thr)
        if best is None or key > best[0]:
            best = (key, thr, s)
    return best[1], best[2]
