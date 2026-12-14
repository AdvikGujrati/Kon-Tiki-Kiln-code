#!/usr/bin/env python3
"""
v13 validation analyses for the Kon-Tiki addition-detector manuscript.

Responds to the reviewer's Must-Fix items 1, 2, 4, 5, 6, 8 and Recommended items 1, 4 using
only the nine existing burn logs.  Every constant the v12 paper chose from the data (decline
threshold, refractory interval, match window, reference temperature) is re-derived inside each
training fold.

Run:    cd code && python3 v13_validation.py          (about 3-6 minutes)
Writes: ../results/v13_results.json  and  ../results/tables/*.csv

Random seeds (all numpy.random.default_rng):
    SEED_BOOT   = 20261014   burn-level cluster bootstrap (5000 resamples)
    SEED_SHIFT  = 20261015   circular-shift signal null (2000) and rhythm-preserving timing nulls (2000)
    SEED_JITTER = 20261016   observer timing-error simulation (2000 per setting)
The v12 randomisation seed (20260914) is unchanged in biochar_pipeline.py.
"""
import json
import os
import warnings

import numpy as np
import pandas as pd

from kontiki_core import (ALL_BURNS, NORMAL, PERTURB, THR_GRID, ROOT, load_all, smooth, run_rule,
                          match, derive_constants, score_burns, choose_threshold, scope_end)

warnings.filterwarnings('ignore')
SEED_BOOT, SEED_SHIFT, SEED_JITTER = 20261014, 20261015, 20261016
N_BOOT, N_NULL, N_JIT = 5000, 2000, 2000
OUT = os.path.join(ROOT, 'results')
TAB = os.path.join(OUT, 'tables')
os.makedirs(TAB, exist_ok=True)

B = load_all()
RES = {}
SCOPES = ('full', 'disarm')       # full = every alert in the whole log counts (primary, pre-specified)
                                  # disarm = scoring stops at final addition + window (v12 definition)


def f1_of(M, R, T):
    rec = M / R if R else 0.0
    prec = M / T if T else 0.0
    return rec, prec, (2 * rec * prec / (rec + prec) if rec + prec else 0.0)


def pooled(cnt, burns):
    R = sum(cnt[b][0] for b in burns); T = sum(cnt[b][1] for b in burns); M = sum(cnt[b][2] for b in burns)
    return f1_of(M, R, T)


def macro(cnt, burns):
    rs = [cnt[b][2] / cnt[b][0] for b in burns]
    ps = [cnt[b][2] / cnt[b][1] if cnt[b][1] else 0.0 for b in burns]
    return float(np.mean(rs)), float(np.mean(ps))


def cluster_boot(cnt, burns, n=N_BOOT, seed=SEED_BOOT):
    """Burn-level cluster bootstrap: resample whole burns with replacement, recompute pooled and
    macro-averaged recall / precision / F1.  Returns 95 % percentile intervals."""
    rng = np.random.default_rng(seed)
    out = {k: [] for k in ('rec', 'prec', 'f1', 'mrec', 'mprec')}
    for _ in range(n):
        s = list(rng.choice(burns, len(burns), replace=True))
        r, p, f = pooled(cnt, s)
        mr, mp = macro(cnt, s)
        for k, v in zip(out, (r, p, f, mr, mp)):
            out[k].append(v)
    return {k: [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] for k, v in out.items()}


def summarise(cnt, burns=NORMAL, ci=True):
    r, p, f = pooled(cnt, burns)
    mr, mp = macro(cnt, burns)
    d = dict(recall=r, precision=p, f1=f, macro_recall=mr, macro_precision=mp,
             real=sum(cnt[b][0] for b in burns), trig=sum(cnt[b][1] for b in burns),
             matched=sum(cnt[b][2] for b in burns))
    if ci:
        d['ci95'] = cluster_boot(cnt, burns)
    return d


# =============================================================================
# 0. Event-level table (Must-Fix 11) and double-press handling (Minor 3)
# =============================================================================
rows = []
for b in ALL_BURNS:
    ev, raw, dropped = B[b]['ev'], B[b]['raw'], B[b]['dropped']
    prev = None
    for i, t in enumerate(ev, 1):
        rows.append(dict(burn=b, addition_no=i, time_s=t, interval_since_previous_s=(t - prev) if prev is not None else '',
                         analysed_in_main_dataset=(b != PERTURB),
                         note='perturbation burn (instructed early additions)' if b == PERTURB else ''))
        prev = t
    for t in dropped:
        rows.append(dict(burn=b, addition_no='', time_s=t, interval_since_previous_s='',
                         analysed_in_main_dataset=False,
                         note='duplicate press (<5 s after previous marker), merged into the preceding addition'))
pd.DataFrame(rows).sort_values(['burn', 'time_s']).to_csv(os.path.join(OUT, 'event_table.csv'), index=False)
RES['events'] = dict(raw_presses_all=sum(len(B[b]['raw']) for b in ALL_BURNS),
                     raw_presses_normal=sum(len(B[b]['raw']) for b in NORMAL),
                     analysed_normal=sum(len(B[b]['ev']) for b in NORMAL),
                     perturb=len(B[PERTURB]['ev']),
                     duplicate={str(b): B[b]['dropped'] for b in ALL_BURNS if B[b]['dropped']},
                     duplicate_gap_s={str(b): [int(d - max(x for x in B[b]['ev'] if x <= d)) for d in B[b]['dropped']]
                                      for b in ALL_BURNS if B[b]['dropped']})

# in-sample (development-set) constants exactly as in v12 (reference temperature uses all nine logs)
pre_all = [float(B[b]['tc1'].loc[:9].min()) for b in ALL_BURNS]
T_AMB_V12 = float(np.median([p for p in pre_all if p < 100]))     # 33.25
K_ALL = derive_constants(NORMAL, B)
REFR, WIN = K_ALL['refract'], K_ALL['win']
THR_V12 = 0.15
RES['constants_all8'] = dict(K_ALL, t_amb_v12=T_AMB_V12, thr=THR_V12)

# =============================================================================
# 1. In-sample (development set) scores under both scoring definitions
# =============================================================================
INS = {}
for sc in SCOPES:
    s = score_burns(NORMAL, B, THR_V12, T_AMB_V12, REFR, WIN, sc)
    cnt = {b: (s['per'][b]['real'], s['per'][b]['trig'], s['per'][b]['matched']) for b in NORMAL}
    INS[sc] = dict(cnt=cnt, **summarise(cnt))
    INS[sc]['median_dt'] = float(np.median(s['dt']))
RES['in_sample'] = {sc: {k: v for k, v in INS[sc].items() if k != 'cnt'} for sc in SCOPES}

# =============================================================================
# 2. Nested leave-one-burn-out validation (Must-Fix 1)
#    Inside each fold the refractory interval, match window, reference temperature AND decline
#    threshold are all derived from the seven training burns only; the held-out burn is then scored.
# =============================================================================
LOBO = {}
for sc in SCOPES:
    folds, cnt, cnt20, dts_all = [], {}, {}, []
    for h in NORMAL:
        tr = [b for b in NORMAL if b != h]
        k = derive_constants(tr, B)
        thr, tr_score = choose_threshold(tr, B, k['t_amb'], k['refract'], k['win'], sc)
        s = score_burns([h], B, thr, k['t_amb'], k['refract'], k['win'], sc)
        s20 = score_burns([h], B, thr, k['t_amb'], k['refract'], 20, sc)      # common window for comparability
        cnt[h] = (s['real'], s['trig'], s['matched'])
        cnt20[h] = (s20['real'], s20['trig'], s20['matched'])
        dts_all += s['dt']
        folds.append(dict(held_out=h, **k, threshold=thr, train_f1=tr_score['f1'],
                          heldout_real=s['real'], heldout_alerts=s['trig'], heldout_matched=s['matched'],
                          heldout_recall=s['matched'] / s['real'],
                          heldout_precision=s['matched'] / s['trig'] if s['trig'] else 0.0,
                          median_dt=float(np.median(s['dt'])) if s['dt'] else None))
    pd.DataFrame(folds).to_csv(os.path.join(TAB, f'lobo_folds_{sc}.csv'), index=False)
    LOBO[sc] = dict(cnt=cnt, folds=folds, dt=dts_all)
    LOBO[sc].update(summarise(cnt))
    LOBO[sc]['fixed_window20'] = summarise(cnt20)
    LOBO[sc]['median_dt'] = float(np.median(dts_all))
    LOBO[sc]['pct_after'] = float(np.mean(np.array(dts_all) < 0))
    LOBO[sc]['n_matched_pairs'] = len(dts_all)
RES['lobo'] = {sc: {k: v for k, v in LOBO[sc].items() if k not in ('cnt', 'dt')} for sc in SCOPES}
RES['lobo_constants_range'] = dict(
    thresholds=sorted({f['threshold'] for f in LOBO['full']['folds']} | {f['threshold'] for f in LOBO['disarm']['folds']}),
    refractory=sorted({f['refract'] for f in LOBO['full']['folds']}),
    window=sorted({f['win'] for f in LOBO['full']['folds']}),
    t_amb=sorted({f['t_amb'] for f in LOBO['full']['folds']}))

# Burn 9 is a second, fully unseen test: constants fixed on all eight normal burns
b9 = {}
for sc in SCOPES:
    s = score_burns([PERTURB], B, THR_V12, K_ALL['t_amb'], REFR, WIN, sc)
    b9[sc] = dict(real=s['real'], alerts=s['trig'], matched=s['matched'], dt=s['dt'])
RES['burn9_thermal'] = b9

# =============================================================================
# 3. Time-only baselines (Must-Fix 4) - same LOBO protocol, same scoring
# =============================================================================
P_GRID = range(30, 151)


def baseline_alerts(kind, b, P, first_med, refract):
    ev, dur = B[b]['ev'], B[b]['dur']
    if kind == 'refractory_only':           # rule with no temperature input: fires every `refract` s
        return list(range(0, dur, refract))
    if kind == 'fixed_from_log_start':      # metronome started when logging starts
        return list(range(P, dur, P))
    if kind == 'fixed_from_first_addition':  # metronome started at the first marked addition
        return list(range(ev[0], dur, P))
    if kind == 'timed_from_previous_addition':  # alert P s after every marked addition; first one at the
        return [first_med] + [t + P for t in ev]  # training-median first-addition time
    raise ValueError(kind)


def score_alerts(burns, kind, P, first_med, refract, w, sc):
    cnt, dts = {}, []
    for b in burns:
        real = B[b]['ev']
        end = scope_end(b, B, w, sc)
        al = [x for x in baseline_alerts(kind, b, P, first_med, refract) if x <= end]
        m = match(real, al, w)
        cnt[b] = (len(real), len(al), len(m))
        dts += [r - t for r, t in m]
    return cnt, dts


BASE = {}
KINDS = ['refractory_only', 'fixed_from_log_start', 'fixed_from_first_addition', 'timed_from_previous_addition']
for sc in SCOPES:
    BASE[sc] = {}
    for kind in KINDS:
        cnt, dts, Ps = {}, [], []
        for h in NORMAL:
            tr = [b for b in NORMAL if b != h]
            k = derive_constants(tr, B)
            first_med = int(np.median([B[b]['ev'][0] for b in tr]))
            if kind == 'refractory_only':
                P = k['refract']
            else:
                best = None
                for P_ in P_GRID:
                    c, _ = score_alerts(tr, kind, P_, first_med, k['refract'], k['win'], sc)
                    f = pooled(c, tr)[2]
                    if best is None or f > best[0] + 1e-12:
                        best = (f, P_)
                P = best[1]
            c, d = score_alerts([h], kind, P, first_med, k['refract'], k['win'], sc)
            cnt[h] = c[h]; dts += d; Ps.append(P)
        BASE[sc][kind] = dict(cnt=cnt, dt=dts, P=Ps)
        BASE[sc][kind].update(summarise(cnt))
        BASE[sc][kind]['median_abs_dt'] = float(np.median(np.abs(dts))) if dts else None
RES['baselines_lobo'] = {sc: {k: {kk: vv for kk, vv in v.items() if kk not in ('cnt', 'dt')} for k, v in BASE[sc].items()}
                         for sc in SCOPES}
RES['thermal_lobo_median_abs_dt'] = {sc: float(np.median(np.abs(LOBO[sc]['dt']))) for sc in SCOPES}

# paired burn-level comparison: thermal minus baseline (held-out F1), burn-cluster bootstrap
rng = np.random.default_rng(SEED_BOOT + 1)
PAIR = {}
for sc in SCOPES:
    PAIR[sc] = {}
    for kind in KINDS:
        diffs = []
        for _ in range(N_BOOT):
            s = list(rng.choice(NORMAL, len(NORMAL), replace=True))
            diffs.append(pooled(LOBO[sc]['cnt'], s)[2] - pooled(BASE[sc][kind]['cnt'], s)[2])
        d0 = pooled(LOBO[sc]['cnt'], NORMAL)[2] - pooled(BASE[sc][kind]['cnt'], NORMAL)[2]
        pb = [LOBO[sc]['cnt'][b][2] for b in NORMAL]
        PAIR[sc][kind] = dict(f1_diff=d0, ci95=[float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))],
                              burns_thermal_better=int(sum(
                                  f1_of(LOBO[sc]['cnt'][b][2], *[LOBO[sc]['cnt'][b][i] for i in (0, 1)])[2] >
                                  f1_of(BASE[sc][kind]['cnt'][b][2], *[BASE[sc][kind]['cnt'][b][i] for i in (0, 1)])[2]
                                  for b in NORMAL)))
RES['paired_thermal_minus_baseline'] = PAIR

# layering tempo: does performance hold where intervals differ from the typical one?
iv = []
for b in NORMAL:
    prev = None
    for t in B[b]['ev']:
        iv.append((b, t, (t - prev) if prev is not None else np.nan)); prev = t
IV = pd.DataFrame(iv, columns=['burn', 't', 'interval'])


def per_addition_hits(kind_or_thermal, sc):
    """Held-out hit (1/0) for every addition under the LOBO protocol."""
    hits = {}
    for h in NORMAL:
        tr = [b for b in NORMAL if b != h]
        k = derive_constants(tr, B)
        if kind_or_thermal == 'thermal':
            thr = LOBO[sc]['folds'][NORMAL.index(h)]['threshold']
            al = [x for x in run_rule(B[h]['sm'], thr, k['t_amb'], k['refract']) if x <= scope_end(h, B, k['win'], sc)]
        else:
            P = BASE[sc][kind_or_thermal]['P'][NORMAL.index(h)]
            first_med = int(np.median([B[b]['ev'][0] for b in tr]))
            al = [x for x in baseline_alerts(kind_or_thermal, h, P, first_med, k['refract']) if x <= scope_end(h, B, k['win'], sc)]
        m = dict(match(B[h]['ev'], al, k['win']))
        for t in B[h]['ev']:
            hits[(h, t)] = int(t in m)
    return hits


TEMPO = {}
H_th = per_addition_hits('thermal', 'full')
H_met = per_addition_hits('timed_from_previous_addition', 'full')
H_fix = per_addition_hits('fixed_from_first_addition', 'full')
IV['hit_thermal'] = [H_th[(r.burn, r.t)] for r in IV.itertuples()]
IV['hit_metronome_prev'] = [H_met[(r.burn, r.t)] for r in IV.itertuples()]
IV['hit_fixed_first'] = [H_fix[(r.burn, r.t)] for r in IV.itertuples()]
IV.to_csv(os.path.join(TAB, 'per_addition_heldout_hits.csv'), index=False)
med_iv = float(IV['interval'].median())
for name, mask in [('short (<60 s)', IV.interval < 60), ('typical (60-90 s)', (IV.interval >= 60) & (IV.interval <= 90)),
                   ('long (>90 s)', IV.interval > 90)]:
    sub = IV[mask]
    TEMPO[name] = dict(n=int(len(sub)), thermal=float(sub.hit_thermal.mean()), metronome_prev=float(sub.hit_metronome_prev.mean()),
                       fixed_first=float(sub.hit_fixed_first.mean()))
RES['tempo_strata_recall'] = TEMPO
RES['interval_median_s'] = med_iv

# Burn 9 (intervals 48-176 s, unseen) for the baselines: parameters from all eight normal burns
first_med_all = int(np.median([B[b]['ev'][0] for b in NORMAL]))
B9BASE = {}
for sc in SCOPES:
    B9BASE[sc] = {}
    for kind in KINDS:
        if kind == 'refractory_only':
            P = REFR
        else:
            best = None
            for P_ in P_GRID:
                c, _ = score_alerts(NORMAL, kind, P_, first_med_all, REFR, WIN, sc)
                f = pooled(c, NORMAL)[2]
                if best is None or f > best[0] + 1e-12:
                    best = (f, P_)
            P = best[1]
        c, d = score_alerts([PERTURB], kind, P, first_med_all, REFR, WIN, sc)
        B9BASE[sc][kind] = dict(P=P, real=c[PERTURB][0], alerts=c[PERTURB][1], matched=c[PERTURB][2])
RES['burn9_baselines'] = B9BASE

# Signal-shift null: does the *alignment* of the temperature signal with the additions matter?
rng = np.random.default_rng(SEED_SHIFT)
obs_f1 = {sc: INS[sc]['f1'] for sc in SCOPES}
null_f1 = {sc: [] for sc in SCOPES}
for _ in range(N_NULL):
    shifted = {}
    for b in NORMAL:
        sm = B[b]['sm']; n = len(sm); u = int(rng.integers(60, n - 60))
        shifted[b] = pd.Series(np.roll(sm.values, u), index=sm.index)
    for sc in SCOPES:
        s = score_burns(NORMAL, B, THR_V12, T_AMB_V12, REFR, WIN, sc, sm_map=shifted)
        null_f1[sc].append(s['f1'])
RES['signal_shift_null'] = {sc: dict(observed_f1=obs_f1[sc], null_mean=float(np.mean(null_f1[sc])),
                                     null_p95=float(np.percentile(null_f1[sc], 95)), null_max=float(np.max(null_f1[sc])),
                                     p=float((np.sum(np.array(null_f1[sc]) >= obs_f1[sc]) + 1) / (N_NULL + 1)))
                            for sc in SCOPES}
RES['_null_f1_full'] = [float(x) for x in null_f1['full']]

# =============================================================================
# 4. The refractory interval: exactly what it removes (Must-Fix 4, sentence to be corrected)
# =============================================================================
s0 = score_burns(NORMAL, B, THR_V12, T_AMB_V12, 0, WIN, 'disarm')
s48 = score_burns(NORMAL, B, THR_V12, T_AMB_V12, REFR, WIN, 'disarm')
lost = []
for b in NORMAL:
    m0 = {r for r, _ in s0['per'][b]['pairs']}; m48 = {r for r, _ in s48['per'][b]['pairs']}
    for r in sorted(m0 - m48):
        al0 = dict(s0['per'][b]['pairs']).get(r)
        prev_alerts = [t for t in s48['per'][b]['trigs'] if t < r]
        lost.append(dict(burn=b, addition_s=r, matched_alert_without_refractory_s=al0,
                         last_alert_before_addition_s=(prev_alerts[-1] if prev_alerts else None),
                         previous_addition_s=max([t for t in B[b]['ev'] if t < r], default=None)))
RES['refractory_lost_additions'] = lost
RES['refractory_effect'] = dict(no_refractory=dict(recall=s0['recall'], precision=s0['precision'], f1=s0['f1'], alerts=s0['trig'], matched=s0['matched']),
                                with_refractory=dict(recall=s48['recall'], precision=s48['precision'], f1=s48['f1'], alerts=s48['trig'], matched=s48['matched']))

# =============================================================================
# 5. Timing uncertainty (Must-Fix 6, Minor 4)
# =============================================================================
ALERTS_INS = {b: [x for x in run_rule(B[b]['sm'], THR_V12, T_AMB_V12, REFR) if x <= scope_end(b, B, WIN, 'disarm')] for b in NORMAL}
rng = np.random.default_rng(SEED_JITTER)
JIT = {}
for sigma in (0, 1, 2, 3, 5):
    med, aft, rec, prec = [], [], [], []
    for _ in range(N_JIT if sigma else 1):
        dts, M, R, T = [], 0, 0, 0
        for b in NORMAL:
            ev = np.array(B[b]['ev'], float)
            ev = np.sort(np.round(ev + (rng.normal(0, sigma, len(ev)) if sigma else 0)).astype(int))
            m = match(ev.tolist(), ALERTS_INS[b], WIN)
            dts += [r - t for r, t in m]; M += len(m); R += len(ev); T += len(ALERTS_INS[b])
        med.append(np.median(dts)); aft.append(np.mean(np.array(dts) < 0)); rec.append(M / R); prec.append(M / T)
    JIT[str(sigma)] = dict(median_dt=[float(np.percentile(med, 2.5)), float(np.median(med)), float(np.percentile(med, 97.5))],
                           pct_after=[float(np.percentile(aft, 2.5)), float(np.median(aft)), float(np.percentile(aft, 97.5))],
                           recall=float(np.mean(rec)), precision=float(np.mean(prec)))
RES['observer_jitter'] = JIT
SHIFT = {}
for off in (-5, -3, -2, -1, 0, 1, 2, 3, 5):      # systematic offset of every recorded addition (marker late = positive)
    dts = []
    for b in NORMAL:
        ev = [t + off for t in B[b]['ev']]
        m = match(ev, ALERTS_INS[b], WIN); dts += [r - t for r, t in m]
    SHIFT[str(off)] = dict(median_dt=float(np.median(dts)), pct_after=float(np.mean(np.array(dts) < 0)), matched=len(dts))
RES['observer_offset'] = SHIFT

# filter delay and simulated extra sensor lag
FD = {}
for mw, aw in [(1, 1), (3, 3), (5, 5)]:
    smm = {b: smooth(B[b]['tc1'], mw, aw) for b in NORMAL}
    s = score_burns(NORMAL, B, THR_V12, T_AMB_V12, REFR, WIN, 'disarm', sm_map=smm)
    FD[f'{mw}+{aw}'] = dict(median_dt=float(np.median(s['dt'])), f1=s['f1'])
RES['filter_delay'] = FD


def lag1(x, tau):
    if tau == 0:
        return x.copy()
    a = 1 - np.exp(-1.0 / tau)
    y = np.empty_like(x, dtype=float); y[0] = x[0]
    for i in range(1, len(x)):
        y[i] = y[i - 1] + a * (x[i] - y[i - 1])
    return y


LAG = {}
for tau in (0, 2, 4, 6, 8, 10):
    smm = {b: smooth(pd.Series(lag1(B[b]['tc1'].values, tau), index=B[b]['tc1'].index)) for b in NORMAL}
    s = score_burns(NORMAL, B, THR_V12, T_AMB_V12, REFR, WIN, 'disarm', sm_map=smm)
    LAG[str(tau)] = dict(median_dt=float(np.median(s['dt'])), recall=s['recall'], precision=s['precision'], f1=s['f1'])
RES['extra_sensor_lag'] = LAG

# where the 7 s goes: time of the alert relative to the retrospective cycle peak vs the addition
pk_alert, pk_add, dec_alert = [], [], []
for b in NORMAL:
    sm = B[b]['sm']; prev = 0
    m = dict(match(B[b]['ev'], ALERTS_INS[b], WIN))
    for t in B[b]['ev']:
        seg = sm.loc[prev:t]
        pk_t = int(seg.idxmax()); pk_v = float(seg.max())
        if t in m:
            a = m[t]
            pk_add.append(t - pk_t); pk_alert.append(a - pk_t)
            dec_alert.append(pk_v - float(sm.loc[a]))
        prev = t
RES['threshold_crossing_budget'] = dict(median_peak_to_addition_s=float(np.median(pk_add)), median_peak_to_alert_s=float(np.median(pk_alert)),
                                        median_decline_at_alert_C=float(np.median(dec_alert)), n=len(pk_add))

# =============================================================================
# 6. Sensor position: the same rule on TC2 and TC3 (Must-Fix 8)
# =============================================================================
SENS = {}
for ch in ('tc1', 'tc2', 'tc3'):
    smm = {}
    for b in NORMAL:
        x = B[b][ch].interpolate(limit_direction='both')
        smm[b] = smooth(x)
    out = {}
    for sc in SCOPES:
        cnt, dts, thrs = {}, [], []
        for h in NORMAL:
            tr = [b for b in NORMAL if b != h]
            k = derive_constants(tr, B)
            pre = [float(smm[b].loc[:9].min()) for b in tr]
            t_amb_ch = float(np.median([p for p in pre if p < 100]))
            best = None
            for thr in THR_GRID:
                s = score_burns(tr, B, thr, t_amb_ch, k['refract'], k['win'], sc, sm_map=smm)
                key = (round(s['f1'], 6), -thr)
                if best is None or key > best[0]:
                    best = (key, thr)
            thr = best[1]
            s = score_burns([h], B, thr, t_amb_ch, k['refract'], k['win'], sc, sm_map=smm)
            cnt[h] = (s['real'], s['trig'], s['matched']); dts += s['dt']; thrs.append(thr)
        out[sc] = dict(**summarise(cnt), median_dt=float(np.median(dts)) if dts else None,
                       pct_after=float(np.mean(np.array(dts) < 0)) if dts else None, thresholds=thrs)
    cyc = [float(smm[b].max()) for b in NORMAL]
    out['peak_range_C'] = [min(cyc), max(cyc)]
    SENS[ch] = out
# agreement of alert times between channels (in-sample TC1-constants applied to each channel with its own T_AMB)
RES['sensor_position'] = SENS
agree = {}
al1 = {b: run_rule(B[b]['sm'], THR_V12, T_AMB_V12, REFR) for b in NORMAL}
for ch in ('tc2', 'tc3'):
    n_ag = n_tot = 0
    for b in NORMAL:
        x = smooth(B[b][ch].interpolate(limit_direction='both'))
        t_amb_ch = float(np.median([float(smooth(B[bb][ch].interpolate(limit_direction='both')).loc[:9].min()) for bb in NORMAL
                                    if float(smooth(B[bb][ch].interpolate(limit_direction='both')).loc[:9].min()) < 100]))
        a2 = run_rule(x, THR_V12, t_amb_ch, REFR)
        for t in al1[b]:
            n_tot += 1; n_ag += int(any(abs(t - u) <= 10 for u in a2))
    agree[ch] = dict(tc1_alerts_with_alert_within_10s=n_ag, tc1_alerts=n_tot)
RES['sensor_alert_agreement'] = agree

# =============================================================================
# 7. Alternative timing null models for cycle position (Recommended 4)
# =============================================================================


def cycle_pos_median(evmap):
    pos = []
    for b in NORMAL:
        sm = B[b]['sm'].values; prev = 0
        for t in evmap[b]:
            seg = sm[prev:t + 1] if t > prev else sm[max(0, t - 1):t + 1]
            lo, hi, cur = seg.min(), seg.max(), sm[t]
            pos.append(100.0 * (cur - lo) / (hi - lo) if hi > lo else 100.0)
            prev = t
    return float(np.median(pos)), pos


obs_med, obs_pos = cycle_pos_median({b: B[b]['ev'] for b in NORMAL})
rng = np.random.default_rng(SEED_SHIFT + 7)
NULLS = {'uniform_random_times': [], 'rhythm_preserving_circular_shift': [], 'metronome_random_phase': []}
per_burn_null = {b: [] for b in NORMAL}
for _ in range(N_NULL):
    em1, em2, em3 = {}, {}, {}
    for b in NORMAL:
        dur, ev = B[b]['dur'], np.array(B[b]['ev'])
        em1[b] = sorted(rng.choice(np.arange(1, dur), size=len(ev), replace=False).tolist())
        u = int(rng.integers(0, dur))
        em2[b] = sorted(set(((ev + u) % dur).astype(int).tolist()))
        P = float(np.median(np.diff(ev))); ph = rng.uniform(0, P)
        em3[b] = sorted(set(int(x) for x in np.arange(ph, dur, P) if x >= 1))
    NULLS['uniform_random_times'].append(cycle_pos_median(em1)[0])
    NULLS['rhythm_preserving_circular_shift'].append(cycle_pos_median(em2)[0])
    NULLS['metronome_random_phase'].append(cycle_pos_median(em3)[0])
    # per-burn medians under the circular shift
    for b in NORMAL:
        sm = B[b]['sm'].values; prev = 0; pos = []
        for t in em2[b]:
            seg = sm[prev:t + 1] if t > prev else sm[max(0, t - 1):t + 1]
            lo, hi = seg.min(), seg.max()
            pos.append(100.0 * (sm[t] - lo) / (hi - lo) if hi > lo else 100.0); prev = t
        per_burn_null[b].append(float(np.median(pos)))
per_burn_obs = {}
for b in NORMAL:
    sm = B[b]['sm'].values; prev = 0; pos = []
    for t in B[b]['ev']:
        seg = sm[prev:t + 1] if t > prev else sm[max(0, t - 1):t + 1]
        lo, hi = seg.min(), seg.max()
        pos.append(100.0 * (sm[t] - lo) / (hi - lo) if hi > lo else 100.0); prev = t
    per_burn_obs[b] = float(np.median(pos))
RES['position_null_models'] = dict(
    observed_median=obs_med,
    models={k: dict(mean=float(np.mean(v)), p95=float(np.percentile(v, 95)), max=float(np.max(v)),
                    p=float((np.sum(np.array(v) >= obs_med) + 1) / (N_NULL + 1))) for k, v in NULLS.items()},
    per_burn={str(b): dict(observed=per_burn_obs[b], null_mean=float(np.mean(per_burn_null[b])),
                           p=float((np.sum(np.array(per_burn_null[b]) >= per_burn_obs[b]) + 1) / (N_NULL + 1)))
              for b in NORMAL},
    burns_above_null_mean=int(sum(per_burn_obs[b] > np.mean(per_burn_null[b]) for b in NORMAL)))
RES['_null_pos_shift'] = [float(x) for x in NULLS['rhythm_preserving_circular_shift']]

# =============================================================================
# 8. Is the reference-normalised decline needed? (Recommended 1)
# =============================================================================
FORM = {}
ABS_GRID = list(range(10, 205, 5))


def run_abs(sm, d_abs, refract):
    v, idx = sm.values, sm.index.values
    peak, last, trig = v[0], -10 ** 9, []
    for i in range(len(v)):
        x, tt = v[i], int(idx[i])
        peak = max(peak, x)
        if peak - x >= d_abs and tt - last >= refract:
            trig.append(tt); last = tt; peak = x
    return trig


def score_abs(burns, d_abs, refract, w, sc):
    cnt, dts = {}, []
    for b in burns:
        al = [x for x in run_abs(B[b]['sm'], d_abs, refract) if x <= scope_end(b, B, w, sc)]
        m = match(B[b]['ev'], al, w); cnt[b] = (len(B[b]['ev']), len(al), len(m)); dts += [r - t for r, t in m]
    return cnt, dts


for sc in ('full',):
    out = {}
    # (a) reference-normalised (adopted) and (b) % of Celsius reading: both nested LOBO
    cnt_c, thr_c = {}, []
    for h in NORMAL:
        tr = [b for b in NORMAL if b != h]
        k = derive_constants(tr, B)
        thr, _ = choose_threshold(tr, B, k['t_amb'], k['refract'], k['win'], sc, norm='celsius')
        s = score_burns([h], B, thr, k['t_amb'], k['refract'], k['win'], sc, norm='celsius')
        cnt_c[h] = (s['real'], s['trig'], s['matched']); thr_c.append(thr)
    out['percent_of_celsius_reading'] = dict(**summarise(cnt_c, ci=False), thresholds=thr_c)
    # (c) fixed absolute decline in degrees C
    cnt_a, thr_a = {}, []
    for h in NORMAL:
        tr = [b for b in NORMAL if b != h]
        k = derive_constants(tr, B)
        best = None
        for d in ABS_GRID:
            c, _ = score_abs(tr, d, k['refract'], k['win'], sc); f = pooled(c, tr)[2]
            if best is None or f > best[0] + 1e-12:
                best = (f, d)
        c, _ = score_abs([h], best[1], k['refract'], k['win'], sc)
        cnt_a[h] = c[h]; thr_a.append(best[1])
    out['absolute_decline_degC'] = dict(**summarise(cnt_a, ci=False), thresholds=thr_a)
    out['reference_normalised_adopted'] = {k: v for k, v in summarise(LOBO[sc]['cnt'], ci=False).items()}
    # operating-temperature dependence: recall by size of the cycle peak, in-sample best constants for each form
    peaks = []
    for b in NORMAL:
        sm = B[b]['sm']; prev = 0
        for t in B[b]['ev']:
            peaks.append((b, t, float(sm.loc[prev:t].max()))); prev = t
    pk = pd.DataFrame(peaks, columns=['burn', 't', 'peak'])
    thr_ref = THR_V12
    thr_cel = max((score_burns(NORMAL, B, th / 1000, 0, REFR, WIN, sc, norm='celsius')['f1'], th / 1000)
                   for th in range(20, 605, 5))[1]
    d_abs = max((score_abs(NORMAL, d, REFR, WIN, sc)[0], d) and (pooled(score_abs(NORMAL, d, REFR, WIN, sc)[0], NORMAL)[2], d)
                for d in ABS_GRID)[1]
    hit = {'ref': {}, 'cel': {}, 'abs': {}}
    for b in NORMAL:
        for name, al in (('ref', run_rule(B[b]['sm'], thr_ref, T_AMB_V12, REFR)), ('cel', run_rule(B[b]['sm'], thr_cel, 0, REFR)),
                         ('abs', run_abs(B[b]['sm'], d_abs, REFR))):
            m = dict(match(B[b]['ev'], al, WIN))
            for t in B[b]['ev']:
                hit[name][(b, t)] = int(t in m)
    for name in hit:
        pk[name] = [hit[name][(r.burn, r.t)] for r in pk.itertuples()]
    cuts = pk['peak'].quantile([1 / 3, 2 / 3]).tolist()
    pk['tercile'] = np.digitize(pk['peak'], cuts)
    out['recall_by_cycle_peak_tercile'] = {
        f'T{i + 1}': dict(peak_range=[float(pk[pk.tercile == i]['peak'].min()), float(pk[pk.tercile == i]['peak'].max())],
                          n=int((pk.tercile == i).sum()), ref=float(pk[pk.tercile == i]['ref'].mean()),
                          celsius=float(pk[pk.tercile == i]['cel'].mean()), absolute=float(pk[pk.tercile == i]['abs'].mean()))
        for i in range(3)}
    out['insample_best'] = dict(ref_thr=thr_ref, celsius_thr=thr_cel, absolute_degC=d_abs)
    FORM[sc] = out
RES['formulations'] = FORM

# =============================================================================
# 9. Is any advance warning available in these data? (Must-Fix 3 / 9, Minor 2)
# =============================================================================
EW = {}
LEAD_MIN, LEAD_MAX = 3, 20       # an alert is a correct early warning if the addition follows it by 3-20 s
rows = []
for thr in (0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.125, 0.15):
    cnt, dts, ea, tot = {}, [], 0, 0
    for b in NORMAL:
        s = score_burns([b], B, thr, T_AMB_V12, REFR, WIN, 'full')
        cnt[b] = (s['real'], s['trig'], s['matched']); dts += s['dt']
        ev = np.array(B[b]['ev'])
        for t in s['per'][b]['trigs']:
            tot += 1; ea += int(((ev - t >= LEAD_MIN) & (ev - t <= LEAD_MAX)).any())
    r, p, f = pooled(cnt, NORMAL)
    rows.append(dict(threshold=thr, alerts=tot, recall=r, precision=p,
                     matched_with_lead_ge3s=float(np.mean(np.array(dts) >= LEAD_MIN)), median_lead_s=float(np.median(dts)),
                     early_warning_precision=ea / tot))
EW['decline_threshold_sweep'] = rows
pd.DataFrame(rows).to_csv(os.path.join(TAB, 'early_warning_threshold_sweep.csv'), index=False)

# hazard forecast: P(next addition 3-20 s ahead) from trailing-window thermal features and/or time since last addition
from sklearn.ensemble import GradientBoostingClassifier  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402
from sklearn.pipeline import make_pipeline  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402


def feats(b):
    sm = B[b]['sm'].values; ev = np.array(B[b]['ev']); X, y, T = [], [], []
    for t in range(40, int(ev[-1]) + 1):
        prev = ev[ev < t]
        tla = t - prev[-1] if len(prev) else t
        w = sm[max(0, t - 120):t + 1]
        pk = w.max(); pkt = t - (max(0, t - 120) + int(w.argmax()))
        dec = pk - sm[t]; decf = dec / (pk - T_AMB_V12) if pk > T_AMB_V12 else 0.0
        X.append([tla, dec, decf, (sm[t] - sm[t - 5]) / 5, (sm[t] - sm[t - 10]) / 10, (sm[t] - sm[t - 20]) / 20, pkt,
                  sm[t] - w.min(), (sm[t] - w.min()) / (pk - w.min() + 1e-9)])
        nxt = ev[ev > t]; y.append(int(len(nxt) > 0 and LEAD_MIN <= nxt[0] - t <= LEAD_MAX)); T.append(t)
    return np.array(X), np.array(y), T


FD_ = {b: feats(b) for b in NORMAL}
SETS = {'time_since_last_addition_only': [0], 'thermal_features_only': [1, 2, 3, 4, 5, 6, 7, 8], 'thermal_plus_time': list(range(9))}
mk = lambda: make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=500))  # noqa: E731


def alerts_from_p(p, times, th, refr=REFR):
    out, last = [], -10 ** 9
    for pi, t in zip(p, times):
        if pi >= th and t - last >= refr:
            out.append(t); last = t
    return out


def early_match(real, al):
    pairs = sorted((r - a, r, a) for r in real for a in al if LEAD_MIN <= r - a <= LEAD_MAX)
    ur, ua, m = set(real), set(al), []
    for _, r, a in pairs:
        if r in ur and a in ua:
            m.append((r, a)); ur.discard(r); ua.discard(a)
    return m


FC = {}
for name, cols in SETS.items():
    aucs, cnt = [], {}
    for h in NORMAL:
        tr = [b for b in NORMAL if b != h]
        Xtr = np.vstack([FD_[b][0][:, cols] for b in tr]); ytr = np.concatenate([FD_[b][1] for b in tr])
        m = mk().fit(Xtr, ytr)
        aucs.append(float(roc_auc_score(FD_[h][1], m.predict_proba(FD_[h][0][:, cols])[:, 1])))
        best = None
        for th in np.arange(0.2, 0.95, 0.05):
            R_ = T_ = M_ = 0
            for b in tr:
                al = alerts_from_p(m.predict_proba(FD_[b][0][:, cols])[:, 1], FD_[b][2], th)
                R_ += len(B[b]['ev']); T_ += len(al); M_ += len(early_match(B[b]['ev'], al))
            f = f1_of(M_, R_, T_)[2]
            if best is None or f > best[0]:
                best = (f, th)
        al = alerts_from_p(m.predict_proba(FD_[h][0][:, cols])[:, 1], FD_[h][2], best[1])
        cnt[h] = (len(B[h]['ev']), len(al), len(early_match(B[h]['ev'], al)))
    r, p, f = pooled(cnt, NORMAL)
    FC[name] = dict(heldout_auc_per_burn=aucs, macro_auc=float(np.mean(aucs)), early_recall=r, early_precision=p, early_f1=f)
EW['forecast_lobo'] = FC
EW['target'] = dict(lead_min_s=LEAD_MIN, lead_max_s=LEAD_MAX,
                    prevalence=float(np.mean(np.concatenate([FD_[b][1] for b in NORMAL]))))
RES['early_warning'] = EW

# =============================================================================
# write
# =============================================================================
json.dump(RES, open(os.path.join(OUT, 'v13_results.json'), 'w'), indent=1, default=float)
pd.DataFrame([dict(scope=sc, method=k, **{kk: vv for kk, vv in v.items() if kk in ('recall', 'precision', 'f1', 'macro_recall', 'macro_precision')})
              for sc in SCOPES for k, v in BASE[sc].items()] +
             [dict(scope=sc, method='thermal_rule_lobo', **{kk: LOBO[sc][kk] for kk in ('recall', 'precision', 'f1', 'macro_recall', 'macro_precision')}) for sc in SCOPES] +
             [dict(scope=sc, method='thermal_rule_insample_v12', **{kk: INS[sc][kk] for kk in ('recall', 'precision', 'f1', 'macro_recall', 'macro_precision')}) for sc in SCOPES]
             ).to_csv(os.path.join(TAB, 'baselines_and_thermal.csv'), index=False)
print('written', os.path.join(OUT, 'v13_results.json'))
