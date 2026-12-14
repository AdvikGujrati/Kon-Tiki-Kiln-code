#!/usr/bin/env python3
"""Cross-artisan analysis (reviewer MF1, artisan part). Artisan A = burns 1-3, B = 4-6, C = 7-8.
Uses the unchanged rule code in kontiki_core.py. Writes results/artisan/artisan_results.json and CSV tables.
Run from anywhere:  python3 code/v13_artisan.py   (seed 20261101 for the per-artisan timing null)"""
import sys, os, json, itertools
import numpy as np, pandas as pd
from scipy import stats
CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(CODE), 'results', 'artisan')
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, CODE)
from kontiki_core import (NORMAL, load_all, run_rule, match, derive_constants, score_burns,
                          choose_threshold, scope_end)
B = load_all()
ART = {'A': [1, 2, 3], 'B': [4, 5, 6], 'C': [7, 8]}
ART_OF = {b: a for a, bs in ART.items() for b in bs}
SEED = 20261101
RES = {}

# ---------------------------------------------------------------- 1. per-addition behaviour
pe = pd.read_csv(os.path.join(os.path.dirname(CODE), 'results', 'peak_events.csv'))
pe = pe[pe.burn.isin(NORMAL)].copy()
pe['artisan'] = pe.burn.map(ART_OF)
iv = []
for b in NORMAL:
    ev = B[b]['ev']
    iv += [(b, ART_OF[b], ev[i], ev[i] - ev[i - 1]) for i in range(1, len(ev))]
IV = pd.DataFrame(iv, columns=['burn', 'artisan', 't', 'interval'])

def q(x):
    x = np.asarray(x, float); return [float(np.median(x)), float(np.percentile(x, 25)), float(np.percentile(x, 75))]

desc = {}
for a, bs in ART.items():
    p = pe[pe.artisan == a]; i = IV[IV.artisan == a].interval
    desc[a] = dict(burns=bs, additions=int(len(p)), additions_per_burn=[len(B[b]['ev']) for b in bs],
                   cycle_position_pct=q(p.pos), lag_s=q(p.lag), decline_C=q(p['drop']), peak_C=q(p.peak_v),
                   interval_s=q(i), interval_cv=float(i.std() / i.mean()),
                   duration_s=[B[b]['dur'] for b in bs])
RES['descriptive'] = desc

# addition-level Kruskal-Wallis (pseudo-replicated: reported for description only)
kw = {}
for col, df in (('pos', pe), ('lag', pe), ('drop', pe), ('interval', IV)):
    g = [df[df.artisan == a][col].values for a in ART]
    h, p = stats.kruskal(*g); kw[col] = dict(H=float(h), p=float(p))
RES['addition_level_kruskal'] = kw

# burn-level exact permutation test: are burn medians grouped by artisan more than chance?
bm = pd.DataFrame({'pos': pe.groupby('burn').pos.median(), 'lag': pe.groupby('burn').lag.median(),
                   'drop': pe.groupby('burn')['drop'].median(), 'interval': IV.groupby('burn').interval.median()})
labels = [ART_OF[b] for b in NORMAL]

def between_ss(vals, lab):
    vals = np.asarray(vals); m = vals.mean(); s = 0.0
    for a in set(lab):
        v = vals[[l == a for l in lab]]; s += len(v) * (v.mean() - m) ** 2
    return s

perms = set()
for p in itertools.permutations(labels):
    perms.add(p)
perms = list(perms)          # 560 distinct partitions of 8 burns into groups of 3,3,2
bl = {}
for col in bm.columns:
    v = bm.loc[NORMAL, col].values
    obs = between_ss(v, labels); null = np.array([between_ss(v, p) for p in perms])
    tot = ((v - v.mean()) ** 2).sum()
    bl[col] = dict(burn_medians={str(b): float(bm.loc[b, col]) for b in NORMAL},
                   share_of_variance_between_artisans=float(obs / tot) if tot else 0.0,
                   p_exact=float(np.mean(null >= obs - 1e-12)), n_partitions=len(perms))
RES['burn_level_permutation'] = bl

# ---------------------------------------------------------------- 2. does each artisan add near the top? (circular-shift null per artisan)
rng = np.random.default_rng(SEED)

def pos_list(b, evs):
    sm = B[b]['sm'].values; prev = 0; out = []
    for t in evs:
        seg = sm[prev:t + 1] if t > prev else sm[max(0, t - 1):t + 1]
        lo, hi = seg.min(), seg.max(); out.append(100 * (sm[t] - lo) / (hi - lo) if hi > lo else 100.0); prev = t
    return out

art_null = {}
for a, bs in ART.items():
    obs = float(np.median(sum([pos_list(b, B[b]['ev']) for b in bs], [])))
    null = []
    for _ in range(2000):
        allp = []
        for b in bs:
            ev = np.array(B[b]['ev']); dur = B[b]['dur']; u = int(rng.integers(0, dur))
            allp += pos_list(b, sorted(set(((ev + u) % dur).astype(int).tolist())))
        null.append(np.median(allp))
    art_null[a] = dict(observed=obs, null_mean=float(np.mean(null)), p=float((np.sum(np.array(null) >= obs) + 1) / 2001))
RES['cycle_position_vs_shift_null'] = art_null

# ---------------------------------------------------------------- 3. rule performance by artisan
def cnt_of(s): return (s['real'], s['trig'], s['matched'])

def prf(c):
    R = sum(x[0] for x in c); T = sum(x[1] for x in c); M = sum(x[2] for x in c)
    r = M / R; p = M / T if T else 0; return dict(recall=r, precision=p, f1=2 * r * p / (r + p) if r + p else 0, additions=R, alerts=T, matched=M)

perf = {}
for sc in ('full', 'disarm'):
    # (a) existing leave-one-burn-out, regrouped by artisan
    lobo = {}
    for h in NORMAL:
        tr = [b for b in NORMAL if b != h]; k = derive_constants(tr, B)
        thr, _ = choose_threshold(tr, B, k['t_amb'], k['refract'], k['win'], sc)
        s = score_burns([h], B, thr, k['t_amb'], k['refract'], k['win'], sc); lobo[h] = s
    # (b) leave-one-ARTISAN-out: constants from the other two artisans only
    loao, folds, dts = {}, [], {}
    for a, test in ART.items():
        tr = [b for b in NORMAL if b not in test]; k = derive_constants(tr, B)
        thr, trs = choose_threshold(tr, B, k['t_amb'], k['refract'], k['win'], sc)
        s = score_burns(test, B, thr, k['t_amb'], k['refract'], k['win'], sc)
        loao[a] = s; dts[a] = s['dt']
        folds.append(dict(test_artisan=a, train_burns=tr, threshold=thr, refract=k['refract'], win=k['win'], t_amb=k['t_amb'],
                          train_f1=trs['f1'], **{kk: v for kk, v in prf([cnt_of(s)]).items()},
                          median_dt=float(np.median(s['dt'])), pct_after=float(np.mean(np.array(s['dt']) < 0))))
    perf[sc] = dict(
        lobo_by_artisan={a: prf([cnt_of(lobo[b]) for b in bs]) for a, bs in ART.items()},
        lobo_pooled=prf([cnt_of(lobo[b]) for b in NORMAL]),
        loao_folds=folds,
        loao_pooled=prf([cnt_of(loao[a]) for a in ART]),
        loao_median_dt=float(np.median(sum(dts.values(), []))),
        loao_pct_after=float(np.mean(np.array(sum(dts.values(), [])) < 0)))
    # (c) 3x3 transfer: fit on ONE artisan, test on each artisan
    mat = {}
    for a_tr, tr in ART.items():
        k = derive_constants(tr, B); thr, _ = choose_threshold(tr, B, k['t_amb'], k['refract'], k['win'], sc)
        mat[a_tr] = dict(threshold=thr, refract=k['refract'], win=k['win'],
                         test={a_te: prf([cnt_of(score_burns(te, B, thr, k['t_amb'], k['refract'], k['win'], sc))]) for a_te, te in ART.items()})
    perf[sc]['transfer_matrix'] = mat
    # (d) best threshold for each artisan alone (with its own constants)
    perf[sc]['own_threshold'] = {a: choose_threshold(bs, B, derive_constants(bs, B)['t_amb'], derive_constants(bs, B)['refract'],
                                                     derive_constants(bs, B)['win'], sc)[0] for a, bs in ART.items()}
RES['performance'] = perf

# timer restarted at each addition, leave-one-artisan-out, for comparison (whole log)
def timer_alerts(b, P, first):
    return [first] + [t + P for t in B[b]['ev']]
tim = {}
for a, test in ART.items():
    tr = [b for b in NORMAL if b not in test]; k = derive_constants(tr, B)
    first = int(np.median([B[b]['ev'][0] for b in tr])); best = None
    for P in range(30, 151):
        c = []
        for b in tr:
            al = [x for x in timer_alerts(b, P, first) if x <= scope_end(b, B, k['win'], 'full')]
            c.append((len(B[b]['ev']), len(al), len(match(B[b]['ev'], al, k['win']))))
        f = prf(c)['f1']
        if best is None or f > best[0] + 1e-12: best = (f, P)
    c = []
    for b in test:
        al = [x for x in timer_alerts(b, best[1], first) if x <= scope_end(b, B, k['win'], 'full')]
        c.append((len(B[b]['ev']), len(al), len(match(B[b]['ev'], al, k['win']))))
    tim[a] = dict(P=best[1], **prf(c))
RES['timer_loao_full'] = tim

json.dump(RES, open(os.path.join(OUT, 'artisan_results.json'), 'w'), indent=1, default=float)
rows = [dict(artisan=a, burns='-'.join(map(str, d['burns'])), additions=d['additions'],
             cycle_pos_median=d['cycle_position_pct'][0], lag_median_s=d['lag_s'][0], decline_median_C=d['decline_C'][0],
             interval_median_s=d['interval_s'][0], interval_cv=d['interval_cv'], peak_median_C=d['peak_C'][0]) for a, d in desc.items()]
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'artisan_patterns.csv'), index=False)
pd.DataFrame(perf['full']['loao_folds']).to_csv(os.path.join(OUT, 'leave_one_artisan_out_full.csv'), index=False)
print('done')
