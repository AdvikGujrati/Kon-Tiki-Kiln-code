#!/usr/bin/env python3
"""
Kon-Tiki trained-artisan layering rule - analysis pipeline.

Reads the nine raw logger CSV files and produces every number and every figure
used in the manuscript, from one event set, one processed signal and one rule.

Requires: pandas, numpy, matplotlib
Usage:    cd code && python3 biochar_pipeline.py [path/to/csv/directory]
Outputs:  ../results/results.json     every statistic, machine-readable
          ../results/peak_events.csv  per-addition cycle statistics
          ../figures/*.png            Figures 2-7 of the manuscript

Constants are fixed either by a stated convention or by a quantity measured from
the logs themselves. The only constant chosen against rule performance is the
decline threshold, and it is selected inside an already-fixed match window.
"""
import sys
import pandas as pd, numpy as np, json, os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
UP   = (sys.argv[1].rstrip('/') + '/') if len(sys.argv) > 1 else os.path.join(ROOT, 'data') + '/'
OUTD = os.path.join(ROOT, 'results'); FIGD = os.path.join(ROOT, 'figures')
os.makedirs(OUTD, exist_ok=True); os.makedirs(FIGD, exist_ok=True)
FILES = {b: f'Burn_{b}.csv' for b in range(1, 10)}
NORMAL, PERTURB = [1,2,3,4,5,6,7,8], 9
MED_W = MEAN_W = 3        # minimal causal filter that rejects a single-second spike
DEDUP_S = 5               # two marker presses closer than this = one physical addition
SEED = 20260914

# ============ 1. ingest ===================================================
def load(b):
    d = pd.read_csv(UP+FILES[b])
    d['ts'] = pd.to_datetime(d['Date']+' '+d['Time'], format='%d/%m/%Y %H:%M:%S')
    d['el'] = (d['ts']-d['ts'].iloc[0]).dt.total_seconds().astype(int)
    g = d.groupby('el')[['Thermocouple_1_C','Thermocouple_2_C','Thermocouple_3_C']].mean()
    g = g.reindex(range(int(g.index.min()), int(g.index.max())+1))
    assert g['Thermocouple_1_C'].isna().sum()==0, f'burn {b}: TC1 gap'
    raw = sorted(d.loc[d.Event=='BIOMASS_ADDED','el'].unique().tolist())
    ev, dropped = [], []
    for t in raw:
        (dropped if ev and t-ev[-1] < DEDUP_S else ev).append(t)
    return g, ev, raw, dropped

def smooth(s, mw=MED_W, aw=MEAN_W):
    return s.rolling(mw, min_periods=1).median().rolling(aw, min_periods=1).mean()

BURNS = {}
for b in FILES:
    g, ev, raw, dropped = load(b)
    BURNS[b] = dict(tc1=g['Thermocouple_1_C'], tc2=g['Thermocouple_2_C'], tc3=g['Thermocouple_3_C'],
                    sm=smooth(g['Thermocouple_1_C']), ev=ev, raw=raw, dropped=dropped,
                    dur=int(g.index.max())+1)

# ============ 2. constants measured from the logs =========================
pre_ign = {b: float(BURNS[b]['tc1'].loc[:9].min()) for b in FILES}
T_AMB   = float(np.median([v for v in pre_ign.values() if v < 100]))   # 33.25 C

EVENT_SET = {b: BURNS[b]['ev'] for b in NORMAL}
N_EVENTS  = sum(len(v) for v in EVENT_SET.values())

gaps    = np.array([g for b in NORMAL for g in np.diff(EVENT_SET[b])])
MIN_GAP = int(gaps.min())
REFRACT = MIN_GAP - 1                                  # 48 s: cannot suppress a real addition
MATCH_W = int(np.floor(((MIN_GAP-1)/2.0)/5.0)*5)       # 20 s: guarantees one-to-one matching

# single-sample outlier census (justifies the 3 s median stage)
SPIKES = {}
for b in FILES:
    s = BURNS[b]['tc1']
    dev = (s - s.rolling(3, center=True, min_periods=1).median()).abs()
    SPIKES[b] = dict(n=int((dev>15).sum()), max=float(dev.max()))

# ============ 3. descriptive: where in its thermal cycle each addition sits
def cycle_stats(burn_ids, evmap, smmap=None):
    out=[]
    for b in burn_ids:
        sm = BURNS[b]['sm'] if smmap is None else smmap[b]
        prev=0
        for t in evmap[b]:
            seg = sm.loc[prev:t]
            if len(seg) < 2: seg = sm.loc[max(0,t-1):t]
            pk_t=int(seg.idxmax()); pk_v=float(seg.max()); lo_v=float(seg.min())
            cur=float(sm.loc[t]); lag=t-pk_t; rng=pk_v-lo_v
            out.append(dict(burn=b, t=t, peak_t=pk_t, peak_v=pk_v, cycle_min=lo_v, t_add=cur,
                            lag=lag, drop=pk_v-cur,
                            slope=(pk_v-cur)/lag if lag>0 else np.nan,
                            frac=(pk_v-cur)/(pk_v-T_AMB) if pk_v>T_AMB else np.nan,
                            pos=100.0*(cur-lo_v)/rng if rng>0 else 100.0,
                            slope5=(cur-float(sm.loc[t-5]))/5 if t-5 in sm.index else np.nan))
            prev=t
    return pd.DataFrame(out)

PK = cycle_stats(NORMAL, EVENT_SET)

def desc(x):
    s=pd.Series(x).dropna()
    return dict(n=int(len(s)), median=float(s.median()), p25=float(np.percentile(s,25)),
                p75=float(np.percentile(s,75)), min=float(s.min()), max=float(s.max()),
                mean=float(s.mean()), sd=float(s.std(ddof=1)))

# ============ 4. the rule =================================================
def run_rule(b, thr, sm=None, t_amb=None, refract=REFRACT):
    """Causal. Running peak since the last trigger; fire when the smoothed signal has
       fallen thr of the way from that peak back toward the ambient reference, subject
       to a refractory interval. Uses no future samples and no addition times."""
    t_amb = T_AMB if t_amb is None else t_amb
    sm = BURNS[b]['sm'] if sm is None else sm
    v, idx = sm.values, sm.index.values
    peak, last, trig = v[0], -10**9, []
    for i in range(len(v)):
        x, tt = v[i], int(idx[i])
        if x > peak: peak = x
        den = peak - t_amb
        if den > 0 and (peak-x)/den >= thr and tt-last >= refract:
            trig.append(tt); last = tt; peak = x
    return trig

def operational_window(b, w=MATCH_W):
    """The interval over which the rule's output is scored.
    The rule advises when the NEXT layer is due; after a burn's final recorded
    addition there is no next layer and the kiln is being quenched, so alerts
    issued beyond that point cannot be acted on. Applied identically to all burns.
    Zero triggers fall before the first addition in any burn, so only the upper
    limit has any effect."""
    return BURNS[b]['ev'][-1] + w

def match(real, trig, w=MATCH_W):
    """One-to-one greedy nearest-neighbour within +/- w s; ties broken by earlier addition."""
    pairs = sorted((abs(t-r), r, t) for r in real for t in trig if abs(t-r) <= w)
    ur, ut, out = set(real), set(trig), []
    for _, r, t in pairs:
        if r in ur and t in ut:
            out.append((r,t)); ur.discard(r); ut.discard(t)
    return sorted(out)

def score(thr, w=MATCH_W, burn_ids=NORMAL, evmap=None, smmap=None, t_amb=None, refract=REFRACT, scope='burn'):
    evmap = EVENT_SET if evmap is None else evmap
    per, dts = {}, []
    R=T=M=0
    for b in burn_ids:
        real = evmap[b]
        trig = run_rule(b, thr, None if smmap is None else smmap[b], t_amb, refract)
        if scope == 'burn': trig = [x for x in trig if x <= operational_window(b, w)]
        m = match(real, trig, w)
        d = [r-t for r,t in m]                      # dt = t_addition - t_trigger
        per[b] = dict(real=len(real), trig=len(trig), matched=len(m),
                      recall=len(m)/len(real), precision=len(m)/len(trig) if trig else 0.0, dt=d)
        R+=len(real); T+=len(trig); M+=len(m); dts+=d
    rec = M/R; prec = M/T if T else 0.0
    return dict(thr=thr, w=w, real=R, trig=T, matched=M, recall=rec, precision=prec,
                f1=2*rec*prec/(rec+prec) if rec+prec else 0.0, per=per, dt=dts)

# ============ 5. threshold selection inside the fixed window ==============
SWEEP = [score(round(t/1000,3)) for t in range(20, 405, 5)]
BEST  = max(SWEEP, key=lambda s: (round(s['f1'],6), -s['thr']))
THR   = BEST['thr']
WIN   = [score(THR, w) for w in range(5, 61, 5)]
FULLLOG = score(THR, scope='full')
TAIL = {b: len([x for x in run_rule(b, THR) if x > operational_window(b)]) for b in NORMAL}

# ============ 6. randomisation null ======================================
rng = np.random.default_rng(SEED)
nl, nd, npos = [], [], []
for _ in range(2000):
    fake = {b: sorted(rng.choice(np.arange(1, BURNS[b]['dur']), size=len(EVENT_SET[b]),
                                 replace=False).tolist()) for b in NORMAL}
    f = cycle_stats(NORMAL, fake)
    nl.append(float(f['lag'].median())); nd.append(float(f['drop'].median()))
    npos.append(float(f['pos'].median()))
nl, nd, npos = map(np.array, (nl, nd, npos))

# ============ 7. burn-level bootstrap ====================================
per = BEST['per']
br = [np.mean([per[b]['recall']    for b in rng.choice(NORMAL, len(NORMAL), replace=True)]) for _ in range(5000)]
bp = [np.mean([per[b]['precision'] for b in rng.choice(NORMAL, len(NORMAL), replace=True)]) for _ in range(5000)]

# ============ 8. sensitivity =============================================
FILT = {}
for mw, aw in [(1,1),(3,3),(5,5),(7,7),(9,9),(11,11)]:
    sm = {b: smooth(BURNS[b]['tc1'], mw, aw) for b in FILES}
    pk = cycle_stats(NORMAL, EVENT_SET, sm); sc = score(THR, smmap=sm)
    FILT[f'{mw}+{aw}'] = dict(median_lag=float(pk['lag'].median()), median_drop=float(pk['drop'].median()),
                              median_pos=float(pk['pos'].median()), recall=sc['recall'],
                              precision=sc['precision'], f1=sc['f1'], trig=sc['trig'],
                              median_dt=float(np.median(sc['dt'])))
AMB = {}
for ta in [23.0, 27.5, 33.25, 40.0]:
    sc = score(THR, t_amb=ta)
    AMB[str(ta)] = dict(recall=sc['recall'], precision=sc['precision'], f1=sc['f1'], trig=sc['trig'])
REF = {}
for rf in [0, 20, 30, 40, 44, 48]:
    sc = score(THR, refract=rf)
    REF[str(rf)] = dict(recall=sc['recall'], precision=sc['precision'], f1=sc['f1'], trig=sc['trig'])
# Celsius-percentage variant (t_amb = 0)
CEL = max((score(round(t/1000,3), t_amb=0.0) for t in range(20,605,5)),
          key=lambda s: round(s['f1'],6))
cel_agree = None
{}
_a = set(); _b = set()
for b in NORMAL:
    ta_tr = run_rule(b, THR); ce_tr = run_rule(b, CEL['thr'], t_amb=0.0)
    for t in ta_tr: _a.add((b,t))
    for t in ce_tr: _b.add((b,t))
near = sum(1 for (bb,t) in _a if any(bb==cb and abs(t-ct)<=5 for (cb,ct) in _b))
cel_agree = near/len(_a)

# ============ 9. perturbation burn =======================================
p9r = BURNS[PERTURB]['ev']
p9t = [x for x in run_rule(PERTURB, THR) if x <= operational_window(PERTURB)]
p9m = match(p9r, p9t)
PK9 = cycle_stats([PERTURB], {PERTURB: p9r})

# ============ 10. channel behaviour ======================================
CH = {}
for b in FILES:
    d = BURNS[b]; h = d['dur']//2
    act = lambda s, lo, hi: float(s.loc[lo:hi-1].diff().abs().mean())
    CH[b] = dict(tc2_dead=bool((d['tc2']==0).mean()>0.5),
                 tc1=[act(d['tc1'],0,h), act(d['tc1'],h,d['dur'])],
                 tc2=[act(d['tc2'],0,h), act(d['tc2'],h,d['dur'])],
                 tc3=[act(d['tc3'],0,h), act(d['tc3'],h,d['dur'])])
def chsum(k, half):
    vals=[CH[b][k][half] for b in NORMAL if not (k=='tc2' and CH[b]['tc2_dead'])]
    return float(np.mean(vals))
CHS = {k: dict(first=chsum(k,0), second=chsum(k,1),
               ratio=chsum(k,1)/chsum(k,0)) for k in ['tc1','tc2','tc3']}

# ============ output =====================================================
res = dict(
 config=dict(med_w=MED_W, mean_w=MEAN_W, dedup_s=DEDUP_S, t_amb=T_AMB, refract=REFRACT,
             match_w=MATCH_W, thr=THR, seed=SEED, pre_ignition=pre_ign, spikes=SPIKES,
             spike_total=sum(v['n'] for v in SPIKES.values())),
 burns={str(b): dict(dur_s=BURNS[b]['dur'], dur_min=round(BURNS[b]['dur']/60,1),
                     raw_marks=len(BURNS[b]['raw']), events=len(BURNS[b]['ev']),
                     dropped=BURNS[b]['dropped'], first_tc1=float(BURNS[b]['tc1'].iloc[0]),
                     max_tc1=float(BURNS[b]['tc1'].max()),
                     first_add=BURNS[b]['ev'][0], last_add=BURNS[b]['ev'][-1],
                     ev=BURNS[b]['ev']) for b in FILES},
 event_set=dict(n=N_EVENTS, raw_all=sum(len(BURNS[b]['raw']) for b in FILES),
                raw_normal=sum(len(BURNS[b]['raw']) for b in NORMAL),
                perturb=len(BURNS[PERTURB]['ev'])),
 cycle=dict(lag=desc(PK['lag']), drop=desc(PK['drop']), slope=desc(PK['slope']),
            frac=desc(PK['frac']), pos=desc(PK['pos']), slope5=desc(PK['slope5']),
            n_neg_drop=int((PK['drop']<0).sum()), n_falling5=int((PK['slope5']<0).sum()),
            per_burn_pos={str(b): float(PK[PK.burn==b]['pos'].median()) for b in NORMAL},
            per_burn_lag={str(b): float(PK[PK.burn==b]['lag'].median()) for b in NORMAL},
            per_burn_drop={str(b): float(PK[PK.burn==b]['drop'].median()) for b in NORMAL}),
 gaps=dict(**desc(gaps), min_gap=MIN_GAP, n_below_2w=int((gaps<2*MATCH_W).sum())),
 sweep=[dict(thr=s['thr'], recall=s['recall'], precision=s['precision'], f1=s['f1'],
             trig=s['trig'], matched=s['matched']) for s in SWEEP],
 best=dict(thr=THR, recall=BEST['recall'], precision=BEST['precision'], f1=BEST['f1'],
           real=BEST['real'], trig=BEST['trig'], matched=BEST['matched']),
 per_burn={str(b): dict(real=per[b]['real'], trig=per[b]['trig'], matched=per[b]['matched'],
                        recall=per[b]['recall'], precision=per[b]['precision'],
                        f1=2*per[b]['recall']*per[b]['precision']/(per[b]['recall']+per[b]['precision'])
                           if per[b]['recall']+per[b]['precision'] else 0.0,
                        mean_abs_dt=float(np.mean(np.abs(per[b]['dt']))),
                        median_abs_dt=float(np.median(np.abs(per[b]['dt']))),
                        max_abs_dt=int(np.max(np.abs(per[b]['dt']))),
                        median_dt=float(np.median(per[b]['dt']))) for b in NORMAL},
 win_sweep=[dict(w=s['w'], recall=s['recall'], precision=s['precision'], f1=s['f1']) for s in WIN],
 signed=dict(n=len(BEST['dt']), median=float(np.median(BEST['dt'])),
             p25=float(np.percentile(BEST['dt'],25)), p75=float(np.percentile(BEST['dt'],75)),
             after=int(sum(1 for x in BEST['dt'] if x<0)),   # dt<0 -> trigger AFTER addition
             before=int(sum(1 for x in BEST['dt'] if x>0)),
             same=int(sum(1 for x in BEST['dt'] if x==0)),
             median_abs=float(np.median(np.abs(BEST['dt'])))),
 null=dict(reps=len(nl), lag=dict(mean=float(nl.mean()), lo=float(nl.min()), hi=float(nl.max())),
           drop=dict(mean=float(nd.mean()), lo=float(nd.min()), hi=float(nd.max())),
           pos=dict(mean=float(npos.mean()), lo=float(npos.min()), hi=float(npos.max())),
           p_lag=float((nl<=PK['lag'].median()).mean()),
           p_drop=float((nd<=PK['drop'].median()).mean()),
           p_pos=float((npos>=PK['pos'].median()).mean())),
 macro=dict(recall=float(np.mean([per[b]['recall'] for b in NORMAL])),
            precision=float(np.mean([per[b]['precision'] for b in NORMAL])),
            recall_ci=[float(np.percentile(br,2.5)), float(np.percentile(br,97.5))],
            precision_ci=[float(np.percentile(bp,2.5)), float(np.percentile(bp,97.5))]),
 filt=FILT, amb=AMB, refr=REF,
 full_log=dict(recall=FULLLOG['recall'], precision=FULLLOG['precision'], f1=FULLLOG['f1'],
               trig=FULLLOG['trig'], matched=FULLLOG['matched'],
               tail_triggers=int(sum(TAIL.values())), tail_per_burn=TAIL),
 celsius=dict(thr=CEL['thr'], recall=CEL['recall'], precision=CEL['precision'], f1=CEL['f1'],
              trig=CEL['trig'], agree_5s=cel_agree),
 perturb=dict(real=p9r, trig=p9t, matched=[[int(r),int(t)] for r,t in p9m], n_matched=len(p9m),
              dt=[int(r-t) for r,t in p9m], n_trig=len(p9t),
              recall=len(p9m)/len(p9r), precision=len(p9m)/len(p9t) if p9t else 0.0,
              pos=float(PK9['pos'].median()), lag=float(PK9['lag'].median()),
              drop=float(PK9['drop'].median()), gaps=[int(x) for x in np.diff(p9r)]),
 channels={str(k): v for k,v in CH.items()}, channel_summary=CHS,
)
json.dump(res, open(os.path.join(OUTD, 'results.json'),'w'), indent=1, default=float)
PK.to_csv(os.path.join(OUTD, 'peak_events.csv'), index=False)
print(json.dumps({k: res[k] for k in ['config','event_set','best','gaps','signed','macro','celsius']},
                 indent=1, default=float)[:2600])
print("\ncycle:", json.dumps(res['cycle'], indent=1, default=float)[:1200])
print("\nperturb:", json.dumps(res['perturb'], default=float))


# ============ figures ====================================================
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
REFR_DENSE=[(k, score(THR, refract=k)) for k in range(0,49,4)]
R = json.load(open(os.path.join(OUTD, 'results.json')))


S1,S2,S3 = '#2a78d6','#eb6834','#1baf7a'          # validated categorical slots 1-3
INK,INK2,GRID = '#0b0b0b','#52514e','#d9d8d4'
plt.rcParams.update({'font.size':7.4,'font.family':'DejaVu Sans','axes.edgecolor':INK2,
    'axes.linewidth':0.6,'axes.labelcolor':INK,'text.color':INK,'xtick.color':INK2,
    'ytick.color':INK2,'xtick.labelsize':6.8,'ytick.labelsize':6.8,'legend.fontsize':6.8,
    'axes.grid':True,'grid.color':GRID,'grid.linewidth':0.5,'grid.alpha':0.9,
    'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':300,
    'savefig.dpi':300,'savefig.bbox':'tight','savefig.pad_inches':0.02,
    'legend.frameon':False})
def save(fig,name):
    fig.savefig(os.path.join(FIGD, name + '.png')); plt.close(fig)
    print('  figures/' + name + '.png')

# ---- Fig 2: calibration ---------------------------------------------------
ref=np.array([6.0,92.0]); tc={'TC1':[5.75,92.50],'TC2':[6.00,92.25],'TC3':[5.25,92.75]}
fig,ax=plt.subplots(1,2,figsize=(6.6,2.25))
ax[0].plot([0,100],[0,100],color=INK2,lw=0.8,ls=(0,(4,3)),label='y = x',zorder=1)
for (k,v),c,m in zip(tc.items(),[S1,S2,S3],['o','s','^']):
    ax[0].plot(ref,v,m,ms=5,color=c,mec='white',mew=0.8,ls='none',label=k,zorder=3)
ax[0].set(xlabel='Reference thermometer (°C)',ylabel='Thermocouple (°C)',xlim=(0,100),ylim=(0,100))
ax[0].legend(loc='upper left'); ax[0].set_title('(a) agreement',loc='left',fontsize=7.4)
w=0.26; x=np.arange(2)
for i,((k,v),c) in enumerate(zip(tc.items(),[S1,S2,S3])):
    ax[1].bar(x+(i-1)*w,np.array(v)-ref,w*0.88,color=c,label=k,zorder=3)
ax[1].axhline(0,color=INK2,lw=0.7); ax[1].set_xticks(x); ax[1].set_xticklabels(['6.0 °C point','92.0 °C point'])
ax[1].set(ylabel='Deviation from reference (°C)',ylim=(-1.1,1.1))
ax[1].set_title('(b) deviation',loc='left',fontsize=7.4); ax[1].legend(ncol=3,loc='lower center')
save(fig,'unused_calibration_scatter_dropped_from_v11')

# ---- Fig 3: full profile, all channels ------------------------------------
EX=3
d=BURNS[EX]; t=d['tc1'].index.values/60.0
fig,ax=plt.subplots(figsize=(6.6,2.5))
for s,c,lab,lw in [(d['tc1'],S1,'TC1 (top, 36 cm)',0.9),(d['tc2'],S2,'TC2 (middle, 22 cm)',0.8),
                   (d['tc3'],S3,'TC3 (base, 8 cm)',0.8)]:
    ax.plot(t,s.values,color=c,lw=lw,label=lab)
for i,e in enumerate(d['ev']):
    ax.axvline(e/60,color=INK,lw=0.7,ls=(0,(2.5,2)),alpha=0.75,zorder=5,
               label='biomass addition' if i==0 else None)
ax.set(xlabel='Time since start of logging (min)',ylabel='Temperature (°C)',xlim=(0,t.max()))
ax.legend(ncol=4,loc='upper center',bbox_to_anchor=(0.5,1.16))
save(fig,'Figure_2_burn3_profile')

# ---- Fig 4: raw vs smoothed ----------------------------------------------
fig,ax=plt.subplots(figsize=(6.6,2.35))
ax.plot(t,d['tc1'].values,color=GRID,lw=0.7,label='TC1 raw (1 Hz)')
ax.plot(t,d['sm'].values,color=S1,lw=1.0,label=f'TC1 causally smoothed ({MED_W} s median → {MEAN_W} s mean)')
for i,e in enumerate(d['ev']):
    ax.axvline(e/60,color=INK,lw=0.7,ls=(0,(2.5,2)),alpha=0.75,zorder=5,label='biomass addition' if i==0 else None)
ax.set(xlabel='Time since start of logging (min)',ylabel='Temperature (°C)',xlim=(0,t.max()))
ax.legend(ncol=3,loc='upper center',bbox_to_anchor=(0.5,1.17))
save(fig,'Figure_3_raw_vs_smoothed')

# ---- Fig 5: event-aligned overlay ----------------------------------------
PRE,POST=60,40
fig,ax=plt.subplots(figsize=(6.6,2.5))
M=[]
for b in NORMAL:
    sm=BURNS[b]['sm']
    for e in EVENT_SET[b]:
        seg=sm.reindex(range(e-PRE,e+POST+1))
        if seg.isna().any(): 
            seg=seg.interpolate(limit_direction='both')
        rel=seg.values-sm.loc[e]; M.append(rel)
        ax.plot(range(-PRE,POST+1),rel,color=S1,lw=0.4,alpha=0.16,zorder=1)
M=np.vstack(M)
ax.plot(range(-PRE,POST+1),np.nanmedian(M,axis=0),color=S2,lw=1.8,zorder=3,
        label=f'median of all {M.shape[0]} additions')
ax.axvline(0,color=INK,lw=0.8,zorder=2,label='recorded addition (t = 0)')
ax.axhline(0,color=INK2,lw=0.5,zorder=0)
ax.set(xlabel='Time relative to recorded biomass addition (s)',
       ylabel='TC1 relative to its value\nat the addition (°C)',xlim=(-PRE,POST))
ax.legend(loc='lower left')
save(fig,'Figure_4_event_aligned')

# ---- Fig 6: four-panel descriptive + design justification ----------------
fig,ax=plt.subplots(2,2,figsize=(6.6,4.3))
a=ax[0,0]
a.hist(PK['pos'],bins=np.arange(0,105,5),color=S1,zorder=3)
a.axvline(PK['pos'].median(),color=S2,lw=1.4,zorder=4,
          label=f"observed median {PK['pos'].median():.0f}%")
a.axvline(R['null']['pos']['mean'],color=INK2,lw=1.2,ls=(0,(3,2)),zorder=4,
          label=f"random timing {R['null']['pos']['mean']:.0f}%")
a.set(xlabel='Position of addition within its own thermal cycle (%)',ylabel='Additions')
a.set_title('(a) additions sit near the cycle top',loc='left',fontsize=7.4); a.legend()
a=ax[0,1]
a.hist(PK['lag'],bins=np.arange(0,195,10),color=S1,zorder=3)
a.axvline(PK['lag'].median(),color=S2,lw=1.4,zorder=4,label=f"median {PK['lag'].median():.0f} s")
a.set(xlabel='Lag from cycle peak to addition (s)',ylabel='Additions')
a.set_title('(b) peak-to-addition lag',loc='left',fontsize=7.4); a.legend()
a=ax[1,0]
a.hist(PK['drop'],bins=np.arange(0,240,12),color=S1,zorder=3)
a.axvline(PK['drop'].median(),color=S2,lw=1.4,zorder=4,label=f"median {PK['drop'].median():.0f} °C")
a.set(xlabel='TC1 decline at addition (°C below cycle peak)',ylabel='Additions')
a.set_title('(c) decline at addition',loc='left',fontsize=7.4); a.legend()
a=ax[1,1]
rf=[k for k,_ in REFR_DENSE]
a.plot(rf,[100*v['recall'] for _,v in REFR_DENSE],'-',color=S1,lw=1.5,label='recall',zorder=3)
a.plot(rf,[100*v['precision'] for _,v in REFR_DENSE],'-',color=S2,lw=1.5,label='precision',zorder=3)
a.plot(REFRACT,100*R['best']['recall'],'s',color=S1,ms=5,mec='white',mew=0.8,zorder=5)
a.plot(REFRACT,100*R['best']['precision'],'o',color=S2,ms=5,mec='white',mew=0.8,zorder=5)
a.axvline(REFRACT,color=INK2,lw=0.9,ls=(0,(3,2)),zorder=0)
a.annotate(f'adopted {REFRACT} s\n(min observed gap − 1 s)',(REFRACT,52),ha='right',va='center',
           fontsize=6.2,color=INK2,xytext=(-4,0),textcoords='offset points')
a.set(xlabel='Refractory interval (s)',ylabel='Per cent',ylim=(35,103),xlim=(-1,52))
a.set_title('(d) the refractory sets precision',loc='left',fontsize=7.4)
a.legend(loc='lower left',ncol=2)
fig.tight_layout(pad=0.5)
save(fig,'Figure_5_distributions_and_refractory')

# ---- Figs 7-9 + 10: validation plots ------------------------------------
def valplot(b,name,perturb=False):
    d=BURNS[b]; sm=d['sm']; tt=sm.index.values/60.0
    real=d['ev']; trig=[x for x in run_rule(b,THR) if x<=operational_window(b)]
    m=dict((r,t) for r,t in match(real,trig))
    fig,ax=plt.subplots(figsize=(6.6,2.35))
    ax.plot(tt,sm.values,color=INK2,lw=0.85,zorder=2,label='TC1 (causally smoothed)')
    for i,e in enumerate(real):
        ax.axvspan((e-MATCH_W)/60,(e+MATCH_W)/60,color=S3,alpha=0.16,lw=0,zorder=0,
                   label=f'±{MATCH_W} s match window' if i==0 else None)
        ax.axvline(e/60,color=S3,lw=1.0,zorder=3,label='recorded addition' if i==0 else None)
    for i,e in enumerate(trig):
        ax.axvline(e/60,color=S2,lw=1.0,ls=(0,(3,2)),zorder=4,label='rule trigger' if i==0 else None)
    rec=100*len(m)/len(real); pre=100*len(m)/len(trig) if trig else 0
    ax.set(xlabel='Time since start of logging (min)',ylabel='Temperature (°C)',xlim=(0,tt.max()))
    ax.set_title(f'Burn {b}{"  (timing-perturbation)" if perturb else ""}   '
                 f'{len(m)}/{len(real)} additions matched   recall {rec:.1f}%   '
                 f'precision {pre:.1f}%  ({len(m)}/{len(trig)})',loc='left',fontsize=7.2)
    ax.legend(ncol=4,loc='upper center',bbox_to_anchor=(0.5,-0.30))
    save(fig,name)
valplot(9,'Figure_7_perturbation_burn9',perturb=True)
print('done')

# ---- combined 3-panel validation figure ---------------------------------
fig,axs=plt.subplots(3,1,figsize=(6.6,5.25))
for ax,b,tag in zip(axs,[3,5,6],['(a)','(b)','(c)']):
    d=BURNS[b]; sm=d['sm']; tt=sm.index.values/60.0
    real=d['ev']; trig=[x for x in run_rule(b,THR) if x<=operational_window(b)]
    m=match(real,trig)
    ax.plot(tt,sm.values,color=INK2,lw=0.8,zorder=2,label='TC1 (causally smoothed)')
    for i,e in enumerate(real):
        ax.axvspan((e-MATCH_W)/60,(e+MATCH_W)/60,color=S3,alpha=0.17,lw=0,zorder=0,
                   label=f'±{MATCH_W} s match window' if i==0 else None)
        ax.axvline(e/60,color=S3,lw=1.0,zorder=3,label='recorded addition' if i==0 else None)
    for i,e in enumerate(trig):
        ax.axvline(e/60,color=S2,lw=1.0,ls=(0,(3,2)),zorder=4,label='rule trigger' if i==0 else None)
    rec=100*len(m)/len(real); pre=100*len(m)/len(trig)
    ax.set(ylabel='Temperature (°C)',xlim=(0,tt.max()),ylim=(0,760))
    ax.set_title(f'{tag} Burn {b}  —  {len(m)} of {len(real)} additions matched '
                 f'(recall {rec:.1f}%), {len(m)} of {len(trig)} triggers matched '
                 f'(precision {pre:.1f}%)',loc='left',fontsize=7.2)
    if ax is axs[-1]: ax.set_xlabel('Time since start of logging (min)')
axs[0].legend(ncol=4,loc='upper center',bbox_to_anchor=(0.5,1.55))
fig.tight_layout(pad=0.45)
save(fig,'Figure_6_validation_burns_3_5_6')
