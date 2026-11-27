# -*- coding: utf-8 -*-
"""Revision analyses: organ failure by 1, 6, 12 and 24 h; phi grid and bootstrap power (B = 2000); complete cases;
local-ward quantification of score approximations; ICU observation window; number screened; common organ-support
end point; bootstrap AUC CIs."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paths as P
import sys, os
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f_common import RES, save, wilson, n_per_arm, power_two_prop
sys.stdout.reconfigure(encoding='utf-8')
DATA = P.DATA
B_N = 2000
rng = np.random.default_rng(20261127)
RRR0 = 0.25
MAIN = {'SIRS>=2 (Auxora)': 'SIRS ≥2', 'BISAP>=3': 'BISAP ≥3', 'BISAP>=3 (4-item, lower bound)': 'BISAP ≥3', 'APACHE II>=8': 'APACHE II ≥8', 'Glasgow>=3 (7-item)': 'Glasgow ≥3', 'APACHE>=8 or Glasgow>=3 or CRP>150 (PYTRHON/APEC)': 'PYTHON/APEC rule', 'APACHE>=7 or Marshall>=2 (COX-2 Gut 2025)': 'COX-2 trial rule', 'All-comers (GOULASH)': 'All-comers'}
CC = {'SIRS ≥2': ['cc_SIRS'], 'BISAP ≥3': ['cc_BISAP'], 'APACHE II ≥8': ['cc_APACHE2'], 'Glasgow ≥3': ['cc_Glasgow7'], 'PYTHON/APEC rule': ['cc_APACHE2', 'cc_Glasgow7'], 'COX-2 trial rule': ['cc_APACHE2'], 'All-comers': []}
SCORES = {'APACHE II': ('APACHE2', 'cc_APACHE2'), 'BISAP': ('BISAP4', 'cc_BISAP'), 'Glasgow': ('Glasgow7', 'cc_Glasgow7'), 'SIRS': ('SIRS', 'cc_SIRS')}

def load(db):
    x = pd.read_csv(f'{DATA}/r1_pt_{db}.csv.gz', index_col=0)
    x = x.rename(columns={'cc_BISAP4': 'cc_BISAP', 'BISAP': 'BISAP4'})
    rules = {MAIN[c[2:]]: x[c].astype(bool).values for c in x.columns if c.startswith('R|') and c[2:] in MAIN}
    return (x, rules)
L, RL = load('local')
MI, RMI = load('mimic_icu')
EI, REI = load('eicu')
MH, RMH = load('mimic_hosp')
ICU = {'MIMIC-IV ICU': (MI, RMI), 'eICU': (EI, REI)}
ALL = {'Local ward': (L, RL), **ICU}

def share(r, y, of0):
    tp = r & y
    k, n = (int((tp & of0).sum()), int(tp.sum()))
    lo, hi = wilson(k, n)
    return (k, n, k / n if n else np.nan, lo, hi)
rows = []
for coh, (x, R) in ICU.items():
    y = x.y.astype(bool).values
    for rn, r in R.items():
        for h in (1, 6, 12, 24):
            k, n, p, lo, hi = share(r, y, x[f'OF0_h{h}'].astype(bool).values)
            rows.append(dict(cohort=coh, rule=rn, boundary_h=h, n_events_OF=k, n_events=n, share=p, lo=lo, hi=hi))
    for h in (1, 6, 12, 24):
        rows.append(dict(cohort=coh, rule='(patients with OF, whole cohort)', boundary_h=h, n_events_OF=int(x[f'OF0_h{h}'].sum()), n_events=len(x), share=x[f'OF0_h{h}'].mean()))
A1 = pd.DataFrame(rows)
save(A1, 'f70_A1_boundaries.csv')
PHI = np.round(np.arange(0, 1.001, 0.1), 1)
g, bt = ([], [])
for coh, (x, R) in ALL.items():
    y = x.y.astype(bool).values
    bounds = {'t0': x.OF0_h1.astype(bool).values}
    if coh != 'Local ward':
        bounds['24h'] = x.OF0_h24.astype(bool).values
    for rn, r in R.items():
        ppv = (r & y).sum() / r.sum()
        nd = n_per_arm(ppv, RRR0)
        for bn, of0 in bounds.items():
            s = share(r, y, of0)[2]
            for phi in PHI:
                rt = RRR0 * (1 - s * (1 - phi))
                g.append(dict(cohort=coh, rule=rn, bound=bn, s=s, PPV=ppv, N_design=nd, phi=phi, RRR_true=rt, power=power_two_prop(ppv, rt, nd), N_ratio=n_per_arm(ppv, rt) / nd if rt > 0 else np.nan))
            n = len(y)
            res = {0.0: [], 0.5: []}
            for _ in range(B_N):
                i = rng.integers(0, n, n)
                rb, yb, ob = (r[i], y[i], of0[i])
                tp = rb & yb
                if tp.sum() == 0:
                    continue
                pb, sb = (tp.sum() / rb.sum(), (tp & ob).sum() / tp.sum())
                for phi in res:
                    res[phi].append(power_two_prop(pb, RRR0 * (1 - sb * (1 - phi)), nd))
            for phi, v in res.items():
                v = np.array(v)
                bt.append(dict(cohort=coh, rule=rn, bound=bn, phi=phi, power_point=power_two_prop(ppv, RRR0 * (1 - s * (1 - phi)), nd), power_lo=np.percentile(v, 2.5), power_hi=np.percentile(v, 97.5), B=len(v)))
G = pd.DataFrame(g)
save(G, 'f70_A2_phi_grid.csv')
BT = pd.DataFrame(bt)
save(BT, 'f70_A2_power_bootstrap.csv')
thr = []
for (coh, rn, bn), d_ in G.groupby(['cohort', 'rule', 'bound']):
    row = dict(cohort=coh, rule=rn, bound=bn)
    for t in (0.5, 0.7):
        ok = d_[d_.power >= t]
        row[f'phi_for_power_ge{int(t * 100)}'] = ok.phi.min() if len(ok) else np.nan
    thr.append(row)
save(pd.DataFrame(thr), 'f70_A2_phi_threshold.csv')
rows, auc_cc = ([], [])
for coh, (x, R) in ALL.items():
    y = x.y.astype(bool).values
    for rn, r in R.items():
        cols = [c if c in x else c for c in CC[rn]]
        m = np.logical_and.reduce([x[c].astype(bool).values for c in cols]) if cols else np.ones(len(x), bool)
        for lab, mask in (('all', np.ones(len(x), bool)), ('complete case', m)):
            rr, yy = (r[mask], y[mask])
            d = dict(cohort=coh, rule=rn, analysis=lab, N=int(mask.sum()), n_flag=int(rr.sum()), pct_flag=rr.mean(), PPV=(rr & yy).sum() / rr.sum() if rr.sum() else np.nan)
            d['s_t0'] = share(rr, yy, x.OF0_h1.astype(bool).values[mask])[2]
            if coh != 'Local ward':
                d['s_24h'] = share(rr, yy, x.OF0_h24.astype(bool).values[mask])[2]
            rows.append(d)
    for sn, (col, ccol) in SCORES.items():
        if col not in x:
            continue
        m = x[ccol].astype(bool).values
        if coh == 'Local ward':
            sub, yy = (~x.OF0_h1.astype(bool).values, y)
        else:
            sub, yy = (~x.OF0_h24.astype(bool).values, x.y_new.astype(bool).values)
        for lab, mask in (('all', np.ones(len(x), bool)), ('complete case', m)):
            mm = mask & sub
            auc_cc.append(dict(cohort=coh, score=sn, analysis=lab, N=int(mm.sum()), events=int(yy[mm].sum()), AUC_noOF=roc_auc_score(yy[mm], x[col].values[mm]) if 0 < yy[mm].sum() < mm.sum() else np.nan, AUC_all=roc_auc_score(y[mask], x[col].values[mask])))
save(pd.DataFrame(rows), 'f70_A3_complete_case.csv')
save(pd.DataFrame(auc_cc), 'f70_A3_complete_case_auc.csv')
y = L.y.astype(bool).values
of0 = L.OF0_h1.astype(bool).values
cmp_ = {'BISAP ≥3 (5 items)': L.BISAP4.values >= 3, 'BISAP ≥3 (4 items, no pleural effusion)': L.BISAP_no_peff.values >= 3, 'PYTHON/APEC rule (with CRP)': RL['PYTHON/APEC rule'], 'PYTHON/APEC rule (without CRP)': L['R|PYTHON/APEC without CRP'].astype(bool).values}
rows = []
for nm, r in cmp_.items():
    k, n, p, lo, hi = share(r, y, of0)
    rows.append(dict(rule=nm, n_flag=int(r.sum()), pct_flag=r.mean(), n_events=n, sensitivity=n / y.sum(), PPV=n / r.sum(), s_t0=p, s_lo=lo, s_hi=hi, N_per_arm=n_per_arm(n / r.sum(), RRR0)))
save(pd.DataFrame(rows), 'f70_A4_local_approximations.csv')
rows = []
for coh, (x, R) in ICU.items():
    y = x.y.astype(bool).values
    fd = x.first_OF_h.clip(lower=0) // 24
    short = (x.icu_out_h < (fd + 2) * 24).fillna(False).values
    anyof = x.anyOF14.astype(bool).values
    po = x.pers_organ.astype(bool).values
    dth = x.death.astype(bool).values
    unobs = anyof & ~po & ~dth & short
    death_only = y & ~po
    early_death = death_only & (x.death_h - x.first_OF_h < 72).fillna(False).values
    rows += [dict(cohort=coh, item='any OF in 14 d', n=int(anyof.sum()), denom=len(x)), dict(cohort=coh, item='non-event OF, discharged alive before day 3 of OF', n=int(unobs.sum()), denom=int(anyof.sum())), dict(cohort=coh, item='events via death only', n=int(death_only.sum()), denom=int(y.sum())), dict(cohort=coh, item='events via death only, death <72 h after first OF', n=int(early_death.sum()), denom=int(y.sum()))]
    for lab, keep, yy in (('main', np.ones(len(x), bool), y), ('exclude unobservable non-events', ~unobs, y), ('death-only events reclassified as non-events', np.ones(len(x), bool), y & po), ('exclude unobservable + early-death-only', ~unobs & ~early_death, y)):
        for rn in ('All-comers', 'APACHE II ≥8', 'SIRS ≥2', 'BISAP ≥3', 'Glasgow ≥3', 'PYTHON/APEC rule', 'COX-2 trial rule'):
            r = R[rn][keep]
            rows.append(dict(cohort=coh, item=f'sens|{lab}|{rn}', n=int((r & yy[keep]).sum()), denom=int(keep.sum()), s_t0=share(r, yy[keep], x.OF0_h1.astype(bool).values[keep])[2], s_24h=share(r, yy[keep], x.OF0_h24.astype(bool).values[keep])[2]))
save(pd.DataFrame(rows), 'f70_A5_icu_observation.csv')
rows = []
for coh, (x, R) in ALL.items():
    y = x.y.astype(bool).values
    N = len(x)
    bounds = {'t0': x.OF0_h1.astype(bool).values}
    if coh != 'Local ward':
        bounds['24h'] = x.OF0_h24.astype(bool).values
    for rn, r in R.items():
        ppv = (r & y).sum() / r.sum()
        n1 = n_per_arm(ppv, RRR0)
        d = dict(cohort=coh, rule=rn, pct_flag=r.mean(), PPV=ppv, n_arm_unrestricted=n1, screened_unrestricted=np.ceil(2 * n1 / r.mean()))
        for bn, of0 in bounds.items():
            rr = r & ~of0
            p2 = (rr & y).sum() / rr.sum()
            n2 = n_per_arm(p2, RRR0)
            d.update({f'pct_eligible_restricted_{bn}': rr.mean(), f'PPV_restricted_{bn}': p2, f'n_arm_restricted_{bn}': n2, f'screened_restricted_{bn}': np.ceil(2 * n2 / rr.mean()), f'screen_ratio_{bn}': 2 * n2 / rr.mean() / (2 * n1 / r.mean())})
        rows.append(d)
save(pd.DataFrame(rows), 'f70_A6_screening.csv')
rows = []
for coh, (x, R) in {'MIMIC-IV hospital': (MH, RMH), **ICU}.items():
    yp = (x.y if coh == 'MIMIC-IV hospital' else x.y_proxy).astype(bool).values
    Rr = R if coh != 'MIMIC-IV hospital' else {'All-comers': RMH['All-comers']}
    for rn, r in Rr.items():
        d = dict(cohort=coh, rule=rn, endpoint='organ-support', events=int((r & yp).sum()), PPV=(r & yp).sum() / r.sum())
        k, n, d['s_t0'], d['s_t0_lo'], d['s_t0_hi'] = share(r, yp, x.OF0_h1.astype(bool).values)
        k, n, d['s_24h'], d['s_24h_lo'], d['s_24h_hi'] = share(r, yp, x.OF0_h24.astype(bool).values)
        rows.append(d)
save(pd.DataFrame(rows), 'f70_A7_harmonised_endpoint.csv')
rows = []
for coh, (x, R) in ALL.items():
    for sn, (col, _) in SCORES.items():
        if col not in x:
            continue
        for lab in ('all', 'noOF'):
            if lab == 'all':
                yy, ss = (x.y.astype(bool).values, x[col].values)
            elif coh == 'Local ward':
                m = ~x.OF0_h1.astype(bool).values
                yy, ss = (x.y.astype(bool).values[m], x[col].values[m])
            else:
                m = ~x.OF0_h24.astype(bool).values
                yy, ss = (x.y_new.astype(bool).values[m], x[col].values[m])
            ok = ~np.isnan(ss)
            yy, ss = (yy[ok], ss[ok])
            pt = roc_auc_score(yy, ss)
            v = []
            for _ in range(B_N):
                i = rng.integers(0, len(yy), len(yy))
                if 0 < yy[i].sum() < len(i):
                    v.append(roc_auc_score(yy[i], ss[i]))
            rows.append(dict(cohort=coh, score=sn, population=lab, N=len(yy), events=int(yy.sum()), AUC=pt, boot_lo=np.percentile(v, 2.5), boot_hi=np.percentile(v, 97.5), B=len(v)))
save(pd.DataFrame(rows), 'f70_A9_auc_bootstrap.csv')
pd.set_option('display.width', 250)
pd.set_option('display.max_rows', 500)
for f in ('A1_boundaries', 'A2_phi_threshold', 'A2_power_bootstrap', 'A3_complete_case', 'A3_complete_case_auc', 'A4_local_approximations', 'A5_icu_observation', 'A6_screening', 'A7_harmonised_endpoint', 'A9_auc_bootstrap'):
    print(f'\n==== {f}')
    print(pd.read_csv(os.path.join(RES, f'f70_{f}.csv')).round(3).to_string(index=False))
