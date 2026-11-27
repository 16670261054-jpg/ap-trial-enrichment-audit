# -*- coding: utf-8 -*-
"""Modified Marshall organ failure in the ICU cohorts: per-ICU-day assessment from 6 h before ICU admission to day 14;
persistent organ failure = same organ on >=3 consecutive ICU days, or in-hospital death after any organ failure;
organ failure at enrollment by 1 h (t0) and by 24 h after ICU admission."""
import numpy as np, pandas as pd
OBS_H = 14 * 24
PRE_H = -6
T0_HI, RULE_HI = (1, 24)

def pf_events(pao2, fio2, idc='id'):
    p = pao2.dropna(subset=['value']).sort_values('h')
    f = fio2.dropna(subset=['value']).copy()
    f['value'] = np.where(f.value > 1, f.value / 100, f.value)
    f = f[f.value.between(0.21, 1.0)].sort_values('h').rename(columns={'value': 'fio2'})
    m = pd.merge_asof(p, f, on='h', by=idc, direction='backward', tolerance=4)
    m['imp'] = m.fio2.isna()
    m['fio2'] = m.fio2.fillna(0.21)
    m = m[(m.value > 0) & (m.value / m.fio2 <= 300)]
    return pd.DataFrame({'id': m[idc], 'organ': 'resp', 'h0': m.h, 'h1': m.h, 'imp': m.imp})

def _longest_run(days):
    days = np.unique(days)
    best = run = 1
    for a, b in zip(days[:-1], days[1:]):
        run = run + 1 if b == a + 1 else 1
        best = max(best, run)
    return best if len(days) else 0

def summarise(ev, ids, death):
    ev = ev[(ev.h1 >= PRE_H) & (ev.h0 < OBS_H)].copy()
    out = pd.DataFrame(index=pd.Index(sorted(ids), name='id'))
    for nm, hi in (('OF0_t0', T0_HI), ('OF0_rule', RULE_HI)):
        hit = ev[(ev.h0 <= hi) & (ev.h1 >= PRE_H)].id.unique()
        out[nm] = out.index.isin(hit)
    d0 = (ev.h0.clip(lower=0) // 24).astype(int).values
    d1 = (ev.h1.clip(lower=0, upper=OBS_H - 1e-06) // 24).astype(int).values
    long = pd.DataFrame({'id': np.repeat(ev.id.values, d1 - d0 + 1), 'organ': np.repeat(ev.organ.values, d1 - d0 + 1), 'day': np.concatenate([np.arange(a, b + 1) for a, b in zip(d0, d1)]) if len(ev) else []})
    runs = long.groupby(['id', 'organ']).day.agg(_longest_run).unstack()
    for o in ('resp', 'cv', 'renal'):
        r = runs[o] if o in runs else pd.Series(dtype=float)
        out['pers_' + o] = (r.reindex(out.index).fillna(0) >= 3).values
    out['anyOF14'] = out.index.isin(long.id.unique())
    dth = pd.Series(death, index=out.index).astype(bool) if not isinstance(death, pd.Series) else death.reindex(out.index).fillna(False).astype(bool)
    out['persOF'] = out[['pers_resp', 'pers_cv', 'pers_renal']].any(axis=1) | dth & out.anyOF14
    out['death_with_OF'] = (dth & out.anyOF14).values
    return out
