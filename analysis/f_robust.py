# -*- coding: utf-8 -*-
"""Robustness of the ICU Marshall end point: contribution of physiology vs organ support, alternative persistence rules
(>=2 days; >=3 days with one unmeasured day bridged), and removal of PaO2/FiO2 records with FiO2 taken as 0.21."""
import numpy as np, pandas as pd
from f_marshall import summarise, OBS_H, PRE_H, T0_HI, RULE_HI
ORG = ('resp', 'cv', 'renal')

def _day_long(ev):
    ev = ev[(ev.h1 >= PRE_H) & (ev.h0 < OBS_H)]
    if ev.empty:
        return pd.DataFrame(columns=['id', 'organ', 'day'])
    d0 = (ev.h0.clip(lower=0) // 24).astype(int).values
    d1 = (ev.h1.clip(lower=0, upper=OBS_H - 1e-06) // 24).astype(int).values
    return pd.DataFrame({'id': np.repeat(ev.id.values, d1 - d0 + 1), 'organ': np.repeat(ev.organ.values, d1 - d0 + 1), 'day': np.concatenate([np.arange(a, b + 1) for a, b in zip(d0, d1)])}).drop_duplicates()

def _run(days, k):
    days = sorted(set(days))
    best = run = 0
    prev = None
    for x in days:
        run = run + 1 if prev is not None and x == prev + 1 else 1
        best = max(best, run)
        prev = x
    return best >= k

def _pers(long, ids, death, k=3, bridge=None):
    hit = {o: set() for o in ORG}
    for (i, o), g in long.groupby(['id', 'organ']):
        days = set(g.day)
        if bridge is not None and o in ('resp', 'renal'):
            gap = bridge.get((i, o), set())
            days |= {x for x in gap if x - 1 in days and x + 1 in days}
        if _run(days, k):
            hit[o].add(i)
    ids = pd.Index(sorted(ids))
    anyof = ids.isin(long.id.unique())
    pers = np.logical_or.reduce([ids.isin(list(hit[o])) for o in ORG])
    dth = death.reindex(ids).fillna(False).astype(bool).values
    return pd.Series(pers | dth & anyof, index=ids)

def robust(db, ev, ids, death, meas, los_h):
    ids = pd.Index(sorted(ids))
    death = death.reindex(ids).fillna(False).astype(bool)
    rows = []
    add = lambda blk, it, n, den: rows.append(dict(db=db, block=blk, item=it, n=int(n), denom=int(den)))
    N = len(ids)
    base = summarise(ev, ids, death)
    add('main', 'persOF', base.persOF.sum(), N)
    add('main', 'OF0_t0', base.OF0_t0.sum(), N)
    add('main', 'OF0_rule', base.OF0_rule.sum(), N)
    add('main', 'anyOF14', base.anyOF14.sum(), N)
    phy = summarise(ev[ev.src.isin(['pf', 'scr'])], ids, death)
    sup = summarise(ev[ev.src.isin(['vent', 'vaso'])], ids, death)
    for nm in ('persOF', 'OF0_t0', 'OF0_rule', 'anyOF14'):
        b, p, s = (base[nm].values, phy[nm].values, sup[nm].values)
        add('component', f'{nm}|physiology_only_sufficient', (b & p & ~s).sum(), b.sum())
        add('component', f'{nm}|support_only_sufficient', (b & s & ~p).sum(), b.sum())
        add('component', f'{nm}|both_sufficient', (b & p & s).sum(), b.sum())
        add('component', f'{nm}|neither_alone', (b & ~p & ~s).sum(), b.sum())
    ev_r = ev[ev.organ == 'resp']
    pr = summarise(ev_r[ev_r.src == 'pf'], ids, death)
    vr = summarise(ev_r[ev_r.src == 'vent'], ids, death)
    br = summarise(ev_r, ids, death)
    for nm in ('pers_resp',):
        b, p, s = (br[nm].values, pr[nm].values, vr[nm].values)
        add('component_resp', f'{nm}|PF_only_sufficient', (b & p & ~s).sum(), b.sum())
        add('component_resp', f'{nm}|vent_only_sufficient', (b & s & ~p).sum(), b.sum())
        add('component_resp', f'{nm}|both_sufficient', (b & p & s).sum(), b.sum())
        add('component_resp', f'{nm}|neither_alone', (b & ~p & ~s).sum(), b.sum())
    for o in ORG:
        add('organ', f'pers_{o}', base[f'pers_{o}'].sum(), N)
    add('organ', 'death_with_OF', base.death_with_OF.sum(), N)
    add('organ', 'persOF_via_death_only', (base.persOF & ~base[['pers_resp', 'pers_cv', 'pers_renal']].any(axis=1)).sum(), base.persOF.sum())
    long = _day_long(ev)
    los_day = (pd.Series(los_h).reindex(ids).clip(lower=0, upper=OBS_H - 1e-06) // 24).fillna(0).astype(int)
    m = meas[(meas.h >= PRE_H) & (meas.h < OBS_H)].copy()
    m['day'] = (m.h.clip(lower=0) // 24).astype(int)
    obs = m[['id', 'organ', 'day']].drop_duplicates()
    vent_days = _day_long(ev[ev.src == 'vent']).assign(organ='resp')[['id', 'organ', 'day']]
    obs = pd.concat([obs, vent_days]).drop_duplicates()
    obs = obs[obs.day <= obs.id.map(los_day)]
    obs_set = obs.groupby(['id', 'organ']).day.agg(set).to_dict()
    gaps = {}
    for i in ids:
        for o in ('resp', 'renal'):
            gaps[i, o] = set(range(los_day[i] + 1)) - obs_set.get((i, o), set())
    p3 = _pers(long, ids, death, 3)
    assert (p3.values == base.persOF.values).all(), 'persistence re-implementation differs from f_marshall'
    p2 = _pers(long, ids, death, 2)
    pb = _pers(long, ids, death, 3, bridge=gaps)
    add('persistence', 'persOF_ge3d_main', p3.sum(), N)
    add('persistence', 'persOF_ge2d', p2.sum(), N)
    add('persistence', 'persOF_ge3d_bridge1_unmeasured', pb.sum(), N)
    for nm, s in (('ge2d', p2), ('bridge', pb)):
        add('persistence', f'OF0_t0_among_events|{nm}', (s & base.OF0_t0).sum(), s.sum())
        add('persistence', f'OF0_rule_among_events|{nm}', (s & base.OF0_rule).sum(), s.sum())
    add('persistence', 'OF0_t0_among_events|ge3d_main', (p3 & base.OF0_t0).sum(), p3.sum())
    add('persistence', 'OF0_rule_among_events|ge3d_main', (p3 & base.OF0_rule).sum(), p3.sum())
    icu_days = int((los_day + 1).sum())
    for o in ('resp', 'renal'):
        nd = sum((len(gaps[i, o]) for i in ids))
        add('unmeasured_days', f'{o}|all_patients', nd, icu_days)
        trans = ids[base.anyOF14.values & ~base[f'pers_{o}'].values & ids.isin(long[long.organ == o].id.unique())]
        td = int((los_day[trans] + 1).sum())
        add('unmeasured_days', f'{o}|transient_OF_in_organ', sum((len(gaps[i, o]) for i in trans)), td)
        ok = los_day >= 2
        add('unmeasured_days', f'{o}|patients_icu_ge3d_with_any_unmeasured_day', sum((1 for i in ids[ok.values] if gaps[i, o])), ok.sum())
    pf = ev[ev.src == 'pf']
    pf_w = pf[(pf.h0 >= PRE_H) & (pf.h0 < OBS_H)]
    add('fio2', 'PF_le300_events_imputed_fio2', pf_w.imp.sum(), len(pf_w))
    noimp = summarise(ev[~((ev.src == 'pf') & (ev.imp == True))], ids, death)
    for nm in ('persOF', 'OF0_t0', 'OF0_rule', 'pers_resp'):
        add('fio2', f'{nm}|imputed_PF_removed', noimp[nm].sum(), base[nm].sum())
    add('fio2', 'OF0_t0_among_events|imputed_PF_removed', (noimp.persOF & noimp.OF0_t0).sum(), noimp.persOF.sum())
    add('fio2', 'OF0_rule_among_events|imputed_PF_removed', (noimp.persOF & noimp.OF0_rule).sum(), noimp.persOF.sum())
    return (pd.DataFrame(rows), base.persOF)

def pf_stats(db, pao2, fio2):
    p = pao2.dropna(subset=['value']).sort_values('h')
    p = p[(p.value > 0) & (p.h >= PRE_H) & (p.h < OBS_H)]
    f = fio2.dropna(subset=['value']).copy()
    f['value'] = np.where(f.value > 1, f.value / 100, f.value)
    f = f[f.value.between(0.21, 1.0)].sort_values('h').rename(columns={'value': 'fio2'})
    mm = pd.merge_asof(p, f, on='h', by='id', direction='backward', tolerance=4)
    rows = [dict(db=db, block='fio2', item='PaO2_measurements_imputed_fio2', n=int(mm.fio2.isna().sum()), denom=len(mm)), dict(db=db, block='fio2', item='patients_any_PaO2_imputed_fio2', n=int(mm[mm.fio2.isna()].id.nunique()), denom=int(mm.id.nunique()))]
    return pd.DataFrame(rows)
