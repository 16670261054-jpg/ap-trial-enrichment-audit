# -*- coding: utf-8 -*-
"""Single table of the numbers reported from the revision analyses."""
import os, sys
import pandas as pd, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f_common import RES, save
sys.stdout.reconfigure(encoding='utf-8')
R = lambda f: pd.read_csv(os.path.join(RES, f))
six = lambda d: d[~d.rule.astype(str).str.contains('All-comers|whole')]
pc = lambda x: f'{100 * x:.1f}'
rows = []
add = lambda k, v, src: rows.append(dict(key=k, value=v, source=src))
a = six(R('f70_A1_boundaries.csv'))
for h in (1, 6, 12, 24):
    s = a[a.boundary_h == h].share
    add(f'A1|ICU|boundary {h}h|min', pc(s.min()), 'f70_A1_boundaries.csv')
    add(f'A1|ICU|boundary {h}h|max', pc(s.max()), 'f70_A1_boundaries.csv')
t = R('f70_A2_phi_threshold.csv')
t = t[t.rule != 'All-comers']
for bd in ('t0', '24h'):
    for c in ('phi_for_power_ge50', 'phi_for_power_ge70'):
        v = t[t.bound == bd][c]
        add(f'A2|{c}|{bd}|min', f'{v.min():.1f}', 'f70_A2_phi_threshold.csv')
        add(f'A2|{c}|{bd}|max', f'{v.max():.1f}', 'f70_A2_phi_threshold.csv')
b = six(R('f70_A2_power_bootstrap.csv'))
for bd in ('t0', '24h'):
    for phi in (0.0, 0.5):
        x = b[(b.bound == bd) & (b.phi == phi)]
        add(f'A2|boot|{bd}|phi{phi}|lo_min', f'{100 * x.power_lo.min():.0f}', 'f70_A2_power_bootstrap.csv')
        add(f'A2|boot|{bd}|phi{phi}|hi_max', f'{100 * x.power_hi.max():.0f}', 'f70_A2_power_bootstrap.csv')
c = six(R('f70_A3_complete_case.csv'))
c = c[c.analysis == 'complete case']
for lab, m in (('ward', c.cohort == 'Local ward'), ('ICU', c.cohort != 'Local ward')):
    add(f'A3|{lab}|s_t0|min', pc(c[m].s_t0.min()), 'f70_A3_complete_case.csv')
    add(f'A3|{lab}|s_t0|max', pc(c[m].s_t0.max()), 'f70_A3_complete_case.csv')
add('A3|ICU|s_24h|min', pc(c[c.cohort != 'Local ward'].s_24h.min()), 'f70_A3_complete_case.csv')
add('A3|ICU|s_24h|max', pc(c[c.cohort != 'Local ward'].s_24h.max()), 'f70_A3_complete_case.csv')
for coh in ('MIMIC-IV ICU', 'eICU'):
    add(f'A3|{coh}|N complete APACHE II', int(c[(c.cohort == coh) & (c.rule == 'APACHE II ≥8')].N.iloc[0]), 'f70_A3_complete_case.csv')
l = R('f70_A4_local_approximations.csv').set_index('rule')
for k, nm in (('BISAP5', 'BISAP ≥3 (5 items)'), ('BISAP4', 'BISAP ≥3 (4 items, no pleural effusion)'), ('PA_CRP', 'PYTHON/APEC rule (with CRP)'), ('PA_noCRP', 'PYTHON/APEC rule (without CRP)')):
    add(f'A4|{k}|n_flag', int(l.loc[nm, 'n_flag']), 'f70_A4_local_approximations.csv')
    add(f'A4|{k}|s_t0', pc(l.loc[nm, 's_t0']), 'f70_A4_local_approximations.csv')
o = R('f70_A5_icu_observation.csv')
for coh in ('MIMIC-IV ICU', 'eICU'):
    oc = o[o.cohort == coh].set_index('item')
    for it, k in (('non-event OF, discharged alive before day 3 of OF', 'unobservable'), ('events via death only', 'death_only'), ('events via death only, death <72 h after first OF', 'early_death')):
        add(f'A5|{coh}|{k}', f"{int(oc.loc[it, 'n'])}/{int(oc.loc[it, 'denom'])}", 'f70_A5_icu_observation.csv')
s = o[o.item.str.startswith('sens|') & ~o.item.str.contains('All-comers') & ~o.item.str.contains('\\|main\\|')]
for k in ('s_t0', 's_24h'):
    add(f'A5|sens|{k}|min', pc(s[k].min()), 'f70_A5_icu_observation.csv')
    add(f'A5|sens|{k}|max', pc(s[k].max()), 'f70_A5_icu_observation.csv')
h = six(R('f70_A7_harmonised_endpoint.csv'))
hi = h[h.cohort != 'MIMIC-IV hospital']
for k in ('s_t0', 's_24h'):
    add(f'A7|ICU|{k}|min', pc(hi[k].min()), 'f70_A7_harmonised_endpoint.csv')
    add(f'A7|ICU|{k}|max', pc(hi[k].max()), 'f70_A7_harmonised_endpoint.csv')
hh = R('f70_A7_harmonised_endpoint.csv').query("cohort == 'MIMIC-IV hospital'").iloc[0]
add('A7|MIMIC hospital|s_t0', pc(hh.s_t0), 'f70_A7_harmonised_endpoint.csv')
add('A7|MIMIC hospital|s_24h', pc(hh.s_24h), 'f70_A7_harmonised_endpoint.csv')
sc = six(R('f70_A6_screening.csv'))
for bd in ('t0', '24h'):
    v = sc[f'screen_ratio_{bd}'].dropna()
    add(f'A6|screen_ratio|{bd}|min', f'{v.min():.1f}', 'f70_A6_screening.csv')
    add(f'A6|screen_ratio|{bd}|max', f'{v.max():.1f}', 'f70_A6_screening.csv')
e = sc[(sc.cohort == 'eICU') & (sc.rule == 'APACHE II ≥8')].iloc[0]
add('A6|eICU APACHE|screened', f'{int(e.screened_unrestricted)}/{int(e.screened_restricted_t0)}/{int(e.screened_restricted_24h)}', 'f70_A6_screening.csv')
d = R('f70_A9_vs_delong.csv')
add('A9|max abs diff bootstrap vs DeLong limits', f'{max(d.d_lo.max(), d.d_hi.max()):.3f}', 'f70_A9_vs_delong.csv')
out = pd.DataFrame(rows)
save(out, 'f71_r1_numbers.csv')
print(out.to_string(index=False))
cp_ = R('f70_A4b_local_carpo.csv')
for i, k in ((0, 'SIRS2'), (1, 'CARPOapprox')):
    rows.append(dict(key=f'A4b|{k}|n_flag', value=int(cp_.n_flag[i]), source='f70_A4b_local_carpo.csv'))
    rows.append(dict(key=f'A4b|{k}|s_t0', value=pc(cp_.s_t0[i]), source='f70_A4b_local_carpo.csv'))
save(pd.DataFrame(rows), 'f71_r1_numbers.csv')
six_r = ['SIRS ≥2', 'BISAP ≥3', 'APACHE II ≥8', 'Glasgow ≥3', 'PYTHON/APEC rule', 'COX-2 trial rule']
cc_ = R('f70_A3_complete_case.csv')
cc_ = cc_[cc_.rule.isin(six_r)]
pv = cc_.pivot_table(index=['cohort', 'rule'], columns='analysis', values='s_t0')
rows.append(dict(key='A3|complete minus all, s_t0, min (points)', value=f"{100 * (pv['complete case'] - pv['all']).min():.1f}", source='f70_A3_complete_case.csv'))
save(pd.DataFrame(rows), 'f71_r1_numbers.csv')
five_r = ['SIRS ≥2', 'APACHE II ≥8', 'Glasgow ≥3', 'PYTHON/APEC rule', 'COX-2 trial rule']
fm_ = R('fig_rule_main.csv')
fm_ = fm_[fm_.rule_s.isin(five_r) & fm_.cohort.isin(['MIMIC-IV ICU', 'eICU'])]
for k, c in (('t0', 'pct_events_already_OF0'), ('24h', 'pct_events_already_OF0_rule')):
    rows.append(dict(key=f'ICU five trial rules (no BISAP)|{k}|min', value=pc(fm_[c].min()), source='fig_rule_main.csv'))
    rows.append(dict(key=f'ICU five trial rules (no BISAP)|{k}|max', value=pc(fm_[c].max()), source='fig_rule_main.csv'))
o_ = R('f70_A5_icu_observation.csv')
for coh in ('MIMIC-IV ICU', 'eICU'):
    for lab in ('main', 'exclude unobservable non-events'):
        r_ = o_[(o_.cohort == coh) & (o_.item == f'sens|{lab}|All-comers')].iloc[0]
        rows.append(dict(key=f'A5|{coh}|event rate|{lab}', value=pc(r_.n / r_.denom), source='f70_A5_icu_observation.csv'))
save(pd.DataFrame(rows), 'f71_r1_numbers.csv')
