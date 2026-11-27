# -*- coding: utf-8 -*-
"""Table 1: cohort characteristics and rule performance."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paths as P
import sys, os, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f_common import RES, save
sys.stdout.reconfigure(encoding='utf-8')
J = {k: json.load(open(os.path.join(RES, f), encoding='utf-8')) for k, f in (('local', 'f10_local_audit.json'), ('eicu', 'f20_eicu_audit.json'), ('mimic', 'f30_mimic_audit.json'))}
A = {k: v['audit'] for k, v in J.items()}
S = {k: v['score_distribution'] for k, v in J.items()}
np_ = lambda n, N: f'{n:,} ({100 * n / N:.1f})'
iqr = lambda d: f"{d['50%']:g} ({d['25%']:g}–{d['75%']:g})"
COLS = ['Local ward', 'MIMIC-IV hospital', 'MIMIC-IV ICU', 'eICU']
rows = []

def row(lab, vals):
    rows.append(dict(characteristic=lab, **dict(zip(COLS, vals))))
L, M, E = (A['local'], A['mimic'], A['eicu'])
N = [L['N'], M['N'], M['B_N_icu'], E['N']]
ev = [L['SAP'], M['SAP_proxy'], M['B_M_persOF'], E['M_persOF']]
of0 = [L['OF0_E1'], M['A_OF0'], M['B_M_OF0_t0'], E['M_OF0_t0']]
of24 = [None, M['A_OF0_24h'], M['B_M_OF0_rule'], E['M_OF0_rule']]
import sys as _sys
from helpers import local_demographics
_loc = local_demographics(P.LOCAL_XLSX)
_m = pd.read_csv(os.path.join(P.COHORT_DIR, 'mimic_cohort_augmented.csv'))
_e = pd.read_csv(os.path.join(P.COHORT_DIR, 'eicu_ap_cohort.csv'))
_mi = _m[_m.icu_admission.astype(bool)]

def _age(v):
    v = pd.to_numeric(v, errors='coerce').dropna()
    return f'{v.median():g} ({v.quantile(0.25):g}–{v.quantile(0.75):g})'

def _pct(n, d):
    return f'{n:,} ({100 * n / d:.1f})'
row('Age, years, median (IQR)', [_age(_loc.age), _age(_m.age), _age(_mi.age), _age(_e.age_num)])
row('Male sex, n (%)', [_pct(_loc.male.sum(), len(_loc)), _pct(_m.male.sum(), len(_m)), _pct(_mi.male.sum(), len(_mi)), _pct((_e.gender.astype(str).str.upper().str[0] == 'M').sum(), len(_e))])
row('In-hospital death, n (%)', [_pct(_loc.death.sum(), len(_loc)), _pct(_m.death.sum(), len(_m)), _pct(_mi.death.sum(), len(_mi)), _pct(_e.hosp_mort.sum(), len(_e))])
row('Setting', ['Pancreatitis ward, 1 hospital (China)', 'All admissions, 1 hospital (USA)', 'ICU stays, 1 hospital (USA)', f"ICU stays, {E['n_hospitals']} hospitals (USA)"])
row('Patients, n', [f'{n:,}' for n in N])
row('Primary end point, n (%)', [np_(e, n) for e, n in zip(ev, N)])
row('Primary end point definition', ['Persistent OF >48 h (records)', 'Organ support >=48 h, persistent renal failure or death', 'Persistent OF (modified Marshall)', 'Persistent OF (modified Marshall)'])
row('Organ failure at time zero, n (%)', [np_(o, n) for o, n in zip(of0, N)])
row('Organ failure by end of 24-h scoring window, n (%)', ['Admission values only'] + [np_(o, n) for o, n in zip(of24[1:], N[1:])])
row('End-point events with organ failure at time zero, n (% of events)', [np_(x, e) for x, e in zip([L['OF0_and_SAP'], M['A_OF0_and_event'], M['B_M_OF0_t0_and_event'], E['M_OF0_t0_and_event']], ev)])
row('End-point events with organ failure by 24 h, n (% of events)', ['Admission values only'] + [np_(x, e) for x, e in zip([M['A_OF0_24h_and_event'], M['B_M_OF0_rule_and_event'], E['M_OF0_rule_and_event']], ev[1:])])
row('New-onset end point after 24 h, n (% of patients without organ failure by 24 h)', ['Not time-stamped'] + [np_(x, n - o) for x, n, o in zip([M['S1_A_newOF_in_noOF0'], M['S1_B_newOF_in_noOF0'], E['S1_newOF_in_noOF0']], N[1:], of24[1:])])
row('APACHE II, median (IQR)', [iqr(S['local']['APACHE2']), '—', iqr(S['mimic']['APACHE2']), iqr(S['eicu']['APACHE2'])])
row('SIRS criteria, median (IQR)', [iqr(S['local']['SIRS']), '—', iqr(S['mimic']['SIRS']), iqr(S['eicu']['SIRS'])])
row('Glasgow (7-item), median (IQR)', [iqr(S['local']['Glasgow7']), iqr(S['mimic']['hospital_Glasgow7']), iqr(S['mimic']['Glasgow7']), iqr(S['eicu']['Glasgow7'])])
row('BISAP, median (IQR)', [iqr(S['local']['BISAP']), '—', iqr(S['mimic']['BISAP4']), iqr(S['eicu']['BISAP4'])])
ta = pd.DataFrame(rows)
save(ta, 'table1a_cohorts.csv')
t = pd.read_csv(os.path.join(RES, 'fig_rule_main.csv'))
ORD = ['SIRS ≥2', 'APACHE II ≥8', 'Glasgow ≥3', 'BISAP ≥3', 'PYTHON/APEC rule', 'COX-2 trial rule', 'ICU admission', 'All-comers']
t = t[t.rule_s.isin(ORD) & ~t.crp_sparse].copy()
pc = lambda x: f'{100 * x:.1f}'
nn = lambda x: f'{x:,.0f}' if np.isfinite(x) else '—'
tb = pd.DataFrame({'cohort': t.cohort, 'rule': t.rule_s, 'rule_source': t.rule, 'flagged_n_pct': [f'{n:,} ({pc(p)})' for n, p in zip(t.n_flag, t.pct_flag)], 'flagged_with_OF_at_entry_pct': t.pct_flag_with_OF0.map(pc), 'event_rate_pct_95CI': [f'{pc(a)} ({pc(b)}–{pc(c)})' for a, b, c in zip(t.PPV, t.PPV_lo, t.PPV_hi)], 'sensitivity_pct': t.sensitivity.map(pc), 'events_with_OF_at_entry_pct': t.pct_events_already_OF0.map(pc), 'n_per_arm_RRR25': t.N_per_arm_RRR25.map(nn), 'n_per_arm_RRR25_no_OF_at_entry': t.N_per_arm_RRR25_noOF0.map(nn), 'events_with_OF_by_24h_pct': t.pct_events_already_OF0_rule.map(lambda x: pc(x) if np.isfinite(x) else '—'), 'n_per_arm_RRR25_no_OF_by_24h': t.N_per_arm_RRR25_noOF0_rule.map(nn)})
tb['o1'] = tb.cohort.map(COLS.index)
tb['o2'] = tb.rule.map(ORD.index)
tb = tb.sort_values(['o1', 'o2']).drop(columns=['o1', 'o2'])
save(tb, 'table1b_rules.csv')
pd.set_option('display.width', 250)
pd.set_option('display.max_colwidth', 40)
print(pd.read_csv(os.path.join(RES, 'table1a_cohorts.csv')).to_string(index=False))
print(pd.read_csv(os.path.join(RES, 'table1b_rules.csv')).to_string(index=False))
