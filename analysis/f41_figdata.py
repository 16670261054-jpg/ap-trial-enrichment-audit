# -*- coding: utf-8 -*-
"""Aggregate figure data (rule metrics, ROC, enrichment curves, sample size)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paths as P
import sys, os
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f_common import RES, save, n_per_arm, wilson
sys.stdout.reconfigure(encoding='utf-8')
rd = lambda f: pd.read_csv(os.path.join(RES, f))
main = pd.concat([rd('f10_local_rule_metrics.csv'), rd('f20_eicu_rule_metrics.csv'), rd('f30_mimic_rule_metrics.csv')], ignore_index=True)
sens = pd.concat([rd('f20_eicu_rule_metrics_sens.csv'), rd('f30_mimic_rule_metrics_sens.csv'), rd('f10_local_rule_metrics_sensitivity.csv')], ignore_index=True)
COH = {'local': 'Local ward', 'mimic_hospital': 'MIMIC-IV hospital', 'mimic_icu': 'MIMIC-IV ICU', 'eicu': 'eICU'}
RULE = {'SIRS>=2 (Auxora)': 'SIRS ≥2', 'BISAP>=3': 'BISAP ≥3', 'BISAP>=3 (4-item, lower bound)': 'BISAP ≥3', 'APACHE II>=8': 'APACHE II ≥8', 'Glasgow>=3 (7-item)': 'Glasgow ≥3', 'CRP>150': 'CRP >150 mg/L', 'CRP>150 (n measured small)': 'CRP >150 mg/L', 'APACHE>=8 or Glasgow>=3 or CRP>150 (PYTRHON/APEC)': 'PYTHON/APEC rule', 'Glasgow>=3 or CRP>150 (PYTRHON/APEC lab-only lower bound)': 'PYTHON/APEC rule', 'APACHE>=7 or Marshall>=2 (COX-2 Gut 2025)': 'COX-2 trial rule', 'APACHE>=8 and CRP>150 (balanced-fluid)': 'APACHE ≥8 and CRP >150', 'SIRS>=2 + hypoxaemia (Auxora ph2)': 'SIRS ≥2 + hypoxaemia', 'ICU admission (setting)': 'ICU admission', 'All-comers (GOULASH)': 'All-comers', 'All-comers without OF at entry (WATERFALL)': 'All-comers, no OF at entry'}
m = main.copy()
m['cohort'] = m.db.map(COH)
m['rule_s'] = m.rule.map(RULE)
assert m.cohort.notna().all() and m.rule_s.notna().all()
m['crp_sparse'] = m.db.isin(['eicu', 'mimic_icu', 'mimic_hospital']) & m.rule.str.contains('CRP>150') & ~m.rule.str.contains(' or ')
m['n_OF0_event'] = (m.pct_events_already_OF0.fillna(0) * m.n_flag_event).round().astype(int)
m['n_OF0_noevent'] = m.n_flag_OF0 - m.n_OF0_event
m['n_new_event'] = m.n_flag_event - m.n_OF0_event
m['n_new_noevent'] = m.n_flag_noOF0 - m.n_new_event
assert (m[['n_OF0_noevent', 'n_new_event', 'n_new_noevent']] >= 0).all().all()
assert (m.n_OF0_event + m.n_OF0_noevent + m.n_new_event + m.n_new_noevent == m.n_flag).all()
m['sens_lo'] = [wilson(a, b)[0] for a, b in zip(m.n_flag_event, m.events_total)]
m['sens_hi'] = [wilson(a, b)[1] for a, b in zip(m.n_flag_event, m.events_total)]
m['OF0_lo'] = [wilson(a, b)[0] for a, b in zip(m.n_flag_OF0, m.n_flag)]
m['OF0_hi'] = [wilson(a, b)[1] for a, b in zip(m.n_flag_OF0, m.n_flag)]
ur = sens[sens.db.str.endswith('[OF0 rule window 24h]')].copy()
ur['db'] = ur.db.str.replace('\\[.*\\]', '', regex=True)
ur = ur.set_index(['db', 'rule'])[['pct_flag_with_OF0', 'pct_events_already_OF0', 'n_flag_noOF0', 'PPV_noOF0', 'N_per_arm_RRR25_noOF0']].add_suffix('_rule')
m = m.join(ur, on=['db', 'rule'])
save(m, 'fig_rule_main.csv')
s = sens.copy()
s['base'] = s.db.str.replace('\\[.*\\]', '', regex=True)
s['analysis'] = s.db.str.extract('\\[(.*)\\]')[0].replace({'S1 new-onset OF>24h': 'New-onset OF', 'S2 no CKD': 'CKD excluded', 'S1+S2': 'New-onset OF, CKD excluded', 'OF0 rule window 24h': 'OF by enrolment (24 h)', 'organ-support proxy endpoint': 'Organ-support end point', 'proxy endpoint, old OF0 24h': 'Organ-support end point, OF by 24 h', 'persOF>=2d': 'Persistent OF >=2 days', 'old SAP grade': 'Severity grade (severe)', 'CRP_measured': 'CRP measured', 'PaO2_measured': 'PaO2 measured'})
p = m[['db', 'rule', 'N', 'n_flag', 'PPV', 'PPV_lo', 'PPV_hi', 'pct_flag_with_OF0', 'N_per_arm_RRR25']].assign(base=m.db, analysis='Primary')
s = pd.concat([p, s[p.columns]], ignore_index=True)
s['cohort'] = s.base.map(COH)
s['rule_s'] = s.rule.map(RULE)
save(s, 'fig_sensitivity.csv')
pr = np.round(np.arange(0.02, 0.705, 0.005), 3)
curve = pd.DataFrame([dict(p0=x, rrr=r, n=n_per_arm(x, r)) for r in (0.25, 1 / 3) for x in pr])
curve['rrr_lab'] = np.where(curve.rrr == 0.25, 'RRR 25%', 'RRR 33%')
save(curve, 'fig_samplesize_curve.csv')
J = []
for f, c in (('f10_local_jaccard.csv', 'Local ward'), ('f30_mimic_icu_jaccard.csv', 'MIMIC-IV ICU'), ('f20_eicu_jaccard.csv', 'eICU')):
    j = pd.read_csv(os.path.join(RES, f), index_col=0)
    j.index = j.index.map(RULE)
    j.columns = j.columns.map(RULE)
    J.append(j.stack().rename('jaccard').rename_axis(['r1', 'r2']).reset_index().assign(cohort=c))
save(pd.concat(J), 'fig_jaccard_long.csv')
U = []
for f, c in (('f10_local_upset_counts.csv', 'Local ward'), ('f30_mimic_icu_upset_counts.csv', 'MIMIC-IV ICU'), ('f20_eicu_upset_counts.csv', 'eICU')):
    u = pd.read_csv(os.path.join(RES, f))
    rules = [x for x in u.columns if x not in ('n', 'events')]
    u['combo'] = u[rules].apply(lambda r: '&'.join((RULE[k] for k in rules if r[k])) or 'None', axis=1)
    u['k'] = u[rules].sum(axis=1)
    U.append(u[['combo', 'k', 'n', 'events']].assign(cohort=c, rules='|'.join((RULE[k] for k in rules))))
save(pd.concat(U), 'fig_upset_long.csv')
T = pd.DataFrame([('PYTHON', 25409371, 'NEJM 2014', 40, 27, 'Infection or death', 'Negative'), ('APEC', 32682482, 'Lancet 2020', 48, 44, 'Complications or death', 'Negative'), ('TRACE', 35713670, 'Intensive Care Med 2022', 25, 18.1, 'Infected necrosis', 'Negative'), ('WATERFALL', 36103415, 'NEJM 2022', 35, 17.3, 'Moderately severe or severe AP', 'Negative'), ('TIMING', 40658249, 'Intensive Care Med 2025', 50, 36.8, 'Complications or death', 'Negative'), ('GOULASH', 41786585, 'Gut 2026', 10, 5.9, 'Death or severe AP', 'Negative'), ('COX-2 (AJG)', 32142484, 'Am J Gastroenterol 2020', 40, 39.78, 'Severe AP (persistent OF)', 'Positive')], columns=['trial', 'pmid', 'journal', 'assumed', 'observed', 'endpoint', 'result'])
tl = pd.read_csv(os.path.join(P.LIT, 'trial_control_event_rates.csv'), dtype=str)
for _, r in T.iterrows():
    row = tl[tl.pmid.str.strip() == str(r.pmid)]
    txt = ' '.join(row.fillna('').values.ravel())
    for v in (r.assumed, r.observed):
        vs = f'{v:g}'
        assert vs in txt, (r.trial, vs)
save(T, 'fig_trial_anchor.csv')
B = pd.DataFrame([('COX-2 (Gut)', 40301118, 'Organ failure at enrolment', 73.0, 78.2), ('APEC', 32682482, 'Organ failure (Marshall ≥2)', 22, 25), ('PYTHON', 25409371, 'Respiratory failure', 26, 30), ('TRACE', 35713670, 'Mechanical ventilation', 27.2, 24.8), ('CARPO', 41938843, 'Respiratory failure', 11.3, np.nan), ('Ketorolac', 34996820, 'Organ failure at admission', 7, 7)], columns=['trial', 'pmid', 'measure', 'control', 'intervention'])
for _, r in B.iterrows():
    txt = ' '.join(tl[tl.pmid.str.strip() == str(r.pmid)].fillna('').values.ravel())
    assert f'{r.control:g}' in txt, (r.trial, r.control)
save(B, 'fig_trial_baselineOF.csv')
print('ok', len(m), len(s), len(curve))
