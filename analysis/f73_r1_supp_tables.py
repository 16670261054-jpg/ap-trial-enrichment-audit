# -*- coding: utf-8 -*-
"""Supplementary Tables S2 and S7 to S13."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paths as P
import os, sys
import pandas as pd, numpy as np
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.section import WD_ORIENT
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f_common import RES
sys.stdout.reconfigure(encoding='utf-8')
OUTD = os.path.join(P.ROOT, 'tables')
os.makedirs(OUTD, exist_ok=True)
R = lambda f: pd.read_csv(os.path.join(RES, f))
pc = lambda x: '' if pd.isna(x) else f'{100 * x:.1f}'
ORDER = ['SIRS ≥2', 'BISAP ≥3', 'APACHE II ≥8', 'Glasgow ≥3', 'PYTHON/APEC rule', 'COX-2 trial rule', 'All-comers']
COH = ['Local ward', 'MIMIC-IV ICU', 'eICU']

def docx_table(fn, title, head, rows, foot, landscape=True):
    d = Document()
    s = d.sections[0]
    if landscape:
        s.orientation = WD_ORIENT.LANDSCAPE
        s.page_width, s.page_height = (s.page_height, s.page_width)
    for m in ('left_margin', 'right_margin', 'top_margin', 'bottom_margin'):
        setattr(s, m, Cm(1.5))
    d.styles['Normal'].font.name = 'Arial'
    d.styles['Normal'].font.size = Pt(7)
    r = d.add_paragraph().add_run(title)
    r.bold = True
    r.font.size = Pt(9)
    t = d.add_table(rows=1, cols=len(head))
    t.style = 'Table Grid'
    for j, h in enumerate(head):
        c = t.rows[0].cells[j]
        c.text = ''
        x = c.paragraphs[0].add_run(h)
        x.bold = True
        x.font.size = Pt(6.5)
    for row in rows:
        cs = t.add_row().cells
        for j, v in enumerate(row):
            cs[j].text = ''
            x = cs[j].paragraphs[0].add_run(str(v))
            x.font.size = Pt(6.5)
    x = d.add_paragraph().add_run(foot)
    x.font.size = Pt(6.5)
    p = os.path.join(OUTD, fn)
    d.save(p + '.tmp.docx')
    os.replace(p + '.tmp.docx', p)
    pd.DataFrame(rows, columns=head).to_csv(os.path.join(RES, 'r1_' + fn.replace('.docx', '.csv').lower()), index=False, encoding='utf-8-sig')
    print(fn, len(rows), 'rows')

def srt(d, rcol='rule', ccol='cohort'):
    d = d[d[rcol].isin(ORDER)].copy()
    d['_r'] = d[rcol].map(ORDER.index)
    d['_c'] = d[ccol].map(lambda c: COH.index(c) if c in COH else 9)
    return d.sort_values(['_c', '_r'])
s2 = R('tableS2_trials.csv')
REC = {'PYTHON': 'Approximated in all cohorts: Glasgow on 7 of 8 items; in the ward, APACHE II without chronic health points and GCS from recorded mental status; in the US cohorts, no CRP criterion (share with OF at entry 1.5 points higher without CRP in the ward, Table S9)', 'APEC': 'As PYTHON', 'Balanced solution vs normal saline': 'Score criteria as published (APACHE II ≥8 and CRP >150 mg/L), with the APACHE II approximations given for PYTHON; ward only, because CRP was rarely measured in the US cohorts', 'TRACE': 'Not reconstructible at admission (needs CT severity score)', 'COX-2 inhibitor': 'Score criteria as published (APACHE II ≥7 or modified Marshall ≥2), with the APACHE II approximations given for PYTHON; age and onset limits not applied', 'CARPO': 'Approximated (SIRS ≥2 only). Flags more patients; in the ward, SIRS ≥2 with high hematocrit or pleural effusion gave a share of 45.7% vs 48.0% (Table S9)', 'Auxora phase 2': 'Approximated (hypoxemia taken as PaO2 ≤63 mmHg)', 'Pentoxifylline pilot': 'Not reconstructible (rule not reported)', 'COX-2 inhibitors': 'Not simulated separately; its criterion is APACHE II ≥8, a main rule', 'Ketorolac': 'Not reconstructible (rule wording ambiguous)', 'APCAP': 'Not applicable (organ failure required for entry)', 'Albumin infusion': 'Not applicable (ICU setting, no score)', 'TIMING': 'Not applicable (late phase, persistent organ failure required)', 'WATERFALL': 'As published for organ failure at entry; pain and diagnosis timing limits not applied', 'GOULASH': 'As published (all patients)'}
key = s2.iloc[:, 0].str.replace(' \\[\\d+\\]$', '', regex=True)
assert set(key) == set(REC), set(key) ^ set(REC)
s2['Reconstruction in this study (direction of bias)'] = key.map(REC)
SIMFIX = {'COX-2 inhibitors': 'Not separately (same criterion as APACHE II ≥8)', 'Ketorolac': 'No (rule wording ambiguous)'}
s2['Simulated in this study'] = [SIMFIX.get(k, v) for k, v in zip(key, s2['Simulated in this study'])]
s2.to_csv(os.path.join(RES, 'r1_tables2_trials.csv'), index=False, encoding='utf-8-sig')
docx_table('TableS2_r1.docx', 'Table S2. Enrollment rules and design assumptions of the 15 acute pancreatitis trials', list(s2.columns), s2.values.tolist(), 'Data were extracted from the trial reports and, where available, the published protocols. Only the severity criteria of each rule were reconstructed; age, time-from-onset and other exclusions were not applied. BISAP ≥3, the reference rule, had four items in the US cohorts; in the ward, omitting pleural effusion raised the share of captured events with OF at admission from 54.7% to 78.6% (Table S9), so the US BISAP rows are likely to overstate this share. OF, organ failure; NR, not reported; NA, not applicable; ICU, intensive care unit; CRP, C-reactive protein; CT, computed tomography; SAP, severe acute pancreatitis; pSAP, predicted SAP; OD, organ dysfunction; MV, mechanical ventilation; RRT, renal replacement therapy; SIRS, systemic inflammatory response syndrome; ANC, acute necrotic collection.')
a = srt(R('f70_A1_boundaries.csv'))
rows = []
for (coh, rule), g in a.groupby(['cohort', 'rule'], sort=False):
    g = g.set_index('boundary_h')
    rows.append([coh, rule, int(g.n_events.iloc[0])] + [f"{pc(g.loc[h, 'share'])} ({pc(g.loc[h, 'lo'])} to {pc(g.loc[h, 'hi'])})" for h in (1, 6, 12, 24)])
docx_table('TableS7.docx', 'Table S7. Share of captured end-point events with organ failure by four enrollment boundaries in the ICU cohorts', ['Cohort', 'Rule', 'Captured events, n', 'By t0 (1 h), % (95% CI)', 'By 6 h', 'By 12 h', 'By end of 24-h scoring window'], rows, 'Organ failure counted from 6 h before ICU admission to each boundary. t0 is the lower bound and the end of the 24-h window the upper bound used in the main text. Wilson 95% confidence intervals.')
g = R('f70_A2_phi_grid.csv')
b = R('f70_A2_power_bootstrap.csv')
g = g[g.rule.isin(ORDER)]
rows = []
for (coh, rule, bd), x in srt(g).groupby(['cohort', 'rule', 'bound'], sort=False):
    x = x.set_index('phi')
    bb = b[(b.cohort == coh) & (b.rule == rule) & (b.bound == bd)].set_index('phi')
    pw = [f"{100 * x.loc[p, 'power']:.0f}" for p in np.round(np.arange(0, 1.01, 0.1), 1)]
    ci = [f"{100 * bb.loc[p, 'power_lo']:.0f} to {100 * bb.loc[p, 'power_hi']:.0f}" for p in (0.0, 0.5)]
    rows.append([coh, rule, 't0' if bd == 't0' else '24 h', pc(x.s.iloc[0])] + pw + ci)
docx_table('TableS8.docx', 'Table S8. Power of a trial designed for 80% power by the effect on established organ failure (φ)', ['Cohort', 'Rule', 'Bound of s', 's, %'] + [f'φ = {p:.1f}' for p in np.round(np.arange(0, 1.01, 0.1), 1)] + ['95% bootstrap interval, φ = 0', '95% bootstrap interval, φ = 0.5'], rows, 'Power (%) at the designed sample size for a 25% relative risk reduction, two-sided α 0.05. s, share of captured events with organ failure at enrollment; φ, relative effect of the intervention on those events (scenario parameter, 0 = none, 1 = same as in other patients). Bootstrap intervals from 2000 patient-level resamples of s and the event rate, with the sample size held at its designed value.')
c = R('f70_A3_complete_case.csv')
c = srt(c)
rows = []
for (coh, rule), x in c.groupby(['cohort', 'rule'], sort=False):
    al, cc = (x[x.analysis == 'all'].iloc[0], x[x.analysis == 'complete case'].iloc[0])
    rows.append([coh, rule, int(al.N), int(cc.N), pc(al.s_t0), pc(cc.s_t0), pc(al.get('s_24h')), pc(cc.get('s_24h'))])
l = R('f70_A4_local_approximations.csv')
cp = R('f70_A4b_local_carpo.csv')
for _, r in pd.concat([l, cp]).iterrows():
    rows.append(['Local ward (approximation)', r['rule'], int(r.n_flag), '', pc(r.s_t0), '', '', ''])
docx_table('TableS9.docx', 'Table S9. Complete-case analyses and score approximations: share of captured events with organ failure at enrollment', ['Cohort', 'Rule', 'N (all) or n flagged (approximation rows)', 'N (complete case)', 'All, by t0 %', 'Complete case, by t0 %', 'All, by 24 h %', 'Complete case, by 24 h %'], rows, 'Complete case: every item of the score(s) in the rule measured. Approximation rows (local ward) give the number flagged and the share at admission for each version of a rule. The closer CARPO approximation is SIRS ≥2 with hematocrit ≥44% (men) or ≥40% (women) or pleural effusion; peritoneal signs were not recorded.')
o = R('f70_A5_icu_observation.csv')
h = R('f70_A7_harmonised_endpoint.csv')
rows = []
for coh in ('MIMIC-IV ICU', 'eICU'):
    oc = o[o.cohort == coh].set_index('item')
    for it in ('non-event OF, discharged alive before day 3 of OF', 'events via death only', 'events via death only, death <72 h after first OF'):
        rows.append([coh, it, f"{int(oc.loc[it, 'n'])}/{int(oc.loc[it, 'denom'])}", '', ''])
    for lab in ('main', 'exclude unobservable non-events', 'death-only events reclassified as non-events', 'exclude unobservable + early-death-only'):
        x = o[(o.cohort == coh) & o.item.str.startswith(f'sens|{lab}|')]
        x = x[~x.item.str.endswith('All-comers')]
        rows.append([coh, f'Six rules: {lab}', '', f'{pc(x.s_t0.min())} to {pc(x.s_t0.max())}', f'{pc(x.s_24h.min())} to {pc(x.s_24h.max())}'])
    x = h[(h.cohort == coh) & h.rule.isin(ORDER[:-1])]
    rows.append([coh, 'Six rules: organ-support end point', '', f'{pc(x.s_t0.min())} to {pc(x.s_t0.max())}', f'{pc(x.s_24h.min())} to {pc(x.s_24h.max())}'])
hh = h[h.cohort == 'MIMIC-IV hospital'].iloc[0]
rows.append(['MIMIC-IV hospital', 'All patients: organ-support end point', '', pc(hh.s_t0), pc(hh.s_24h)])
docx_table('TableS10.docx', 'Table S10. ICU observation window and a common organ-support end point', ['Cohort', 'Item or analysis', 'n/N', 'Share with OF by t0, % (range over rules)', 'Share with OF by 24 h, %'], rows, 'Unobservable non-events: patients with organ failure but no end point who left the ICU alive before a third day of organ failure could be observed. Early death: in-hospital death within 72 h of first organ failure among events counted through death alone. The organ-support end point (invasive ventilation or vasopressors ≥48 h, creatinine ≥1.9 mg/dL twice ≥48 h apart within 14 days, or in-hospital death) was applied to all three US cohorts. OF, organ failure.')
s = srt(R('f70_A6_screening.csv'))
rows = []
f0 = lambda v: '' if pd.isna(v) else f'{int(v):,}'
for _, r in s.iterrows():
    rows.append([r.cohort, r.rule, f0(r.n_arm_unrestricted), f0(r.screened_unrestricted), f0(r.n_arm_restricted_t0), f0(r.screened_restricted_t0), '' if pd.isna(r.screen_ratio_t0) else f'{r.screen_ratio_t0:.1f}', f0(r.n_arm_restricted_24h), f0(r.screened_restricted_24h), '' if pd.isna(r.screen_ratio_24h) else f'{r.screen_ratio_24h:.1f}'])
docx_table('TableS11.docx', 'Table S11. Sample size and number screened with unrestricted and restricted enrollment', ['Cohort', 'Rule', 'Unrestricted: n per arm', 'Unrestricted: screened', 'Exclusion at t0: n per arm', 'Exclusion at t0: screened', 'Ratio screened (t0)', 'Exclusion at 24 h: n per arm', 'Exclusion at 24 h: screened', 'Ratio screened (24 h)'], rows, 'Two-arm trial, 25% relative risk reduction, two-sided α 0.05, 80% power. Number screened = 2 × n per arm / proportion of screened patients eligible. Restricted enrollment excludes flagged patients with organ failure by t0 or by the end of the 24-h window (ICU cohorts); the local ward has admission values only.')
v = R('f70_A9_vs_delong.csv')
v['_c'] = v.cohort.map(COH.index)
v = v.sort_values(['_c', 'population', 'score'])
rows = []
for _, r in v.iterrows():
    rows.append([r.cohort, r.score, 'All patients' if r.population == 'all' else 'No OF on admission' if r.cohort == 'Local ward' else 'New-onset OF (no OF by 24 h)', int(r.N), int(r.events), f'{r.AUC:.3f}', f'{r.AUC_lo:.3f} to {r.AUC_hi:.3f}', f'{r.boot_lo:.3f} to {r.boot_hi:.3f}'])
docx_table('TableS12.docx', 'Table S12. Score discrimination with DeLong and bootstrap 95% confidence intervals', ['Cohort', 'Score', 'Population', 'N', 'Events', 'AUC', 'DeLong 95% CI', 'Bootstrap 95% CI'], rows, 'Bootstrap: 2000 patient-level resamples, percentile intervals. AUC, area under the receiver operating characteristic curve; OF, organ failure.', landscape=False)
rows = [['Eligibility', 'Adults with AP meeting a published enrollment rule (Table S2)', 'Rule reconstructed from admission or first-24-h values; non-score exclusions not applied'], ['Treatment strategies', 'Preventive intervention vs control, started at enrollment', 'Not emulated; effects enter only through the dilution model (RRR 25%, φ)'], ['Assignment', 'Randomization at enrollment', 'Not applicable (no treatment comparison)'], ['Time zero', 'Earliest time at which the rule can enroll', 't0 = hospital or ICU admission (lower bound) and end of the 24-h scoring window (upper bound); 6 h and 12 h in ICU cohorts'], ['Outcome', 'Persistent organ failure (>48 h)', 'Cohort-specific definitions (Table S3); new-onset organ failure in patients free of organ failure by 24 h'], ['Follow-up', 'From enrollment to discharge or day 14', 'ICU days 0 to 13 (ICU cohorts); hospital stay (local ward); 14 days (MIMIC-IV hospital)'], ['Quantities audited', 'Event rate, power, sample size', 'Share of captured events with organ failure at enrollment; event rate; AUC for new-onset organ failure; power, sample size and number screened']]
docx_table('TableS13.docx', 'Table S13. Abbreviated protocol of the audited target trial', ['Protocol element', 'Target prevention trial', 'Emulation in this audit'], rows, 'The audit emulates the enrollment step of a prevention trial, not its treatment comparison. AP, acute pancreatitis; RRR, relative risk reduction; φ, relative effect of the intervention on events with organ failure at enrollment.', landscape=False)
