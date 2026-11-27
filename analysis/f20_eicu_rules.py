# -*- coding: utf-8 -*-
"""eICU-CRD cohort (n = 941): first-24-h scores (APACHE II with chronic health points from apachePredVar, SIRS,
Glasgow with 7 items, BISAP with 4 items), modified Marshall organ failure (primary end point), organ-support
end point (sensitivity), rule metrics, sensitivity analyses and patient-level export for the revision analyses."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paths as P
import sys, os, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f_common import apache2, sirs, rule_metrics, jaccard_matrix, combo_counts, save, _pts, AP2
sys.stdout.reconfigure(encoding='utf-8')
E = P.EICU_DIR
coh = pd.read_csv(os.path.join(P.COHORT_DIR, 'eicu_ap_cohort.csv'), usecols=['patientunitstayid', 'hospitalid', 'age_num', 'hosp_mort'])
ids = set(coh.patientunitstayid)
d = coh.set_index('patientunitstayid')
audit = {'N': len(d), 'hosp_mort': int(d.hosp_mort.sum())}
a = pd.read_csv(f'{E}/apacheApsVar.csv.gz')
a = a[a.patientunitstayid.isin(ids)].drop_duplicates('patientunitstayid').set_index('patientunitstayid')
a = a.replace(-1, np.nan)
d = d.join(a[['intubated', 'vent', 'eyes', 'motor', 'verbal', 'meds', 'wbc', 'temperature', 'respiratoryrate', 'sodium', 'heartrate', 'meanbp', 'ph', 'hematocrit', 'creatinine', 'pao2', 'pco2', 'bun', 'fio2']])
LABS = ['paO2', 'FiO2', 'creatinine', 'WBC x 1000', 'glucose', 'BUN', 'calcium', 'albumin', 'potassium', 'CRP', 'CRP-hs']
parts = []
for ch in pd.read_csv(f'{E}/lab.csv.gz', usecols=['patientunitstayid', 'labresultoffset', 'labname', 'labresult'], chunksize=5000000):
    ch = ch[ch.patientunitstayid.isin(ids) & ch.labname.isin(LABS) & ch.labresult.notna()]
    parts.append(ch)
lab = pd.concat(parts)
w = lab[(lab.labresultoffset >= -360) & (lab.labresultoffset <= 1440)]
mn = w.groupby(['patientunitstayid', 'labname']).labresult.min().unstack()
mx = w.groupby(['patientunitstayid', 'labname']).labresult.max().unstack()
d['lab_pao2_min'] = mn.get('paO2')
d['lab_scr_max'] = mx.get('creatinine')
d['lab_wbc_max'] = mx.get('WBC x 1000')
d['lab_glu_max'] = mx.get('glucose')
d['lab_bun_max'] = mx.get('BUN')
d['lab_ca_min'] = mn.get('calcium')
d['lab_alb_min'] = mn.get('albumin')
d['k_min'] = mn.get('potassium')
d['k_max'] = mx.get('potassium')
crp = pd.concat([mx.get('CRP'), mx.get('CRP-hs')], axis=1).max(axis=1)
d['crp_mgL'] = crp.reindex(d.index) * 10
audit['CRP_measured'] = int(d.crp_mgL.notna().sum())
rc = pd.read_csv(f'{E}/respiratoryCare.csv.gz', usecols=['patientunitstayid', 'ventstartoffset', 'ventendoffset'])
rc = rc[rc.patientunitstayid.isin(ids) & (rc.ventstartoffset != 0)]
tr = pd.read_csv(f'{E}/treatment.csv.gz', usecols=['patientunitstayid', 'treatmentoffset', 'treatmentstring'])
tr = tr[tr.patientunitstayid.isin(ids)]
mv = tr[tr.treatmentstring.str.contains('mechanical ventilation', case=False, na=False)]
vent_start = pd.concat([rc.groupby('patientunitstayid').ventstartoffset.min(), mv.groupby('patientunitstayid').treatmentoffset.min()], axis=1).min(axis=1)
vent_span = pd.concat([rc.groupby('patientunitstayid').apply(lambda g: g.ventendoffset.max() - g.ventstartoffset.min()), mv.groupby('patientunitstayid').treatmentoffset.agg(lambda s: s.max() - s.min())], axis=1).max(axis=1)
inf = pd.read_csv(f'{E}/infusionDrug.csv.gz', usecols=['patientunitstayid', 'infusionoffset', 'drugname'])
inf = inf[inf.patientunitstayid.isin(ids)]
inf = inf[inf.drugname.str.contains('norepi|levophed|epinephrine|dopamine|vasopressin|phenylephrine|neo-synephrine', case=False, na=False)]
vaso_start = inf.groupby('patientunitstayid').infusionoffset.min()
vaso_span = inf.groupby('patientunitstayid').infusionoffset.agg(lambda s: s.max() - s.min())
vs = vent_start.reindex(d.index)
vsp = vent_span.reindex(d.index)
ps = vaso_start.reindex(d.index)
psp = vaso_span.reindex(d.index)
scr14 = lab[(lab.labname == 'creatinine') & (lab.labresultoffset >= -360) & (lab.labresultoffset <= 14 * 1440) & (lab.labresult >= 1.9)]
renal = scr14.groupby('patientunitstayid').labresultoffset.agg(lambda s: s.max() - s.min() >= 2880)
renal = renal.reindex(d.index).fillna(False).astype(bool)
resp_of = (vsp >= 2880).fillna(False).values
cv_of = (psp >= 2880).fillna(False).values
death = d.hosp_mort.astype(bool).values
y = resp_of | cv_of | renal.values | death
audit.update(resp_OF=int(resp_of.sum()), cv_OF=int(cv_of.sum()), renal_OF=int(renal.sum()), SAP_proxy=int(y.sum()))
of_p = (d.lab_pao2_min <= 63).values
of_s = (d.lab_scr_max > 1.92).values
of_v = ((vs <= 1440).fillna(False) | (d.intubated == 1) | (d.vent == 1)).values
of_c = (ps <= 1440).fillna(False).values
OF0 = of_p | of_s | of_v | of_c
audit.update(OF0_pao2=int(of_p.sum()), OF0_scr=int(of_s.sum()), OF0_vent=int(of_v.sum()), OF0_vaso=int(of_c.sum()), OF0_any=int(OF0.sum()), OF0_and_event=int((OF0 & y).sum()))
from f_marshall import pf_events, summarise
y_proxy, OF0_proxy24 = (y.copy(), OF0.copy())
audit.update(proxy_SAP=int(y_proxy.sum()), proxy_OF0_24h=int(OF0_proxy24.sum()))
H = lambda m: m / 60.0
pa = lab[lab.labname == 'paO2']
fi = lab[lab.labname == 'FiO2']
fio2_parts = [pd.DataFrame({'id': fi.patientunitstayid, 'h': H(fi.labresultoffset), 'value': fi.labresult})]
for ch in pd.read_csv(f'{E}/respiratoryCharting.csv.gz', usecols=['patientunitstayid', 'respchartoffset', 'respchartvaluelabel', 'respchartvalue'], chunksize=5000000, dtype={'respchartvalue': str}):
    ch = ch[ch.patientunitstayid.isin(ids) & ch.respchartvaluelabel.isin(['FiO2', 'FIO2 (%)'])]
    fio2_parts.append(pd.DataFrame({'id': ch.patientunitstayid, 'h': H(ch.respchartoffset), 'value': pd.to_numeric(ch.respchartvalue.str.replace('%', ''), errors='coerce')}))
ev_resp = pf_events(pd.DataFrame({'id': pa.patientunitstayid, 'h': H(pa.labresultoffset), 'value': pa.labresult}), pd.concat(fio2_parts, ignore_index=True))
rcv = rc[rc.ventendoffset > rc.ventstartoffset]
ev_vent = pd.concat([pd.DataFrame({'id': rcv.patientunitstayid, 'organ': 'resp', 'h0': H(rcv.ventstartoffset), 'h1': H(rcv.ventendoffset)}), pd.DataFrame({'id': mv.patientunitstayid, 'organ': 'resp', 'h0': H(mv.treatmentoffset), 'h1': H(mv.treatmentoffset)})])
ev_cv = pd.DataFrame({'id': inf.patientunitstayid, 'organ': 'cv', 'h0': H(inf.infusionoffset), 'h1': H(inf.infusionoffset)})
cr = lab[(lab.labname == 'creatinine') & (lab.labresult > 1.92)]
ev_ren = pd.DataFrame({'id': cr.patientunitstayid, 'organ': 'renal', 'h0': H(cr.labresultoffset), 'h1': H(cr.labresultoffset)})
mar = summarise(pd.concat([ev_resp, ev_vent, ev_cv, ev_ren], ignore_index=True), ids, pd.Series(d.hosp_mort.astype(bool).values, index=d.index)).reindex(d.index)
y = mar.persOF.values
OF0 = mar.OF0_t0.values
OF0_rule = mar.OF0_rule.values
audit.update(endpoint='Marshall persistent OF (>=3 consecutive ICU days or in-hospital death with OF)', M_persOF=int(y.sum()), M_pers_resp=int(mar.pers_resp.sum()), M_pers_cv=int(mar.pers_cv.sum()), M_pers_renal=int(mar.pers_renal.sum()), M_death_with_OF=int(mar.death_with_OF.sum()), M_OF0_t0=int(OF0.sum()), M_OF0_rule=int(OF0_rule.sum()), M_OF0_t0_and_event=int((OF0 & y).sum()), M_OF0_rule_and_event=int((OF0_rule & y).sum()), M_patients_with_ABG=int(pa.patientunitstayid.nunique()), M_events_proxy_and_marshall=int((y & y_proxy).sum()))
audit.update(SAP_proxy=int(y.sum()), OF0_any=int(OF0.sum()), OF0_and_event=int((OF0 & y).sum()))
s = pd.DataFrame(index=d.index)
s['temp'] = d.temperature
s['map'] = d.meanbp
s['hr'] = d.heartrate
s['rr'] = d.respiratoryrate
s['pao2'] = d.pao2.fillna(d.lab_pao2_min)
s['paco2'] = d.pco2
s['ph'] = d.ph
s['na'] = d.sodium
s['cr_mgdl'] = d.creatinine.fillna(d.lab_scr_max)
s['hct_pct'] = d.hematocrit
s['wbc'] = d.wbc.fillna(d.lab_wbc_max)
s['age'] = d.age_num
gcs = d.eyes + d.motor + d.verbal
s['gcs'] = np.where(d.meds == 1, np.nan, gcs)
s['k'] = np.nan
kp = pd.concat([_pts(d.k_min, AP2['k']), _pts(d.k_max, AP2['k'])], axis=1).max(axis=1)
d['APACHE2'] = apache2(s, fio2=d.fio2 / 100) + kp.values
pv = pd.read_csv(f'{E}/apachePredVar.csv.gz')
pv = pv[pv.patientunitstayid.isin(ids)].drop_duplicates('patientunitstayid').set_index('patientunitstayid')
chr_any = (pv[['aids', 'hepaticfailure', 'lymphoma', 'metastaticcancer', 'leukemia', 'immunosuppression', 'cirrhosis']] == 1).any(axis=1)
chp = np.where(chr_any, np.where(pv.electivesurgery == 1, 2, 5), 0)
chp = pd.Series(chp, index=pv.index).reindex(d.index).fillna(0)
audit.update(APACHE_chronic_any=int((chp > 0).sum()), APACHE_predvar_available=int(len(pv)))
d['APACHE2_nochronic'] = d.APACHE2
d['APACHE2'] = d.APACHE2 + chp.values
d['SIRS'] = sirs(s.temp, s.hr, s.rr, s.wbc, s.paco2).values
g = pd.DataFrame({'age': s.age > 55, 'wbc': s.wbc > 15, 'glu': d.lab_glu_max > 180, 'bun': d.lab_bun_max > 44.8, 'pao2': s.pao2 < 60, 'ca': d.lab_ca_min < 8.0, 'alb': d.lab_alb_min < 3.2})
d['Glasgow7'] = g.sum(axis=1)
bun = d.bun.fillna(d.lab_bun_max)
d['BISAP4'] = (bun > 25).astype(int) + (s.gcs < 15).astype(int) + (d.SIRS >= 2).astype(int) + (s.age > 60).astype(int)
crp150 = d.crp_mgL > 150
hyp = pd.Series(of_p, index=d.index)
rules = {'SIRS>=2 (Auxora)': d.SIRS >= 2, 'SIRS>=2 + hypoxaemia (Auxora ph2)': (d.SIRS >= 2) & hyp, 'BISAP>=3 (4-item, lower bound)': d.BISAP4 >= 3, 'APACHE II>=8': d.APACHE2 >= 8, 'Glasgow>=3 (7-item)': d.Glasgow7 >= 3, 'CRP>150 (n measured small)': crp150, 'APACHE>=8 or Glasgow>=3 or CRP>150 (PYTRHON/APEC)': (d.APACHE2 >= 8) | (d.Glasgow7 >= 3) | crp150, 'APACHE>=8 and CRP>150 (balanced-fluid)': (d.APACHE2 >= 8) & crp150, 'APACHE>=7 or Marshall>=2 (COX-2 Gut 2025)': (d.APACHE2 >= 7) | pd.Series(OF0_rule, index=d.index), 'All-comers (GOULASH)': pd.Series(True, index=d.index), 'All-comers without OF at entry (WATERFALL)': pd.Series(~OF0, index=d.index)}
rules = {k: v.values for k, v in rules.items()}
m = rule_metrics('eicu', rules, y, OF0, death)
save(m, 'f20_eicu_rule_metrics.csv')
core = {k: rules[k] for k in ['SIRS>=2 (Auxora)', 'BISAP>=3 (4-item, lower bound)', 'APACHE II>=8', 'Glasgow>=3 (7-item)']}
save(jaccard_matrix(core), 'f20_eicu_jaccard.csv')
save(combo_counts(core, y), 'f20_eicu_upset_counts.csv')
anyr = np.logical_or.reduce(list(core.values()))
audit['events_missed_by_all_core_rules'] = int((y & ~anyr).sum())
audit['n_hospitals'] = int(d.hospitalid.nunique())
dist = {c: d[c].describe().round(2).to_dict() for c in ['APACHE2', 'SIRS', 'Glasgow7', 'BISAP4']}
json.dump(dict(audit=audit, score_distribution=dist), open(os.path.join(P.RES, 'f20_eicu_audit.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
pd.set_option('display.width', 250)
print(json.dumps(audit, ensure_ascii=False))
print(pd.DataFrame(dist).T)
cols = ['rule', 'n_flag', 'pct_flag', 'pct_flag_with_OF0', 'PPV', 'sensitivity', 'pct_events_already_OF0', 'PPV_noOF0', 'N_per_arm_RRR25', 'N_per_arm_RRR25_noOF0', 'mortality_flag']
print(m[cols].round(3).to_string(index=False))
print(jaccard_matrix(core).round(2).to_string())
rc_l = rc[rc.ventstartoffset > 1440]
mv_l = mv[mv.treatmentoffset > 1440]
vsp_l = pd.concat([rc_l.groupby('patientunitstayid').apply(lambda g: g.ventendoffset.max() - g.ventstartoffset.min()), mv_l.groupby('patientunitstayid').treatmentoffset.agg(lambda s: s.max() - s.min())], axis=1).max(axis=1).reindex(d.index)
inf_l = inf[inf.infusionoffset > 1440]
psp_l = inf_l.groupby('patientunitstayid').infusionoffset.agg(lambda s: s.max() - s.min()).reindex(d.index)
scr_e = lab[(lab.labname == 'creatinine') & (lab.labresultoffset >= -360) & (lab.labresultoffset <= 1440)]
hi0 = scr_e[scr_e.labresult >= 1.9].patientunitstayid.unique()
scr_l = scr14[scr14.labresultoffset > 1440]
ren_l = scr_l.groupby('patientunitstayid').labresultoffset.agg(lambda s: s.max() - s.min() >= 2880)
ren_l = ren_l.reindex(d.index).fillna(False).astype(bool) & ~d.index.isin(hi0)
resp_n = (vsp_l >= 2880).fillna(False).values & ~of_v
cv_n = (psp_l >= 2880).fillna(False).values & ~of_c
y_new_proxy = resp_n | cv_n | ren_l.values
y_new = y & ~OF0_rule
audit.update(S1_newOF=int(y_new.sum()), S1_resp=int(resp_n.sum()), S1_cv=int(cv_n.sum()), S1_renal=int(ren_l.sum()), S1_newOF_in_noOF0=int((y_new & ~OF0).sum()))
m1 = rule_metrics('eicu[S1 new-onset OF>24h]', rules, y_new, OF0, death)
dx = pd.read_csv(f'{E}/diagnosis.csv.gz', usecols=['patientunitstayid', 'diagnosisstring'])
ph = pd.read_csv(f'{E}/pastHistory.csv.gz', usecols=['patientunitstayid', 'pasthistorypath'])
ckd_ids = set(dx[dx.patientunitstayid.isin(ids) & dx.diagnosisstring.str.contains('chronic kidney disease|renal failure/chronic|ESRD|end stage renal', case=False, na=False)].patientunitstayid) | set(ph[ph.patientunitstayid.isin(ids) & ph.pasthistorypath.str.contains('Renal Insufficiency|Renal Failure|dialysis', case=False, na=False)].patientunitstayid)
keep = ~d.index.isin(ckd_ids)
audit['S2_CKD_excluded'] = int((~keep).sum())
m2 = rule_metrics('eicu[S2 no CKD]', {k: v[keep] for k, v in rules.items()}, y[keep], OF0[keep], death[keep])
m3 = rule_metrics('eicu[S1+S2]', {k: v[keep] for k, v in rules.items()}, y_new[keep], OF0[keep], death[keep])
m4 = rule_metrics('eicu[OF0 rule window 24h]', rules, y, OF0_rule, death)
m5 = rule_metrics('eicu[organ-support proxy endpoint]', rules, y_proxy, OF0, death)
m6 = rule_metrics('eicu[proxy endpoint, old OF0 24h]', rules, y_proxy, OF0_proxy24, death)
save(pd.concat([m1, m2, m3, m4, m5, m6]), 'f20_eicu_rule_metrics_sens.csv')
json.dump(dict(audit=audit, score_distribution=dist), open(os.path.join(P.RES, 'f20_eicu_audit.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in audit.items() if k.startswith('S')}))
print(pd.concat([m1, m2, m3, m4, m5, m6])[['db'] + cols].round(3).to_string(index=False))
from f_common import score_freq
save(score_freq('eicu', {'APACHE II': d.APACHE2, 'SIRS': d.SIRS, 'Glasgow': d.Glasgow7, 'BISAP': d.BISAP4}, {'y': y, 'OF0': OF0, 'y_new': y_new, 'OF0_rule': OF0_rule}), 'f20_eicu_score_freq.csv')
from f_robust import robust, pf_stats
ev_src = pd.concat([ev_resp.assign(src='pf'), ev_vent.assign(src='vent', imp=False), ev_cv.assign(src='vaso', imp=False), ev_ren.assign(src='scr', imp=False)], ignore_index=True)
cr_all_e = lab[lab.labname == 'creatinine']
meas_e = pd.concat([pd.DataFrame({'id': pa.patientunitstayid, 'organ': 'resp', 'h': H(pa.labresultoffset)}), pd.DataFrame({'id': cr_all_e.patientunitstayid, 'organ': 'renal', 'h': H(cr_all_e.labresultoffset)})])
pt = pd.read_csv(f'{E}/patient.csv.gz', usecols=['patientunitstayid', 'unitdischargeoffset'])
los_e = pt[pt.patientunitstayid.isin(ids)].drop_duplicates('patientunitstayid').set_index('patientunitstayid').unitdischargeoffset / 60.0
rob, chk = robust('eicu', ev_src, ids, pd.Series(d.hosp_mort.astype(bool).values, index=d.index), meas_e, los_e)
assert (chk.reindex(d.index).values == y).all()
rob = pd.concat([rob, pf_stats('eicu', pd.DataFrame({'id': pa.patientunitstayid, 'h': H(pa.labresultoffset), 'value': pa.labresult}), pd.concat(fio2_parts, ignore_index=True))])
rob['pct'] = (rob.n / rob.denom.where(rob.denom > 0)).round(4)
save(rob, 'f56_robust_eicu.csv')
print(rob.to_string(index=False))
from f_common import completeness
save(completeness('eicu', {'Temperature': s.temp, 'Heart rate': s.hr, 'Respiratory rate': s.rr, 'Blood pressure': s['map'], 'White cell count': s.wbc, 'Haematocrit': s.hct_pct, 'Sodium': s['na'], 'Potassium': d.k_min, 'Creatinine': s.cr_mgdl, 'Urea/BUN': bun, 'Glucose': d.lab_glu_max, 'Calcium': d.lab_ca_min, 'Albumin': d.lab_alb_min, 'CRP': d.crp_mgL, 'pH': s.ph, 'PaO2': s.pao2, 'PaCO2': s.paco2, 'FiO2': d.fio2, 'GCS': gcs, 'GCS assessable (not sedated)': s.gcs}), 'f57_completeness_eicu.csv')
ev_all = pd.concat([ev_resp, ev_vent, ev_cv, ev_ren], ignore_index=True)

def _of_by(evx, hi):
    return set(evx[(evx.h0 <= hi) & (evx.h1 >= -6)].id.unique())
evw = ev_all[(ev_all.h1 >= -6) & (ev_all.h0 < 14 * 24)]
first_h = evw.assign(hh=evw.h0.clip(lower=-6)).groupby('id').hh.min()
pt2 = pd.read_csv(f'{E}/patient.csv.gz', usecols=['patientunitstayid', 'hospitaldischargeoffset', 'hospitaldischargestatus'])
pt2 = pt2[pt2.patientunitstayid.isin(ids)].drop_duplicates('patientunitstayid').set_index('patientunitstayid')
pt = pd.DataFrame(index=d.index)
pt['y'] = y
pt['y_new'] = y_new
pt['y_proxy'] = y_proxy
pt['death'] = death
for hi in (1, 6, 12, 24):
    pt[f'OF0_h{hi}'] = d.index.isin(_of_by(ev_all, hi))
assert (pt.OF0_h1.values == OF0).all() and (pt.OF0_h24.values == OF0_rule).all()
pt['anyOF14'] = mar.anyOF14.values
pt['pers_organ'] = mar[['pers_resp', 'pers_cv', 'pers_renal']].any(axis=1).values
pt['first_OF_h'] = first_h.reindex(d.index).values
pt['icu_out_h'] = los_e.reindex(d.index).values
pt['death_h'] = np.where(death, (pt2.hospitaldischargeoffset / 60.0).reindex(d.index).values, np.nan)
for k in ('APACHE2', 'SIRS', 'Glasgow7', 'BISAP4'):
    pt[k] = d[k].values
for k, v in rules.items():
    pt['R|' + k] = np.asarray(v)
miss = lambda *s: np.logical_and.reduce([np.asarray(pd.Series(x).notna()) for x in s])
pt['cc_APACHE2'] = miss(s.temp, s['map'], s.hr, s.rr, s.pao2, s.ph, s['na'], d.k_min, s.cr_mgdl, s.hct_pct, s.wbc, s.gcs)
pt['cc_SIRS'] = miss(s.temp, s.hr, s.rr, s.wbc)
pt['cc_Glasgow7'] = miss(s.wbc, d.lab_glu_max, d.lab_bun_max, s.pao2, d.lab_ca_min, d.lab_alb_min)
pt['cc_BISAP4'] = miss(bun, s.gcs) & pt.cc_SIRS.values
pt['fio2_measured'] = d.fio2.notna().values
pt['crp_measured'] = d.crp_mgL.notna().values
OUT = os.path.join(P.DATA, 'r1_pt_eicu.csv.gz')
pt.to_csv(OUT + '.tmp', compression='gzip')
os.replace(OUT + '.tmp', OUT)
print('R1 dump', len(pt))
