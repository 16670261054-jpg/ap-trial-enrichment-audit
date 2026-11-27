# -*- coding: utf-8 -*-
"""Local ward cohort (n = 1343): rule reconstruction from admission values, persistent organ failure from the
recorded duration or dated daily values, organ failure on admission, rule metrics and sensitivity analyses.
APACHE II without chronic health points; mental status from the BISAP record. Needs LOCAL_XLSX (not public)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paths as P
import sys, os, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from helpers import of_days
from helpers import to_num
from f_common import apache2, sirs, rule_metrics, jaccard_matrix, combo_counts, save
sys.stdout.reconfigure(encoding='utf-8')
XLP = P.LOCAL_XLSX
xl = pd.ExcelFile(XLP)
f = xl.parse('2017-2021胰腺炎数据最终版', header=None, skiprows=2)
f = f[f[0].notna()].reset_index(drop=True)
assert len(f) == 1343
C = {'key': 2, 'age': 4, 'temp': 11, 'hr': 12, 'rr': 13, 'sbp': 17, 'dbp': 18, 'sev': 31, 'alb': 59, 'urea': 67, 'scr': 68, 'k': 71, 'na': 72, 'ca': 76, 'wbc': 86, 'hct': 99, 'crp': 108, 'ph': 112, 'paco2': 113, 'pao2': 114, 'glu': 124, 'death': 54, 'icu': 53, 'of_resp': 35, 'of_cv': 36, 'of_renal': 37}
d = pd.DataFrame({k: f[i] for k, i in C.items()})
for k in C:
    if k not in ('key', 'sev', 'death', 'icu', 'of_resp', 'of_cv', 'of_renal'):
        d[k] = d[k].map(to_num)
d['key'] = d['key'].astype(str).str.strip()
audit = {}
h = d['hct']
audit['hct_fraction_x100'] = int((h < 1).sum())
audit['hct_set_missing'] = int(((h >= 1) & (h < 10) | (h >= 70)).sum())
d['hct_pct'] = np.where(h < 1, h * 100, np.where((h >= 10) & (h < 70), h, np.nan))
a = d['alb']
audit['alb_gdl_x10'] = int((a < 10).sum())
audit['alb_set_missing'] = int((a > 60).sum())
d['alb'] = np.where(a < 10, a * 10, np.where(a > 60, np.nan, a))
for k, lo in (('na', 100), ('ph', 6.5), ('temp', 30)):
    audit[f'{k}_set_missing'] = int((d[k] < lo).sum())
    d.loc[d[k] < lo, k] = np.nan
bis = xl.parse('bisap评分')
qs = xl.parse('qSOFA评分')
assert (bis['姓名'].astype(str).str.strip() == qs['姓名'].astype(str).str.strip()).all()
sc = pd.DataFrame({'key': qs['住院号'].astype(str).str.strip(), 'BISAP': bis['bisap评分'].map(to_num).values, 'mental': bis['精神受损'].map(to_num).values, 'peff': bis['胸腔积液'].map(to_num).values}).drop_duplicates('key')
d = d.merge(sc, on='key', how='left')
dup = d.key.duplicated(keep=False)
d.loc[dup, ['BISAP', 'mental', 'peff']] = np.nan
audit['N'] = len(d)
audit['dup_key_rows'] = int(dup.sum())
audit['BISAP_available'] = int(d.BISAP.notna().sum())
sev = d.sev.astype(str).str.strip()
sap_grade = (sev == '重').values
for c, o in (('of_resp', 'resp'), ('of_cv', 'cv'), ('of_renal', 'renal')):
    d[c + '_d'] = d[c].map(lambda x: of_days(x, o))
ofmax = d[['of_resp_d', 'of_cv_d', 'of_renal_d']].max(axis=1)
y = (ofmax > 2).values
y_2d = (ofmax >= 2).values
death = (d.death.astype(str).str.strip() == '死亡').values
audit['SAP'] = int(y.sum())
audit['death'] = int(death.sum())
audit['SAP_grade_old'] = int(sap_grade.sum())
audit['persOF_and_SAPgrade'] = int((y & sap_grade).sum())
audit['persOF_2d'] = int(y_2d.sum())
assert audit['SAP'] == 200, audit['SAP']
d['map'] = (d.sbp + 2 * d.dbp) / 3
d['cr_mgdl'] = d.scr / 88.4
d['gcs'] = np.where(d.mental >= 1, 14, 15)
d['APACHE2'] = apache2(d)
d['SIRS'] = sirs(d.temp, d.hr, d.rr, d.wbc, d.paco2)
g = pd.DataFrame({'age': d.age > 55, 'wbc': d.wbc > 15, 'glu': d.glu > 10, 'urea': d.urea > 16, 'pao2': d.pao2 < 60, 'ca': d.ca < 2.0, 'alb': d.alb < 32})
d['Glasgow7'] = g.sum(axis=1)
d['BISAP_sheet'] = d.BISAP
d['BISAP'] = (d.urea > 8.9).astype(int) + (d.mental >= 1).astype(int) + (d.SIRS >= 2).astype(int) + (d.age > 60).astype(int) + (d.peff >= 1).astype(int)
audit['BISAP_sheet_ge3'] = int((d.BISAP_sheet >= 3).sum())
audit['BISAP_recalc_ge3'] = int((d.BISAP >= 3).sum())
OF0 = ((d.sbp < 90) | (d.pao2 <= 63) | (d.scr > 170)).values
audit['OF0_E1'] = int(OF0.sum())
audit['OF0_and_SAP'] = int((OF0 & y).sum())
audit['CRP_measured'] = int(d.crp.notna().sum())
audit['PaO2_measured'] = int(d.pao2.notna().sum())
audit['SIRS_components_complete'] = int(d[['temp', 'hr', 'rr', 'wbc']].notna().all(axis=1).sum())
crp150 = d.crp > 150
hypox = d.pao2 <= 63
rules = {'SIRS>=2 (Auxora)': d.SIRS >= 2, 'SIRS>=2 + hypoxaemia (Auxora ph2)': (d.SIRS >= 2) & hypox, 'BISAP>=3': d.BISAP >= 3, 'APACHE II>=8': d.APACHE2 >= 8, 'Glasgow>=3 (7-item)': d.Glasgow7 >= 3, 'CRP>150': crp150, 'APACHE>=8 or Glasgow>=3 or CRP>150 (PYTRHON/APEC)': (d.APACHE2 >= 8) | (d.Glasgow7 >= 3) | crp150, 'APACHE>=8 and CRP>150 (balanced-fluid)': (d.APACHE2 >= 8) & crp150, 'APACHE>=7 or Marshall>=2 (COX-2 Gut 2025)': (d.APACHE2 >= 7) | pd.Series(OF0), 'All-comers (GOULASH)': pd.Series(True, index=d.index), 'All-comers without OF at entry (WATERFALL)': pd.Series(~OF0, index=d.index)}
m = rule_metrics('local', rules, y, OF0, death)
save(m, 'f10_local_rule_metrics.csv')
sub_rows = []
for lab, mask in (('CRP_measured', d.crp.notna().values), ('PaO2_measured', d.pao2.notna().values)):
    mm = rule_metrics(f'local[{lab}]', {k: pd.Series(v).values[mask] for k, v in rules.items()}, y[mask], OF0[mask], death[mask])
    sub_rows.append(mm)
sub_rows.append(rule_metrics('local[persOF>=2d]', rules, y_2d, OF0, death))
sub_rows.append(rule_metrics('local[old SAP grade]', rules, sap_grade, OF0, death))
save(pd.concat(sub_rows), 'f10_local_rule_metrics_sensitivity.csv')
core = {k: rules[k] for k in ['SIRS>=2 (Auxora)', 'BISAP>=3', 'APACHE II>=8', 'Glasgow>=3 (7-item)', 'CRP>150']}
save(jaccard_matrix(core), 'f10_local_jaccard.csv')
save(combo_counts(core, y), 'f10_local_upset_counts.csv')
anyr = np.logical_or.reduce([pd.Series(v).fillna(False).values for v in core.values()])
audit['SAP_missed_by_all_core_rules'] = int((y & ~anyr).sum())
dist = {s: d[s].describe().round(2).to_dict() for s in ['APACHE2', 'SIRS', 'Glasgow7', 'BISAP', 'BISAP_sheet']}
json.dump(dict(audit=audit, score_distribution=dist), open(os.path.join(P.RES, 'f10_local_audit.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
pd.set_option('display.width', 250)
print(json.dumps(audit, ensure_ascii=False))
print(pd.DataFrame(dist).T)
cols = ['rule', 'n_flag', 'pct_flag', 'pct_flag_with_OF0', 'PPV', 'sensitivity', 'pct_events_already_OF0', 'PPV_noOF0', 'N_per_arm_RRR25', 'N_per_arm_RRR25_noOF0', 'mortality_flag']
print(m[cols].round(3).to_string(index=False))
print(jaccard_matrix(core).round(2))
from f_common import score_freq
save(score_freq('local', {'APACHE II': d.APACHE2, 'SIRS': d.SIRS, 'Glasgow': d.Glasgow7, 'BISAP': d.BISAP}, {'y': y, 'OF0': OF0}), 'f10_local_score_freq.csv')
from f_common import completeness
save(completeness('local', {'Temperature': d.temp, 'Heart rate': d.hr, 'Respiratory rate': d.rr, 'Blood pressure': d.sbp, 'White cell count': d.wbc, 'Haematocrit': d.hct_pct, 'Sodium': d.na, 'Potassium': d.k, 'Creatinine': d.scr, 'Urea/BUN': d.urea, 'Glucose': d.glu, 'Calcium': d.ca, 'Albumin': d.alb, 'CRP': d.crp, 'pH': d.ph, 'PaO2': d.pao2, 'PaCO2': d.paco2, 'Mental status': d.mental, 'Pleural effusion': d.peff}), 'f57_completeness_local.csv')
pt = pd.DataFrame(index=d.index)
pt['y'] = y
pt['OF0_h1'] = OF0
pt['death'] = death
for k in ('APACHE2', 'SIRS', 'Glasgow7', 'BISAP'):
    pt[k] = d[k].values
for k, v in rules.items():
    pt['R|' + k] = pd.Series(v).fillna(False).astype(bool).values
miss = lambda *cols: d[list(cols)].notna().all(axis=1).values
pt['cc_APACHE2'] = miss('temp', 'sbp', 'dbp', 'hr', 'rr', 'pao2', 'ph', 'na', 'k', 'scr', 'hct_pct', 'wbc', 'mental')
pt['cc_SIRS'] = miss('temp', 'hr', 'rr', 'wbc')
pt['cc_Glasgow7'] = miss('wbc', 'glu', 'urea', 'pao2', 'ca', 'alb')
pt['cc_BISAP'] = miss('urea', 'mental', 'peff') & pt.cc_SIRS.values
pt['crp_measured'] = d.crp.notna().values
pt['BISAP_no_peff'] = ((d.urea > 8.9).astype(int) + (d.mental >= 1).astype(int) + (d.SIRS >= 2).astype(int) + (d.age > 60).astype(int)).values
pt['R|PYTHON/APEC without CRP'] = ((d.APACHE2 >= 8) | (d.Glasgow7 >= 3)).values
sex = f[3].astype(str).str.strip().values
hct_hi = np.where(sex == '男', d.hct_pct >= 44, np.where(sex == '女', d.hct_pct >= 40, False))
pt['R|CARPO approx (SIRS>=2 + Hct or pleural effusion)'] = (d.SIRS >= 2).values & (hct_hi | (d.peff >= 1).values)
pt['sex_known'] = np.isin(sex, ['男', '女'])
OUT = os.path.join(P.DATA, 'r1_pt_local.csv.gz')
pt.to_csv(OUT + '.tmp', compression='gzip')
os.replace(OUT + '.tmp', OUT)
print('R1 dump', len(pt))
