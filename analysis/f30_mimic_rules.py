# -*- coding: utf-8 -*-
"""MIMIC-IV cohorts: hospital cohort (n = 4440; laboratory-based rules, organ-support end point) and ICU cohort
(n = 824; first-24-h scores with chronic health points from ICD codes, modified Marshall end point), rule metrics,
sensitivity analyses and patient-level export for the revision analyses."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paths as P
import sys, os, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f_common import apache2, sirs, rule_metrics, jaccard_matrix, combo_counts, save, _pts, AP2
sys.stdout.reconfigure(encoding='utf-8')
M = P.MIMIC_DIR
DATA = P.COHORT_DIR
RESD = P.RES
coh = pd.read_csv(f'{DATA}/mimic_cohort_augmented.csv', parse_dates=['admittime'])
hadm = set(coh.hadm_id)
audit = {'N': len(coh), 'SAP_proxy': int(coh.SAP_proxy.sum()), 'death': int(coh.death.sum())}
pe = pd.read_csv(f'{M}/icu/procedureevents.csv.gz', usecols=['hadm_id', 'itemid', 'starttime'], parse_dates=['starttime'])
vent_start = pe[pe.itemid == 225792].groupby('hadm_id').starttime.min()
VASO = [221906, 221289, 221662, 221749, 222315]
iv = pd.read_csv(f'{M}/icu/inputevents.csv.gz', usecols=['hadm_id', 'itemid', 'starttime'], parse_dates=['starttime'])
vaso_start = iv[iv.itemid.isin(VASO)].groupby('hadm_id').starttime.min()
bg = pd.read_csv(f'{DATA}/mimic_bloodgas_po2_timed.csv.gz', parse_dates=['charttime'])
bg['hadm_id'] = bg.hadm_id.astype(int)
spec = bg[bg.itemid == 52033][['specimen_id', 'value']].rename(columns={'value': 'spec'})
po2 = bg[(bg.itemid == 50821) & bg.valuenum.notna()].merge(spec, on='specimen_id', how='left')
po2 = po2[po2.spec.astype(str).str.upper().str.startswith('ART')][['hadm_id', 'charttime', 'valuenum']]
dl = pd.read_csv(f'{M}/hosp/d_labitems.csv.gz')
CRP_IDS = dl[dl.label.str.contains('C-Reactive', case=False, na=False)].itemid.tolist()
LI = {51301: 'wbc', 51300: 'wbc', 50931: 'glu', 51006: 'bun', 50893: 'ca', 50862: 'alb', 50912: 'scr'}
LI.update({i: 'crp' for i in CRP_IDS})
LCACHE = os.path.join(P.DATA, 'mimic_lab_f30.csv.gz')
if os.path.exists(LCACHE):
    lab = pd.read_csv(LCACHE)
else:
    parts = []
    for ch in pd.read_csv(f'{M}/hosp/labevents.csv.gz', usecols=['hadm_id', 'itemid', 'charttime', 'valuenum'], chunksize=5000000):
        ch = ch[ch.itemid.isin(LI) & ch.hadm_id.notna() & ch.valuenum.notna()]
        ch = ch[ch.hadm_id.astype(int).isin(hadm)]
        if len(ch):
            parts.append(ch)
    lab = pd.concat(parts, ignore_index=True)
    lab.to_csv(LCACHE + '.tmp', index=False, compression='gzip')
    os.replace(LCACHE + '.tmp', LCACHE)
lab['hadm_id'] = lab.hadm_id.astype(int)
lab['charttime'] = pd.to_datetime(lab.charttime)
lab['v'] = lab.itemid.map(LI)
lab = lab.merge(coh[['hadm_id', 'admittime']], on='hadm_id')
lab['h'] = (lab.charttime - lab.admittime).dt.total_seconds() / 3600
w = lab[(lab.h >= -6) & (lab.h <= 24)]
mn = w.groupby(['hadm_id', 'v']).valuenum.min().unstack()
mx = w.groupby(['hadm_id', 'v']).valuenum.max().unstack()
p2 = po2.merge(coh[['hadm_id', 'admittime']], on='hadm_id')
p2 = p2[((p2.charttime - p2.admittime).dt.total_seconds() / 3600).between(-6, 24)]
c = coh.set_index('hadm_id')
c['pao2_min'] = p2.groupby('hadm_id').valuenum.min()
c['pao2_first'] = p2.sort_values('charttime').groupby('hadm_id').valuenum.first()
for k, src in (('wbc_max', mx.get('wbc')), ('glu_max', mx.get('glu')), ('bun_max', mx.get('bun')), ('ca_min', mn.get('ca')), ('alb_min', mn.get('alb')), ('crp_max', mx.get('crp'))):
    c[k] = src
audit['A_CRP_measured_window'] = int(c.crp_max.notna().sum())
for k in ['wbc_max', 'glu_max', 'bun_max', 'ca_min', 'alb_min', 'pao2_min']:
    audit[f'A_{k}_measured'] = int(c[k].notna().sum())
vh = (pd.Series(c.index.map(vent_start), index=c.index) - c.admittime).dt.total_seconds() / 3600
ph_ = (pd.Series(c.index.map(vaso_start), index=c.index) - c.admittime).dt.total_seconds() / 3600
OF0_A_24 = ((c.pao2_first <= 63) | (c.SCr > 170) | (vh <= 24) | (ph_ <= 24)).values
p2t = po2.merge(coh[['hadm_id', 'admittime']], on='hadm_id')
p2t = p2t[((p2t.charttime - p2t.admittime).dt.total_seconds() / 3600).between(-6, 1)]
scr_t = lab[(lab.v == 'scr') & lab.h.between(-6, 1)].groupby('hadm_id').valuenum.max()
OF0_A = ((pd.Series(c.index.map(p2t.groupby('hadm_id').valuenum.min()), index=c.index) <= 63) | (pd.Series(c.index.map(scr_t), index=c.index) > 1.92) | (vh <= 1) | (ph_ <= 1)).values
y_A = c.SAP_proxy.astype(bool).values
dA = c.death.astype(bool).values
gA = pd.DataFrame({'age': c.age > 55, 'wbc': c.wbc_max > 15, 'glu': c.glu_max > 180, 'bun': c.bun_max > 44.8, 'pao2': c.pao2_min < 60, 'ca': c.ca_min < 8.0, 'alb': c.alb_min < 3.2})
c['Glasgow7'] = gA.sum(axis=1)
crpA = c.crp_max > 150
rulesA = {'Glasgow>=3 (7-item)': (c.Glasgow7 >= 3).values, 'CRP>150': crpA.values, 'Glasgow>=3 or CRP>150 (PYTRHON/APEC lab-only lower bound)': ((c.Glasgow7 >= 3) | crpA).values, 'ICU admission (setting)': c.icu_admission.astype(bool).values, 'All-comers (GOULASH)': np.ones(len(c), bool), 'All-comers without OF at entry (WATERFALL)': ~OF0_A}
mA = rule_metrics('mimic_hospital', rulesA, y_A, OF0_A, dA)
audit.update(A_OF0=int(OF0_A.sum()), A_OF0_and_event=int((OF0_A & y_A).sum()))
audit.update(A_OF0_24h=int(OF0_A_24.sum()), A_OF0_24h_and_event=int((OF0_A_24 & y_A).sum()))
icu = pd.read_csv(f'{M}/icu/icustays.csv.gz', usecols=['hadm_id', 'stay_id', 'intime'], parse_dates=['intime'])
icu = icu[icu.hadm_id.isin(hadm)].sort_values('intime').drop_duplicates('hadm_id')
CI = {220045: 'hr', 220210: 'rr', 224690: 'rr', 223762: 'tc', 223761: 'tf', 220052: 'map', 220181: 'map', 220050: 'sbp', 220179: 'sbp', 220739: 'eye', 223900: 'verbal', 223901: 'motor', 223835: 'fio2', 220224: 'pao2', 220235: 'paco2', 223830: 'ph', 220645: 'na', 227442: 'k', 220615: 'cr', 220545: 'hct', 220546: 'wbc', 225624: 'bun'}
t0 = dict(zip(icu.stay_id, icu.intime))
CCACHE = os.path.join(P.DATA, 'mimic_chart_f30.csv.gz')
parts = []
for ch in [] if os.path.exists(CCACHE) else pd.read_csv(f'{M}/icu/chartevents.csv.gz', usecols=['stay_id', 'itemid', 'charttime', 'valuenum'], chunksize=5000000):
    ch = ch[ch.stay_id.isin(t0.keys()) & ch.itemid.isin(CI) & ch.valuenum.notna()]
    if ch.empty:
        continue
    ch = ch.copy()
    ch['charttime'] = pd.to_datetime(ch.charttime)
    ch['h'] = (ch.charttime - ch.stay_id.map(t0)).dt.total_seconds() / 3600
    parts.append(ch[(ch.h >= -6) & (ch.h <= 24)])
if os.path.exists(CCACHE):
    ce = pd.read_csv(CCACHE)
else:
    ce = pd.concat(parts, ignore_index=True)[['stay_id', 'itemid', 'h', 'valuenum']]
    ce.to_csv(CCACHE + '.tmp', index=False, compression='gzip')
    os.replace(CCACHE + '.tmp', CCACHE)
ce['v'] = ce.itemid.map(CI)
ce.loc[ce.v == 'tf', 'valuenum'] = (ce.loc[ce.v == 'tf', 'valuenum'] - 32) / 1.8
ce.loc[ce.v == 'tf', 'v'] = 'tc'
ce.loc[(ce.v == 'fio2') & (ce.valuenum > 1), 'valuenum'] /= 100
BOUND = {'hr': (0, 300), 'rr': (0, 80), 'tc': (25, 45), 'map': (10, 250), 'sbp': (20, 300), 'fio2': (0.21, 1), 'pao2': (10, 700), 'paco2': (5, 200), 'ph': (6.5, 8), 'na': (90, 200), 'k': (1, 12), 'cr': (0.1, 30), 'hct': (5, 75), 'wbc': (0, 500), 'bun': (1, 300), 'eye': (1, 4), 'verbal': (1, 5), 'motor': (1, 6)}
lo = ce.v.map(lambda k: BOUND[k][0])
hi = ce.v.map(lambda k: BOUND[k][1])
audit['B_chartevents_out_of_bound_dropped'] = int((~ce.valuenum.between(lo, hi)).sum())
ce = ce[ce.valuenum.between(lo, hi)]
cmn = ce.groupby(['stay_id', 'v']).valuenum.min().unstack()
cmx = ce.groupby(['stay_id', 'v']).valuenum.max().unstack()
B = icu.set_index('stay_id').join(c[['age', 'SAP_proxy', 'death']], on='hadm_id')
audit['coh_hadm_unique'] = bool(c.index.is_unique)
audit['B_index_unique'] = bool(B.index.is_unique)
assert B.index.is_unique and len(B) == icu.stay_id.nunique()

def worst(var):
    a_ = _pts(cmn.get(var).reindex(B.index), AP2[KEY[var]])
    b_ = _pts(cmx.get(var).reindex(B.index), AP2[KEY[var]])
    return pd.concat([a_, b_], axis=1).max(axis=1)
KEY = {'tc': 'temp', 'map': 'map', 'hr': 'hr', 'rr': 'rr', 'ph': 'ph', 'na': 'na', 'k': 'k', 'cr': 'cr_mgdl', 'hct': 'hct_pct', 'wbc': 'wbc'}
pts = sum((worst(v) for v in KEY))
pts += _pts(B.age, AP2['age'])
fio2max = cmx.get('fio2').reindex(B.index)
pao2min = cmn.get('pao2').reindex(B.index)
paco2min = cmn.get('paco2').reindex(B.index)
ox = _pts(pao2min, AP2['pao2'])
aado2 = fio2max * 713 - paco2min / 0.8 - pao2min
ox = ox.where(~(fio2max >= 0.5), _pts(aado2, AP2['aado2']))
gcs = (cmn.get('eye') + cmn.get('verbal') + cmn.get('motor')).reindex(B.index)
B['gcs'] = gcs
B['APACHE2'] = pts + ox + (15 - gcs.fillna(15))
dxc = pd.read_csv(f'{M}/hosp/diagnoses_icd.csv.gz', usecols=['hadm_id', 'icd_code'])
dxc = dxc[dxc.hadm_id.isin(hadm)]
CHR = '^(5712|5715|5722|K703|K746|K72|19[6-9]|C7[7-9]|C80|20[0-2]|C8[1-8]|20[4-8]|C9[1-5]|042|B20|V4511|Z992)'
chr_h = set(dxc[dxc.icd_code.astype(str).str.replace('.', '', regex=False).str.match(CHR)].hadm_id)
chpB = np.where(B.hadm_id.isin(chr_h), 5, 0)
audit.update(B_APACHE_chronic_any=int((chpB > 0).sum()))
B['APACHE2_nochronic'] = B.APACHE2
B['APACHE2'] = B.APACHE2 + chpB
B['SIRS'] = sirs(np.where(cmx.get('tc').reindex(B.index) > 38, cmx.get('tc').reindex(B.index), cmn.get('tc').reindex(B.index)), cmx.get('hr').reindex(B.index), cmx.get('rr').reindex(B.index), np.where(cmx.get('wbc').reindex(B.index) > 12, cmx.get('wbc').reindex(B.index), cmn.get('wbc').reindex(B.index)), paco2min).values
assert len(B.SIRS) == len(B)
bunB = cmx.get('bun').reindex(B.index)
B['BISAP4'] = (bunB > 25).astype(int) + (gcs < 15).astype(int) + (B.SIRS >= 2).astype(int) + (B.age > 60).astype(int)
labB = lab.merge(icu[['hadm_id', 'stay_id', 'intime']], on='hadm_id')
labB = labB[((labB.charttime - labB.intime).dt.total_seconds() / 3600).between(-6, 24)]
lmn = labB.groupby(['stay_id', 'v']).valuenum.min().unstack()
lmx = labB.groupby(['stay_id', 'v']).valuenum.max().unstack()
gB = pd.DataFrame({'age': B.age > 55, 'wbc': cmx.get('wbc').reindex(B.index) > 15, 'glu': lmx.get('glu').reindex(B.index) > 180, 'bun': bunB > 44.8, 'pao2': pao2min < 60, 'ca': lmn.get('ca').reindex(B.index) < 8.0, 'alb': lmn.get('alb').reindex(B.index) < 3.2})
B['Glasgow7'] = gB.sum(axis=1)
crpB = lmx.get('crp').reindex(B.index) > 150
audit['B_N_icu'] = len(B)
audit['B_CRP_measured'] = int(lmx.get('crp').reindex(B.index).notna().sum())
audit['B_SAP_proxy'] = int(B.SAP_proxy.sum())
audit['B_gcs_measured'] = int(gcs.notna().sum())
vhB = (B.hadm_id.map(vent_start) - B.intime).dt.total_seconds() / 3600
phB = (B.hadm_id.map(vaso_start) - B.intime).dt.total_seconds() / 3600
crmax = cmx.get('cr').reindex(B.index)
p2B = po2.merge(icu[['hadm_id', 'stay_id', 'intime']], on='hadm_id')
p2B = p2B[((p2B.charttime - p2B.intime).dt.total_seconds() / 3600).between(-6, 24)]
pao2B = pd.concat([p2B.groupby('stay_id').valuenum.min(), pao2min], axis=1).min(axis=1).reindex(B.index)
OF0_B = ((pao2B <= 63) | (crmax > 1.92) | (vhB <= 24) | (phB <= 24)).values
y_B = B.SAP_proxy.astype(bool).values
dB = B.death.astype(bool).values
audit.update(B_OF0=int(OF0_B.sum()), B_OF0_and_event=int((OF0_B & y_B).sum()))
from f_marshall import pf_events, summarise
y_B_proxy, OF0_B_proxy24 = (y_B.copy(), OF0_B.copy())
audit.update(B_proxy_SAP=int(y_B_proxy.sum()), B_proxy_OF0_24h=int(OF0_B_proxy24.sum()))
C14 = os.path.join(P.DATA, 'mimic_chart14_f30.csv.gz')
CI14 = {223835: 'fio2', 220224: 'pao2', 220615: 'cr'}
if os.path.exists(C14):
    c14 = pd.read_csv(C14)
else:
    parts14 = []
    for ch in pd.read_csv(f'{M}/icu/chartevents.csv.gz', usecols=['stay_id', 'itemid', 'charttime', 'valuenum'], chunksize=5000000):
        ch = ch[ch.stay_id.isin(t0.keys()) & ch.itemid.isin(CI14) & ch.valuenum.notna()]
        if ch.empty:
            continue
        ch = ch.copy()
        ch['h'] = (pd.to_datetime(ch.charttime) - ch.stay_id.map(t0)).dt.total_seconds() / 3600
        parts14.append(ch[(ch.h >= -6) & (ch.h < 14 * 24)][['stay_id', 'itemid', 'h', 'valuenum']])
    c14 = pd.concat(parts14, ignore_index=True)
    c14.to_csv(C14 + '.tmp', index=False, compression='gzip')
    os.replace(C14 + '.tmp', C14)
c14['v'] = c14.itemid.map(CI14)
hmap = dict(zip(icu.hadm_id, icu.stay_id))

def rel(df, tcol):
    x = df[df.hadm_id.isin(hmap)].copy()
    x['id'] = x.hadm_id.map(hmap)
    x['h'] = (pd.to_datetime(x[tcol]) - x.id.map(t0)).dt.total_seconds() / 3600
    return x
pa_lab = rel(po2, 'charttime')
pa_all = pd.concat([pd.DataFrame({'id': pa_lab.id, 'h': pa_lab.h, 'value': pa_lab.valuenum}), c14[c14.v == 'pao2'].rename(columns={'stay_id': 'id', 'valuenum': 'value'})[['id', 'h', 'value']]])
pa_all = pa_all[pa_all.value.between(10, 700)]
fi_all = c14[c14.v == 'fio2'].rename(columns={'stay_id': 'id', 'valuenum': 'value'})[['id', 'h', 'value']]
ev_resp = pf_events(pa_all, fi_all)
pe3 = rel(pd.read_csv(f'{M}/icu/procedureevents.csv.gz', usecols=['hadm_id', 'itemid', 'starttime', 'endtime']).query('itemid == 225792'), 'starttime')
pe3['h1'] = (pd.to_datetime(pe3.endtime) - pe3.id.map(t0)).dt.total_seconds() / 3600
iv3 = rel(pd.read_csv(f'{M}/icu/inputevents.csv.gz', usecols=['hadm_id', 'itemid', 'starttime', 'endtime']).pipe(lambda x: x[x.itemid.isin(VASO)]), 'starttime')
iv3['h1'] = (pd.to_datetime(iv3.endtime) - iv3.id.map(t0)).dt.total_seconds() / 3600
cr_lab = rel(lab[lab.v == 'scr'][['hadm_id', 'charttime', 'valuenum']], 'charttime')
cr_all = pd.concat([cr_lab[['id', 'h', 'valuenum']], c14[c14.v == 'cr'].rename(columns={'stay_id': 'id'})[['id', 'h', 'valuenum']]])
cr_all = cr_all[cr_all.valuenum > 1.92]
ev = pd.concat([ev_resp, pd.DataFrame({'id': pe3.id, 'organ': 'resp', 'h0': pe3.h, 'h1': pe3.h1}), pd.DataFrame({'id': iv3.id, 'organ': 'cv', 'h0': iv3.h, 'h1': iv3.h1}), pd.DataFrame({'id': cr_all.id, 'organ': 'renal', 'h0': cr_all.h, 'h1': cr_all.h})], ignore_index=True)
marB = summarise(ev, set(B.index), pd.Series(B.death.astype(bool).values, index=B.index)).reindex(B.index)
y_B = marB.persOF.values
OF0_B = marB.OF0_t0.values
OF0_B_rule = marB.OF0_rule.values
audit.update(B_endpoint='Marshall persistent OF (>=3 consecutive ICU days or in-hospital death with OF)', B_M_persOF=int(y_B.sum()), B_M_pers_resp=int(marB.pers_resp.sum()), B_M_pers_cv=int(marB.pers_cv.sum()), B_M_pers_renal=int(marB.pers_renal.sum()), B_M_death_with_OF=int(marB.death_with_OF.sum()), B_M_OF0_t0=int(OF0_B.sum()), B_M_OF0_rule=int(OF0_B_rule.sum()), B_M_OF0_t0_and_event=int((OF0_B & y_B).sum()), B_M_OF0_rule_and_event=int((OF0_B_rule & y_B).sum()), B_M_patients_with_ABG=int(pa_all.id.nunique()), B_M_events_proxy_and_marshall=int((y_B & y_B_proxy).sum()))
audit.update(B_SAP_proxy=int(y_B.sum()), B_OF0=int(OF0_B.sum()), B_OF0_and_event=int((OF0_B & y_B).sum()))
hypB = (pao2B <= 63).values
rulesB = {'SIRS>=2 (Auxora)': (B.SIRS >= 2).values, 'SIRS>=2 + hypoxaemia (Auxora ph2)': (B.SIRS >= 2).values & hypB, 'BISAP>=3 (4-item, lower bound)': (B.BISAP4 >= 3).values, 'APACHE II>=8': (B.APACHE2 >= 8).values, 'Glasgow>=3 (7-item)': (B.Glasgow7 >= 3).values, 'CRP>150 (n measured small)': crpB.values, 'APACHE>=8 or Glasgow>=3 or CRP>150 (PYTRHON/APEC)': ((B.APACHE2 >= 8) | (B.Glasgow7 >= 3) | crpB).values, 'APACHE>=8 and CRP>150 (balanced-fluid)': ((B.APACHE2 >= 8) & crpB).values, 'APACHE>=7 or Marshall>=2 (COX-2 Gut 2025)': (B.APACHE2 >= 7).values | OF0_B_rule, 'All-comers (GOULASH)': np.ones(len(B), bool), 'All-comers without OF at entry (WATERFALL)': ~OF0_B}
mB = rule_metrics('mimic_icu', rulesB, y_B, OF0_B, dB)
save(pd.concat([mA, mB]), 'f30_mimic_rule_metrics.csv')
core = {k: rulesB[k] for k in ['SIRS>=2 (Auxora)', 'BISAP>=3 (4-item, lower bound)', 'APACHE II>=8', 'Glasgow>=3 (7-item)']}
save(jaccard_matrix(core), 'f30_mimic_icu_jaccard.csv')
save(combo_counts(core, y_B), 'f30_mimic_icu_upset_counts.csv')
audit['B_events_missed_by_all_core_rules'] = int((y_B & ~np.logical_or.reduce(list(core.values()))).sum())
dist = {k: B[k].describe().round(2).to_dict() for k in ['APACHE2', 'SIRS', 'Glasgow7', 'BISAP4']}
dist['hospital_Glasgow7'] = c.Glasgow7.describe().round(2).to_dict()
json.dump(dict(audit=audit, score_distribution=dist), open(f'{RESD}/f30_mimic_audit.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
pd.set_option('display.width', 250)
print(json.dumps(audit, ensure_ascii=False))
print(pd.DataFrame(dist).T)
cols = ['db', 'rule', 'n_flag', 'pct_flag', 'pct_flag_with_OF0', 'PPV', 'sensitivity', 'pct_events_already_OF0', 'PPV_noOF0', 'N_per_arm_RRR25', 'N_per_arm_RRR25_noOF0', 'mortality_flag']
print(pd.concat([mA, mB])[cols].round(3).to_string(index=False))
print(jaccard_matrix(core).round(2).to_string())
pe2 = pd.read_csv(f'{M}/icu/procedureevents.csv.gz', usecols=['hadm_id', 'itemid', 'starttime', 'endtime'], parse_dates=['starttime', 'endtime'])
pe2 = pe2[(pe2.itemid == 225792) & pe2.hadm_id.isin(hadm)]
iv2 = pd.read_csv(f'{M}/icu/inputevents.csv.gz', usecols=['hadm_id', 'itemid', 'starttime', 'endtime'], parse_dates=['starttime', 'endtime'])
iv2 = iv2[iv2.itemid.isin(VASO) & iv2.hadm_id.isin(hadm)]
scr_all = lab[lab.v == 'scr'][['hadm_id', 'charttime', 'valuenum']]
dxm = pd.read_csv(f'{M}/hosp/diagnoses_icd.csv.gz', usecols=['hadm_id', 'icd_code'])
ckd_h = set(dxm[dxm.hadm_id.isin(hadm) & dxm.icd_code.astype(str).str.match('^(585|N18)')].hadm_id)

def new_of(t0s):
    out = pd.DataFrame(index=t0s.index)
    for nm, ev in (('resp', pe2), ('cv', iv2)):
        e = ev.assign(t0=ev.hadm_id.map(t0s)).dropna(subset=['t0'])
        hs = (e.starttime - e.t0).dt.total_seconds() / 3600
        early = set(e[hs <= 24].hadm_id)
        late = e[hs > 24].groupby('hadm_id').agg(s=('starttime', 'min'), e_=('endtime', 'max'))
        span = (late.e_ - late.s).dt.total_seconds() / 3600
        out[nm] = (span.reindex(out.index) >= 48).fillna(False) & ~out.index.isin(early)
    s = scr_all.assign(t0=scr_all.hadm_id.map(t0s)).dropna(subset=['t0'])
    s['h'] = (s.charttime - s.t0).dt.total_seconds() / 3600
    hi0 = set(s[(s.h >= -6) & (s.h <= 24) & (s.valuenum >= 1.9)].hadm_id)
    sl = s[(s.h > 24) & (s.h <= 14 * 24) & (s.valuenum >= 1.9)]
    rn = sl.groupby('hadm_id').h.agg(lambda x: x.max() - x.min() >= 48)
    out['renal'] = rn.reindex(out.index).fillna(False).astype(bool) & ~out.index.isin(hi0)
    out['any'] = out.resp | out.cv | out.renal
    return out
nA = new_of(c.admittime)
yA_new = nA['any'].values
nB = new_of(B.set_index('hadm_id').intime)
yB_new_proxy = nB['any'].reindex(B.hadm_id).values.astype(bool)
yB_new = y_B & ~OF0_B_rule
audit.update(S1_A_newOF=int(yA_new.sum()), S1_A_newOF_in_noOF0=int((yA_new & ~OF0_A).sum()), S1_B_newOF=int(yB_new.sum()), S1_B_newOF_in_noOF0=int((yB_new & ~OF0_B).sum()), S1_B_resp=int(nB.resp.sum()), S1_B_cv=int(nB.cv.sum()), S1_B_renal=int(nB.renal.sum()))
kA = ~c.index.isin(ckd_h)
kB = ~B.hadm_id.isin(ckd_h).values
audit.update(S2_A_CKD_excluded=int((~kA).sum()), S2_B_CKD_excluded=int((~kB).sum()))
sub = lambda R, k: {n: np.asarray(v)[k] for n, v in R.items()}
ms = pd.concat([rule_metrics('mimic_hospital[S1 new-onset OF>24h]', rulesA, yA_new, OF0_A, dA), rule_metrics('mimic_icu[S1 new-onset OF>24h]', rulesB, yB_new, OF0_B, dB), rule_metrics('mimic_hospital[S2 no CKD]', sub(rulesA, kA), y_A[kA], OF0_A[kA], dA[kA]), rule_metrics('mimic_icu[S2 no CKD]', sub(rulesB, kB), y_B[kB], OF0_B[kB], dB[kB]), rule_metrics('mimic_hospital[S1+S2]', sub(rulesA, kA), yA_new[kA], OF0_A[kA], dA[kA]), rule_metrics('mimic_icu[S1+S2]', sub(rulesB, kB), yB_new[kB], OF0_B[kB], dB[kB]), rule_metrics('mimic_hospital[OF0 rule window 24h]', rulesA, y_A, OF0_A_24, dA), rule_metrics('mimic_icu[OF0 rule window 24h]', rulesB, y_B, OF0_B_rule, dB), rule_metrics('mimic_icu[organ-support proxy endpoint]', rulesB, y_B_proxy, OF0_B, dB), rule_metrics('mimic_icu[proxy endpoint, old OF0 24h]', rulesB, y_B_proxy, OF0_B_proxy24, dB)])
save(ms, 'f30_mimic_rule_metrics_sens.csv')
json.dump(dict(audit=audit, score_distribution=dist), open(f'{RESD}/f30_mimic_audit.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in audit.items() if k.startswith('S')}))
print(ms[cols].round(3).to_string(index=False))
from f_common import score_freq
save(score_freq('mimic_icu', {'APACHE II': B.APACHE2, 'SIRS': B.SIRS, 'Glasgow': B.Glasgow7, 'BISAP': B.BISAP4}, {'y': y_B, 'OF0': OF0_B, 'y_new': yB_new, 'OF0_rule': OF0_B_rule}), 'f30_mimic_icu_score_freq.csv')
from f_robust import robust, pf_stats
ev_src = pd.concat([ev_resp.assign(src='pf'), pd.DataFrame({'id': pe3.id, 'organ': 'resp', 'h0': pe3.h, 'h1': pe3.h1, 'src': 'vent', 'imp': False}), pd.DataFrame({'id': iv3.id, 'organ': 'cv', 'h0': iv3.h, 'h1': iv3.h1, 'src': 'vaso', 'imp': False}), pd.DataFrame({'id': cr_all.id, 'organ': 'renal', 'h0': cr_all.h, 'h1': cr_all.h, 'src': 'scr', 'imp': False})], ignore_index=True)
cr_meas = pd.concat([cr_lab[['id', 'h']], c14[c14.v == 'cr'].rename(columns={'stay_id': 'id'})[['id', 'h']]])
meas_m = pd.concat([pa_all[['id', 'h']].assign(organ='resp'), cr_meas.assign(organ='renal')], ignore_index=True)
icu_o = pd.read_csv(f'{M}/icu/icustays.csv.gz', usecols=['stay_id', 'intime', 'outtime'], parse_dates=['intime', 'outtime'])
icu_o = icu_o[icu_o.stay_id.isin(B.index)].set_index('stay_id')
los_m = (icu_o.outtime - icu_o.intime).dt.total_seconds() / 3600
rob, chk = robust('mimic_icu', ev_src, set(B.index), pd.Series(B.death.astype(bool).values, index=B.index), meas_m, los_m)
assert (chk.reindex(B.index).values == y_B).all()
rob = pd.concat([rob, pf_stats('mimic_icu', pa_all, fi_all)])
rob['pct'] = (rob.n / rob.denom.where(rob.denom > 0)).round(4)
save(rob, 'f56_robust_mimic_icu.csv')
print(rob.to_string(index=False))
GC = os.path.join(P.DATA, 'mimic_gcs_text_f30.csv.gz')
if os.path.exists(GC):
    gt = pd.read_csv(GC)
else:
    pg = []
    for ch in pd.read_csv(f'{M}/icu/chartevents.csv.gz', usecols=['stay_id', 'itemid', 'charttime', 'value', 'valuenum'], chunksize=5000000):
        ch = ch[ch.stay_id.isin(t0.keys()) & ch.itemid.isin([220739, 223900, 223901])]
        if ch.empty:
            continue
        ch = ch.copy()
        ch['h'] = (pd.to_datetime(ch.charttime) - ch.stay_id.map(t0)).dt.total_seconds() / 3600
        pg.append(ch[(ch.h >= -6) & (ch.h <= 24)][['stay_id', 'itemid', 'charttime', 'h', 'value', 'valuenum']])
    gt = pd.concat(pg, ignore_index=True)
    gt.to_csv(GC + '.tmp', index=False, compression='gzip')
    os.replace(GC + '.tmp', GC)
ett = gt[(gt.itemid == 223900) & gt.value.astype(str).str.contains('ETT', case=False)][['stay_id', 'charttime']]
ett_key = set(zip(ett.stay_id, ett.charttime))
gk = gt[gt.valuenum.notna() & ~pd.Series(list(zip(gt.stay_id, gt.charttime))).isin(ett_key).values]
gmin = gk.groupby(['stay_id', 'itemid']).valuenum.min().unstack().reindex(B.index)
gcs_alt = gmin.get(220739) + gmin.get(223900) + gmin.get(223901)
B['APACHE2_gcsalt'] = B.APACHE2 - (15 - gcs.fillna(15)) + (15 - gcs_alt.fillna(15))
B['BISAP4_gcsalt'] = (bunB > 25).astype(int) + (gcs_alt < 15).astype(int) + (B.SIRS >= 2).astype(int) + (B.age > 60).astype(int)
gaud = dict(stays_with_ETT_verbal=int(B.index.isin(ett.stay_id).sum()), gcs_lt15_main=int((gcs < 15).sum()), gcs_lt15_alt=int((gcs_alt < 15).sum()), apache_changed=int((B.APACHE2_gcsalt != B.APACHE2).sum()), apache_median_main=float(B.APACHE2.median()), apache_median_alt=float(B.APACHE2_gcsalt.median()))
rulesB_alt = dict(rulesB)
rulesB_alt['BISAP>=3 (4-item, lower bound)'] = (B.BISAP4_gcsalt >= 3).values
rulesB_alt['APACHE II>=8'] = (B.APACHE2_gcsalt >= 8).values
rulesB_alt['APACHE>=8 or Glasgow>=3 or CRP>150 (PYTRHON/APEC)'] = ((B.APACHE2_gcsalt >= 8) | (B.Glasgow7 >= 3) | crpB).values
rulesB_alt['APACHE>=8 and CRP>150 (balanced-fluid)'] = ((B.APACHE2_gcsalt >= 8) & crpB).values
rulesB_alt['APACHE>=7 or Marshall>=2 (COX-2 Gut 2025)'] = (B.APACHE2_gcsalt >= 7).values | OF0_B_rule
mg = pd.concat([rule_metrics('mimic_icu[main GCS]', rulesB, y_B, OF0_B, dB), rule_metrics('mimic_icu[GCS sedation-unified]', rulesB_alt, y_B, OF0_B, dB), rule_metrics('mimic_icu[GCS sedation-unified, OF0 24h]', rulesB_alt, y_B, OF0_B_rule, dB)])
from sklearn.metrics import roc_auc_score
nof = ~OF0_B_rule
for nm, sc in (('APACHE2', B.APACHE2), ('APACHE2_gcsalt', B.APACHE2_gcsalt), ('BISAP4', B.BISAP4), ('BISAP4_gcsalt', B.BISAP4_gcsalt)):
    gaud[f'AUC_all_{nm}'] = round(roc_auc_score(y_B, sc), 3)
    gaud[f'AUC_newonset_{nm}'] = round(roc_auc_score(yB_new[nof], sc.values[nof]), 3)
save(mg, 'f56_gcs_mimic_icu.csv')
json.dump(gaud, open(f'{RESD}/f56_gcs_mimic_icu.json', 'w', encoding='utf-8'), indent=1)
print(json.dumps(gaud))
print(mg[['db', 'rule', 'pct_flag', 'PPV', 'pct_events_already_OF0', 'N_per_arm_RRR25', 'N_per_arm_RRR25_noOF0']].round(3).to_string(index=False))
from f_common import completeness
R_ = lambda df, k: (df.get(k) if df.get(k) is not None else pd.Series(dtype=float)).reindex(B.index)
compB = completeness('mimic_icu', {'Temperature': R_(cmx, 'tc'), 'Heart rate': R_(cmx, 'hr'), 'Respiratory rate': R_(cmx, 'rr'), 'Blood pressure': R_(cmx, 'map'), 'White cell count': R_(cmx, 'wbc'), 'Haematocrit': R_(cmx, 'hct'), 'Sodium': R_(cmx, 'na'), 'Potassium': R_(cmx, 'k'), 'Creatinine': R_(cmx, 'cr'), 'Urea/BUN': bunB, 'Glucose': R_(lmx, 'glu'), 'Calcium': R_(lmn, 'ca'), 'Albumin': R_(lmn, 'alb'), 'CRP': R_(lmx, 'crp'), 'pH': R_(cmn, 'ph'), 'PaO2': pao2B, 'PaCO2': paco2min, 'FiO2': fio2max, 'GCS': gcs, 'GCS assessable (not sedated)': gcs_alt})
compA = completeness('mimic_hospital', {'White cell count': c.wbc_max, 'Glucose': c.glu_max, 'Urea/BUN': c.bun_max, 'Calcium': c.ca_min, 'Albumin': c.alb_min, 'CRP': c.crp_max, 'PaO2': c.pao2_min})
save(pd.concat([compA, compB]), 'f57_completeness_mimic.csv')
print(pd.concat([compA, compB]).to_string(index=False))

def _of_by(evx, hi):
    return set(evx[(evx.h0 <= hi) & (evx.h1 >= -6)].id.unique())
evw = ev[(ev.h1 >= -6) & (ev.h0 < 14 * 24)]
first_h = evw.assign(hh=evw.h0.clip(lower=-6)).groupby('id').hh.min()
adm = pd.read_csv(f'{M}/hosp/admissions.csv.gz', usecols=['hadm_id', 'deathtime', 'dischtime'], parse_dates=['deathtime', 'dischtime']).set_index('hadm_id')
pt = pd.DataFrame(index=B.index)
pt['y'] = y_B
pt['y_new'] = yB_new
pt['y_proxy'] = y_B_proxy
pt['death'] = dB
for hi in (1, 6, 12, 24):
    pt[f'OF0_h{hi}'] = B.index.isin(_of_by(ev, hi))
assert (pt.OF0_h1.values == OF0_B).all() and (pt.OF0_h24.values == OF0_B_rule).all()
pt['anyOF14'] = marB.anyOF14.values
pt['pers_organ'] = marB[['pers_resp', 'pers_cv', 'pers_renal']].any(axis=1).values
pt['first_OF_h'] = first_h.reindex(B.index).values
pt['icu_out_h'] = los_m.reindex(B.index).values
pt['death_h'] = ((B.hadm_id.map(adm.deathtime) - B.intime).dt.total_seconds() / 3600).values
for k in ('APACHE2', 'SIRS', 'Glasgow7', 'BISAP4'):
    pt[k] = B[k].values
for k, v in rulesB.items():
    pt['R|' + k] = np.asarray(v)
miss = lambda *s: np.logical_and.reduce([np.asarray(x.notna()) for x in s])
pt['cc_APACHE2'] = miss(*[cmn.get(v).reindex(B.index) for v in KEY], pao2min, gcs)
pt['cc_SIRS'] = miss(*[cmx.get(v).reindex(B.index) for v in ('tc', 'hr', 'rr', 'wbc')])
pt['cc_Glasgow7'] = miss(cmx.get('wbc').reindex(B.index), lmx.get('glu').reindex(B.index), bunB, pao2min, lmn.get('ca').reindex(B.index), lmn.get('alb').reindex(B.index))
pt['cc_BISAP4'] = miss(bunB, gcs) & pt.cc_SIRS.values
pt['fio2_measured'] = fio2max.notna().values
pt['crp_measured'] = lmx.get('crp').reindex(B.index).notna().values
OUT = os.path.join(P.DATA, 'r1_pt_mimic_icu.csv.gz')
pt.to_csv(OUT + '.tmp', compression='gzip')
os.replace(OUT + '.tmp', OUT)
ptA = pd.DataFrame(index=c.index)
ptA['y'] = y_A
ptA['OF0_h1'] = OF0_A
ptA['OF0_h24'] = OF0_A_24
ptA['death'] = dA
for k, v in rulesA.items():
    ptA['R|' + k] = np.asarray(v)
OUTA = os.path.join(P.DATA, 'r1_pt_mimic_hosp.csv.gz')
ptA.to_csv(OUTA + '.tmp', compression='gzip')
os.replace(OUTA + '.tmp', OUTA)
print('R1 dump', len(pt), len(ptA))
