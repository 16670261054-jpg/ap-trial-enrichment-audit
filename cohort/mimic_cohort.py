# -*- coding: utf-8 -*-
"""MIMIC-IV (v3.1) acute pancreatitis hospital cohort.
Adults (>=18 y) at their first admission with ICD-9 577.0 or ICD-10 K85 in the first three diagnosis positions.
Organ-support end point (SAP_proxy): invasive ventilation >=48 h, vasopressors >=48 h, creatinine >=1.9 mg/dL on two
measurements >=48 h apart within 14 days, or in-hospital death. SCr = first creatinine 6 h before to 24 h after admission (umol/L).
Also writes arterial blood gas PaO2 records (itemid 50821 with specimen type 52033) for the cohort to
mimic_bloodgas_po2_timed.csv.gz next to OUT_CSV (used by analysis/f30_mimic_rules.py).
Usage: python mimic_cohort.py <MIMIC_DIR> <OUT_CSV>"""
import os, sys
import numpy as np, pandas as pd

M, OUT = sys.argv[1], sys.argv[2]
dx = pd.read_csv(os.path.join(M, "hosp", "diagnoses_icd.csv.gz"))
ap = dx[((dx.icd_version == 9) & dx.icd_code.str.startswith("5770")) | ((dx.icd_version == 10) & dx.icd_code.str.startswith("K85"))]
seqmin = ap[ap.seq_num <= 3].groupby(["subject_id", "hadm_id"]).seq_num.min().rename("ap_seq_num").reset_index()
adm = pd.read_csv(os.path.join(M, "hosp", "admissions.csv.gz"),
                  usecols=["subject_id", "hadm_id", "admittime", "dischtime", "hospital_expire_flag", "admission_type"],
                  parse_dates=["admittime", "dischtime"])
pat = pd.read_csv(os.path.join(M, "hosp", "patients.csv.gz"), usecols=["subject_id", "gender", "anchor_age", "anchor_year"])
c = seqmin.merge(adm, on=["subject_id", "hadm_id"]).merge(pat, on="subject_id")
c["age"] = c.anchor_age + (c.admittime.dt.year - c.anchor_year)
c = c[c.age >= 18].sort_values("admittime").drop_duplicates("subject_id", keep="first").reset_index(drop=True)
hadm = set(c.hadm_id)
icu = pd.read_csv(os.path.join(M, "icu", "icustays.csv.gz"), usecols=["hadm_id"])
c["icu_admission"] = c.hadm_id.isin(set(icu.hadm_id)).astype(int)

keep = []
bgk = []
for ch in pd.read_csv(os.path.join(M, "hosp", "labevents.csv.gz"),
                      usecols=["hadm_id", "specimen_id", "itemid", "charttime", "value", "valuenum"], chunksize=5_000_000):
    ch = ch[ch.itemid.isin([50912, 50821, 52033]) & ch.hadm_id.notna()]
    ch = ch[ch.hadm_id.astype(int).isin(hadm)]
    if len(ch):
        keep.append(ch[(ch.itemid == 50912) & ch.valuenum.notna()][["hadm_id", "itemid", "charttime", "valuenum"]])
        bgk.append(ch[ch.itemid.isin([50821, 52033])])
lab = pd.concat(keep, ignore_index=True); lab["hadm_id"] = lab.hadm_id.astype(int); lab["charttime"] = pd.to_datetime(lab.charttime)
bg = pd.concat(bgk, ignore_index=True); bg["charttime"] = pd.to_datetime(bg.charttime)
bg.to_csv(os.path.join(os.path.dirname(os.path.abspath(OUT)), "mimic_bloodgas_po2_timed.csv.gz"), index=False, compression="gzip")
lab = lab.merge(c[["hadm_id", "admittime"]], on="hadm_id")
lab["hrs"] = (lab.charttime - lab.admittime).dt.total_seconds() / 3600

scr = lab[(lab.hrs >= -6) & (lab.hrs <= 24 * 14) & (lab.valuenum >= 1.9)]
g = scr.groupby("hadm_id").hrs.agg(["min", "max"]); renal = set(g[(g["max"] - g["min"]) >= 48].index)
pe = pd.read_csv(os.path.join(M, "icu", "procedureevents.csv.gz"), usecols=["hadm_id", "itemid", "starttime", "endtime"],
                 parse_dates=["starttime", "endtime"])
v = pe[pe.itemid == 225792].copy(); v["dur"] = (v.endtime - v.starttime).dt.total_seconds() / 3600
vent = set(v.groupby("hadm_id").dur.sum().loc[lambda s: s >= 48].index)
iv = pd.read_csv(os.path.join(M, "icu", "inputevents.csv.gz"), usecols=["hadm_id", "itemid", "starttime", "endtime"],
                 parse_dates=["starttime", "endtime"])
va = iv[iv.itemid.isin([221906, 221289, 221662, 221749, 222315])].copy()
va["dur"] = (va.endtime - va.starttime).dt.total_seconds() / 3600
vaso = set(va.groupby("hadm_id").dur.sum().loc[lambda s: s >= 48].index)
c["death"] = c.hospital_expire_flag.astype(int)
c["male"] = (c.gender == "M").astype(int)
c["SAP_proxy"] = (c.hadm_id.isin(vent) | c.hadm_id.isin(vaso) | c.hadm_id.isin(renal) | (c.death == 1)).astype(int)
w = lab[(lab.hrs >= -6) & (lab.hrs <= 24)].sort_values("charttime")
c["SCr"] = c.hadm_id.map(w.groupby("hadm_id").valuenum.first()) * 88.4
c[["subject_id", "hadm_id", "admittime", "age", "gender", "icu_admission", "male", "death", "SAP_proxy", "SCr"]].to_csv(OUT, index=False)
print("MIMIC-IV AP cohort", len(c), "events", int(c.SAP_proxy.sum()))
