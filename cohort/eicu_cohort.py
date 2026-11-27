# -*- coding: utf-8 -*-
"""eICU-CRD (v2.0) acute pancreatitis ICU cohort: adults (>=18 y) whose ICU stay carries a diagnosis string containing
"acute pancreatitis", ICD-9 577.0 or ICD-10 K85, or an APACHE admission diagnosis containing pancreatitis; first ICU stay per patient.
Usage: python eicu_cohort.py <EICU_DIR> <OUT_CSV>"""
import os, sys
import pandas as pd

E, OUT = sys.argv[1], sys.argv[2]
pat = pd.read_csv(os.path.join(E, "patient.csv.gz"),
                  usecols=["patientunitstayid", "uniquepid", "gender", "age", "apacheadmissiondx", "unitvisitnumber",
                           "hospitaldischargestatus", "hospitalid"])
pat["age_num"] = pd.to_numeric(pat.age.astype(str).str.replace(">", "", regex=False).str.strip(), errors="coerce")
dx = pd.read_csv(os.path.join(E, "diagnosis.csv.gz"), usecols=["patientunitstayid", "diagnosisstring", "icd9code"])
ds, icd = dx.diagnosisstring.astype(str).str.lower(), dx.icd9code.astype(str)
ids = set(dx.loc[ds.str.contains("acute pancreatitis") | icd.str.contains(r"\b577\.0", regex=True) |
                 icd.str.contains(r"\bK85", regex=True), "patientunitstayid"])
ids |= set(pat.loc[pat.apacheadmissiondx.astype(str).str.lower().str.contains("pancreatitis"), "patientunitstayid"])
coh = pat[pat.patientunitstayid.isin(ids) & (pat.age_num >= 18)]
coh = coh.sort_values(["uniquepid", "unitvisitnumber", "patientunitstayid"]).drop_duplicates("uniquepid", keep="first").copy()
coh["hosp_mort"] = (coh.hospitaldischargestatus == "Expired").astype(int)
coh[["patientunitstayid", "hospitalid", "gender", "age_num", "hosp_mort"]].to_csv(OUT, index=False)
print("eICU AP cohort", len(coh), "hospitals", coh.hospitalid.nunique())
