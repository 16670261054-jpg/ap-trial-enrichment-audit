# -*- coding: utf-8 -*-
"""Paths. Set MIMIC_DIR, EICU_DIR and LOCAL_XLSX as environment variables; COHORT_DIR holds the cohort csv files
written by ../cohort/*.py. The local ward spreadsheet is not public (see README)."""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results"); DATA = os.path.join(ROOT, "data"); LIT = os.path.join(ROOT, "literature")
MIMIC_DIR = os.environ.get("MIMIC_DIR", os.path.join(ROOT, "raw", "mimic-iv-3.1"))
EICU_DIR = os.environ.get("EICU_DIR", os.path.join(ROOT, "raw", "eicu-crd-2.0"))
LOCAL_XLSX = os.environ.get("LOCAL_XLSX", os.path.join(ROOT, "raw", "local_ward.xlsx"))
COHORT_DIR = os.environ.get("COHORT_DIR", os.path.join(ROOT, "data"))
for _d in (RES, DATA):
    os.makedirs(_d, exist_ok=True)
