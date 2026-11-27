# Prevalent end-point events in prognostic enrichment: an audit of acute pancreatitis trial enrollment rules

Analysis code for the article "Prevalent end-point events dilute prognostic enrichment in prevention trials: an audit of enrollment rules with acute pancreatitis as a case study".

## Contents

| Folder | Content |
|---|---|
| `cohort/` | Cohort extraction from MIMIC-IV v3.1 (`mimic_cohort.py`) and eICU-CRD v2.0 (`eicu_cohort.py`) |
| `analysis/` | Rule reconstruction, organ failure assessment, rule metrics, dilution model and sensitivity analyses (Python) |
| `figures_R/` | Figure scripts (R); they read only the aggregate files in `results/` |
| `results/` | Aggregate outputs (counts, proportions, AUCs, power); no patient-level data |
| `literature/` | Data extracted from the published trials and the PubMed search record |

## Data access

MIMIC-IV and eICU-CRD are available to credentialed users through PhysioNet (https://physionet.org/content/mimiciv/, https://physionet.org/content/eicu-crd/). The local ward data are not public; they are available from the corresponding author on reasonable request with the approval of the institutional ethics committee. Without them, `analysis/f10_local_rules.py` cannot be run, but all downstream scripts run from the aggregate files in `results/`.

## Running

```
export MIMIC_DIR=/path/to/mimic-iv-3.1  EICU_DIR=/path/to/eicu-crd-2.0  COHORT_DIR=$PWD/data
python cohort/mimic_cohort.py $MIMIC_DIR data/mimic_cohort_augmented.csv
python cohort/eicu_cohort.py  $EICU_DIR  data/eicu_ap_cohort.csv
cd analysis
python f20_eicu_rules.py; python f30_mimic_rules.py      # ICU and hospital cohorts
python f10_local_rules.py                                 # local ward (needs LOCAL_XLSX)
python f40_summary.py; python f41_figdata.py; python f42_dilution.py; python f43_table1.py; python f60_tie_phi.py
python f70_r1_jebm.py; python f71_r1_numbers.py; python f73_r1_supp_tables.py   # revision analyses (bootstrap B = 2000, seed 20261127)
cd ../figures_R && Rscript run_all.R
```

Python 3.11 (pandas, numpy, scipy, statsmodels, scikit-learn) and R 4.6 (ggplot2, data.table, patchwork, ggdist, ggh4x, pROC).

## License

MIT
