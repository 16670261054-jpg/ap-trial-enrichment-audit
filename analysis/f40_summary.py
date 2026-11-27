# -*- coding: utf-8 -*-
"""Combine rule metrics of the three databases."""
import sys, os
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f_common import RES, save
sys.stdout.reconfigure(encoding='utf-8')
m = pd.concat([pd.read_csv(os.path.join(RES, f)) for f in ('f10_local_rule_metrics.csv', 'f20_eicu_rule_metrics.csv', 'f30_mimic_rule_metrics.csv')], ignore_index=True)
cols = ['db', 'rule', 'N', 'n_flag', 'pct_flag', 'pct_flag_with_OF0', 'PPV', 'PPV_lo', 'PPV_hi', 'sensitivity', 'pct_events_already_OF0', 'n_flag_noOF0', 'PPV_noOF0', 'N_per_arm_RRR25', 'N_per_arm_RRR25_noOF0', 'mortality_flag']
t = m[cols].copy()
t['inflation_noOF0'] = t.N_per_arm_RRR25_noOF0 / t.N_per_arm_RRR25
save(t, 'f40_three_db_summary.csv')
pd.set_option('display.width', 300)
pd.set_option('display.max_colwidth', 48)
show = ['db', 'rule', 'N', 'pct_flag', 'pct_flag_with_OF0', 'PPV', 'sensitivity', 'pct_events_already_OF0', 'PPV_noOF0', 'N_per_arm_RRR25', 'N_per_arm_RRR25_noOF0', 'inflation_noOF0']
print(pd.read_csv(os.path.join(RES, 'f40_three_db_summary.csv'))[show].round(3).to_string(index=False))
