# -*- coding: utf-8 -*-
"""phi at which unrestricted and restricted enrollment need equal sample sizes."""
import sys, os
import numpy as np, pandas as pd
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f_common import RES, save, n_per_arm
sys.stdout.reconfigure(encoding='utf-8')
RRR0 = 0.25
MAIN = ['SIRS ≥2', 'BISAP ≥3', 'APACHE II ≥8', 'Glasgow ≥3', 'PYTHON/APEC rule', 'COX-2 trial rule', 'All-comers']
m = pd.read_csv(os.path.join(RES, 'fig_rule_main.csv'))
print(m.columns.tolist())
sens = pd.concat([pd.read_csv(os.path.join(RES, f)) for f in ('f20_eicu_rule_metrics_sens.csv', 'f30_mimic_rule_metrics_sens.csv')], ignore_index=True)
up = sens[sens.db.str.endswith('[OF0 rule window 24h]')].copy()
up['db'] = up.db.str.replace('\\[.*\\]', '', regex=True)
up = up.set_index(['db', 'rule'])[['pct_events_already_OF0', 'PPV_noOF0']].rename(columns={'pct_events_already_OF0': 's24', 'PPV_noOF0': 'PPV_noOF24'})
m = m.join(up, on=['db', 'rule'])
m = m[m.rule_s.isin(MAIN) & m.cohort.isin(['Local ward', 'MIMIC-IV ICU', 'eICU'])]

def tie(p0, s, p0r):
    if not all(np.isfinite([p0, s, p0r])) or p0r <= 0:
        return (np.nan, np.nan)
    nr = n_per_arm(p0r, RRR0)
    f = lambda phi: n_per_arm(p0, RRR0 * (1 - s * (1 - phi))) - nr
    lo, hi = (f(1e-09), f(1.0))
    if lo <= 0:
        return (0.0, nr)
    if hi >= 0:
        return (1.0, nr)
    return (brentq(f, 1e-09, 1.0, xtol=0.0001), nr)
rows = []
for _, r in m.iterrows():
    for bound, s, p0r in (('t0', r.pct_events_already_OF0, r.PPV_noOF0), ('24h', r.s24, r.PPV_noOF24)):
        if r.cohort == 'Local ward' and bound == '24h':
            continue
        phi_star, nr = tie(r.PPV, s, p0r)
        rows.append(dict(cohort=r.cohort, rule=r.rule_s, bound=bound, p0_all=r.PPV, s=s, p0_restricted=p0r, n_all_phi05=n_per_arm(r.PPV, RRR0 * (1 - s * 0.5)) if np.isfinite(s) else np.nan, n_restricted=nr, phi_tie=phi_star))
out = pd.DataFrame(rows)
save(out, 'f60_tie_phi.csv')
pd.set_option('display.width', 220)
print(out.round(3).to_string(index=False))
print(out.groupby(['cohort', 'bound']).phi_tie.agg(['min', 'max']).round(2))
print(out.groupby('bound').phi_tie.agg(['min', 'max']).round(2))
