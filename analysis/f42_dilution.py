# -*- coding: utf-8 -*-
"""Dilution model: achievable RRR = 25% x [1 - s(1 - phi)]; power at the designed sample size, sample size for 80% power,
and the trial layer for the 2020 COX-2 inhibitor trial and GOULASH."""
import sys, os, json
import numpy as np, pandas as pd
from statsmodels.stats.power import NormalIndPower
from statsmodels.stats.proportion import proportion_effectsize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f_common import RES, save, n_per_arm, power_two_prop
sys.stdout.reconfigure(encoding='utf-8')
RRR0 = 0.25
PHI = (0.0, 0.25, 0.5, 0.75)

def power(p0, rrr, n):
    return power_two_prop(p0, rrr, n)

def true_rrr(rrr, s, phi):
    return rrr * (1 - s * (1 - phi))
sens = pd.concat([pd.read_csv(os.path.join(RES, f)) for f in ('f20_eicu_rule_metrics_sens.csv', 'f30_mimic_rule_metrics_sens.csv')], ignore_index=True)
up = sens[sens.db.str.endswith('[OF0 rule window 24h]')].copy()
up['db'] = up.db.str.replace('\\[.*\\]', '', regex=True)
up = up.set_index(['db', 'rule']).pct_events_already_OF0.rename('s_rule')
m = pd.read_csv(os.path.join(RES, 'fig_rule_main.csv'))
m = m[~m.crp_sparse & m.rule_s.notna() & (m.rule_s != 'All-comers, no OF at entry')].copy()
m['s'] = m.pct_events_already_OF0.fillna(0)
m = m.join(up, on=['db', 'rule'])
m['N_design'] = [n_per_arm(p, RRR0) for p in m.PPV]
rows = []
for phi in PHI:
    x = m.copy()
    x['phi'] = phi
    x['RRR_true'] = true_rrr(RRR0, x.s, phi)
    x['power_true'] = [power(p, r, n) for p, r, n in zip(x.PPV, x.RRR_true, x.N_design)]
    x['N_needed_true'] = [n_per_arm(p, r) if r > 0 else np.nan for p, r in zip(x.PPV, x.RRR_true)]
    x['N_ratio'] = x.N_needed_true / x.N_design
    x['RRR_true_rule'] = true_rrr(RRR0, x.s_rule, phi)
    x['power_true_rule'] = [power(p, r, n) if np.isfinite(r) else np.nan for p, r, n in zip(x.PPV, x.RRR_true_rule, x.N_design)]
    rows.append(x)
dil = pd.concat(rows, ignore_index=True)
save(dil[['cohort', 'db', 'rule', 'rule_s', 'n_flag', 'PPV', 's', 's_rule', 'phi', 'RRR_true', 'N_design', 'power_true', 'N_needed_true', 'N_ratio', 'RRR_true_rule', 'power_true_rule']], 'fig_dilution.csv')
g = pd.DataFrame([dict(p0=p0, share=s, power=power(p0, true_rrr(RRR0, s, 0), n_per_arm(p0, RRR0))) for p0 in (0.2, 0.4, 0.6) for s in np.round(np.arange(0, 1.001, 0.01), 2)])
save(g, 'fig_dilution_curve.csv')
grid = []
for rrr in (0.15, 0.2, 0.25, 0.3, 0.35):
    for p0 in np.round(np.arange(0.1, 0.601, 0.05), 2):
        nd = n_per_arm(p0, rrr)
        for s in np.round(np.arange(0, 0.901, 0.1), 1):
            for phi in PHI:
                rt = true_rrr(rrr, s, phi)
                grid.append(dict(RRR=rrr, p0=p0, s=s, phi=phi, N_design=nd, RRR_true=rt, power_true=power(p0, rt, nd), N_ratio=n_per_arm(p0, rt) / nd))
save(pd.DataFrame(grid), 'fig_dilution_grid.csv')
TRIALS = [('COX-2 inhibitors (AJG 2020)', 0.4, 0.5, 0.9, 'APACHE II>=8', "assumed ~40% SAP; '20% reduction' read as absolute (40% to 20%), power 90%, consistent with 190 randomised"), ('GOULASH (Gut 2026)', 0.1, 0.5, 0.8, 'All-comers (GOULASH)', 'assumed ~10% death+SAP; >=50% treatment effect')]
ALT = {'COX-2 inhibitors (AJG 2020)': 0.2}
excl = pd.DataFrame([('PYTHON', 'infection/death composite'), ('APEC', 'composite; OF component already new-onset'), ('TRACE', 'infected necrosis'), ('TIMING', 'complications composite; OF 100% by design'), ('WATERFALL', 'excluded OF at entry by design (s = 0, no dilution)'), ('Balanced solution / COX-2-I Gut 2025 / CARPO / Ketorolac / APCAP', 'continuous or time-to-event primary end point'), ('Auxora ph2 / Pentoxifylline / Albumin', 'not powered or design parameters not reported')], columns=['trial', 'excluded_reason'])
save(excl, 'fig_dilution_trials_excluded.csv')
mm = pd.read_csv(os.path.join(RES, 'fig_rule_main.csv')).join(up, on=['db', 'rule'])
tr = []
for name, p0, rrr, pw, rule, note in TRIALS:
    for rr_lab, rr in (('as designed', rrr),) + ((('alt reading', ALT[name]),) if name in ALT else ()):
        nd = n_per_arm(p0, rr, power=pw)
        for _, r in mm[mm.rule == rule].iterrows():
            for bound, s in (('t0', r.pct_events_already_OF0), ('rule window', r.s_rule)):
                if not np.isfinite(s):
                    continue
                for phi in PHI:
                    rt = true_rrr(rr, s, phi)
                    tr.append(dict(trial=name, effect_reading=rr_lab, p0_design=p0, RRR_design=rr, N_design=nd, cohort=r.cohort, s_bound=bound, s=s, phi=phi, RRR_true=rt, power_true=power(p0, rt, nd), note=note))
save(pd.DataFrame(tr), 'fig_dilution_trials.csv')
A = {k: json.load(open(os.path.join(RES, f), encoding='utf-8')) for k, f in (('local', 'f10_local_audit.json'), ('eicu', 'f20_eicu_audit.json'), ('mimic', 'f30_mimic_audit.json'))}
A = {k: v.get('audit', v) for k, v in A.items()}
flow = pd.DataFrame([('Local ward', A['local']['N'], A['local']['SAP'], A['local']['OF0_E1'], np.nan, np.nan), ('MIMIC-IV hospital', A['mimic']['N'], A['mimic']['SAP_proxy'], A['mimic']['A_OF0'], A['mimic']['A_OF0_24h'], A['mimic']['S1_A_newOF_in_noOF0']), ('MIMIC-IV ICU', A['mimic']['B_N_icu'], A['mimic']['B_M_persOF'], A['mimic']['B_M_OF0_t0'], A['mimic']['B_M_OF0_rule'], A['mimic']['S1_B_newOF_in_noOF0']), ('eICU', A['eicu']['N'], A['eicu']['M_persOF'], A['eicu']['M_OF0_t0'], A['eicu']['M_OF0_rule'], A['eicu']['S1_newOF_in_noOF0'])], columns=['cohort', 'N', 'events', 'OF0', 'OF0_rule', 'new_onset_noOF0'])
flow['hospitals'] = [1, 1, 1, A['eicu']['n_hospitals']]
save(flow, 'fig_flow.csv')
pd.set_option('display.width', 220)
print(flow.to_string(index=False))
print(dil[dil.phi.isin([0, 0.5])][['cohort', 'rule_s', 'PPV', 's', 's_rule', 'phi', 'power_true', 'power_true_rule', 'N_ratio']].round(3).to_string(index=False))
print(pd.DataFrame(tr).query("s_bound == 't0'")[['trial', 'effect_reading', 'cohort', 's', 'phi', 'power_true']].round(3).to_string(index=False))
