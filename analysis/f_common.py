# -*- coding: utf-8 -*-
"""Shared helpers: APACHE II item scoring (Knaus 1985; missing items scored as zero), SIRS, rule metrics with Wilson CIs,
sample size and power for two proportions (pooled-variance normal approximation, as R power.prop.test), Jaccard overlap."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paths as P
import os
import numpy as np
import pandas as pd
from statsmodels.stats.proportion import proportion_confint, proportion_effectsize
from statsmodels.stats.power import NormalIndPower
from scipy.stats import norm
ROOT = P.ROOT
RES = P.RES

def _pts(x, cuts):
    x = pd.Series(x, dtype=float)
    out = pd.Series(0.0, index=x.index)
    for lo, hi, p in cuts:
        out[(x >= lo) & (x < hi)] = p
    return out
INF = np.inf
AP2 = {'temp': [(41, INF, 4), (39, 41, 3), (38.5, 39, 1), (34, 36, 1), (32, 34, 2), (30, 32, 3), (-INF, 30, 4)], 'map': [(160, INF, 4), (130, 160, 3), (110, 130, 2), (50, 70, 2), (-INF, 50, 4)], 'hr': [(180, INF, 4), (140, 180, 3), (110, 140, 2), (55, 70, 2), (40, 55, 3), (-INF, 40, 4)], 'rr': [(50, INF, 4), (35, 50, 3), (25, 35, 1), (10, 12, 1), (6, 10, 2), (-INF, 6, 4)], 'pao2': [(61, 71, 1), (55, 61, 3), (-INF, 55, 4)], 'aado2': [(500, INF, 4), (350, 500, 3), (200, 350, 2)], 'ph': [(7.7, INF, 4), (7.6, 7.7, 3), (7.5, 7.6, 1), (7.25, 7.33, 2), (7.15, 7.25, 3), (-INF, 7.15, 4)], 'na': [(180, INF, 4), (160, 180, 3), (155, 160, 2), (150, 155, 1), (120, 130, 2), (111, 120, 3), (-INF, 111, 4)], 'k': [(7, INF, 4), (6, 7, 3), (5.5, 6, 1), (3, 3.5, 1), (2.5, 3, 2), (-INF, 2.5, 4)], 'cr_mgdl': [(3.5, INF, 4), (2, 3.5, 3), (1.5, 2, 2), (-INF, 0.6, 2)], 'hct_pct': [(60, INF, 4), (50, 60, 2), (46, 50, 1), (20, 30, 2), (-INF, 20, 4)], 'wbc': [(40, INF, 4), (20, 40, 2), (15, 20, 1), (1, 3, 2), (-INF, 1, 4)], 'age': [(75, INF, 6), (65, 75, 5), (55, 65, 3), (45, 55, 2)]}

def apache2(df, fio2=None):
    s = sum((_pts(df[k], AP2[k]) for k in ['temp', 'map', 'hr', 'rr', 'ph', 'na', 'k', 'cr_mgdl', 'hct_pct', 'wbc', 'age']))
    ox = _pts(df['pao2'], AP2['pao2'])
    if fio2 is not None and 'paco2' in df:
        f = pd.Series(fio2, dtype=float)
        hi = f >= 0.5
        aado2 = f * 713 - df['paco2'] / 0.8 - df['pao2']
        ox = ox.where(~hi, _pts(aado2, AP2['aado2']))
    gcs = df['gcs'].fillna(15) if 'gcs' in df else 15
    return s + ox + (15 - gcs)

def sirs(temp, hr, rr, wbc, paco2=None):
    idx = temp.index if isinstance(temp, pd.Series) else None
    f = lambda x: np.asarray(x, dtype=float)
    t, h, r, w = (f(temp), f(hr), f(rr), f(wbc))
    with np.errstate(invalid='ignore'):
        c_r = r > 20
        if paco2 is not None:
            c_r = c_r | (f(paco2) < 32)
        n = ((t > 38) | (t < 36)).astype(int) + (h > 90).astype(int) + c_r.astype(int) + ((w > 12) | (w < 4)).astype(int)
    return pd.Series(n, index=idx)

def wilson(k, n):
    if n == 0:
        return (np.nan, np.nan)
    lo, hi = proportion_confint(k, n, method='wilson')
    return (float(lo), float(hi))

def n_per_arm(p0, rrr, alpha=0.05, power=0.8):
    if not 0 < p0 < 1:
        return np.nan
    p1 = p0 * (1 - rrr)
    if not 0 < p1 < 1 or p1 == p0:
        return np.nan
    pb = (p0 + p1) / 2
    z_a, z_b = (norm.ppf(1 - alpha / 2), norm.ppf(power))
    num = z_a * np.sqrt(2 * pb * (1 - pb)) + z_b * np.sqrt(p0 * (1 - p0) + p1 * (1 - p1))
    return float(np.ceil(num ** 2 / (p0 - p1) ** 2))

def power_two_prop(p0, rrr, n, alpha=0.05):
    if not 0 < p0 < 1 or not np.isfinite(n):
        return np.nan
    if rrr <= 0:
        return alpha
    p1 = p0 * (1 - rrr)
    pb = (p0 + p1) / 2
    z_a = norm.ppf(1 - alpha / 2)
    z = (abs(p0 - p1) * np.sqrt(n) - z_a * np.sqrt(2 * pb * (1 - pb))) / np.sqrt(p0 * (1 - p0) + p1 * (1 - p1))
    return float(norm.cdf(z))

def rule_metrics(db, rules, y, of0, death=None, extra_outcomes=None):
    y = pd.Series(y).astype(bool).values
    of0 = pd.Series(of0).astype(bool).values
    N = len(y)
    rows = []
    for nm, r in rules.items():
        r = pd.Series(r).fillna(False).astype(bool).values
        k = r.sum()
        tp = (r & y).sum()
        r_new = r & ~of0
        d = dict(db=db, rule=nm, N=N, n_flag=int(k), pct_flag=k / N, pct_flag_lo=wilson(k, N)[0], pct_flag_hi=wilson(k, N)[1], n_flag_OF0=int((r & of0).sum()), pct_flag_with_OF0=(r & of0).sum() / k if k else np.nan, events_total=int(y.sum()), n_flag_event=int(tp), PPV=tp / k if k else np.nan, PPV_lo=wilson(tp, k)[0], PPV_hi=wilson(tp, k)[1], sensitivity=tp / y.sum() if y.sum() else np.nan, specificity=(~r & ~y).sum() / (~y).sum(), NPV=(~r & ~y).sum() / (~r).sum() if (~r).sum() else np.nan, pct_events_already_OF0=(r & y & of0).sum() / tp if tp else np.nan, n_flag_noOF0=int(r_new.sum()), PPV_noOF0=(r_new & y).sum() / r_new.sum() if r_new.sum() else np.nan, N_per_arm_RRR25=n_per_arm(tp / k if k else np.nan, 0.25), N_per_arm_RRR33=n_per_arm(tp / k if k else np.nan, 1 / 3), N_per_arm_RRR25_noOF0=n_per_arm((r_new & y).sum() / r_new.sum() if r_new.sum() else np.nan, 0.25))
        if death is not None:
            dd = pd.Series(death).astype(bool).values
            d['mortality_flag'] = (r & dd).sum() / k if k else np.nan
        rows.append(d)
    return pd.DataFrame(rows)

def jaccard_matrix(rules):
    names = list(rules)
    M = pd.DataFrame(index=names, columns=names, dtype=float)
    for a in names:
        ra = pd.Series(rules[a]).fillna(False).astype(bool).values
        for b in names:
            rb = pd.Series(rules[b]).fillna(False).astype(bool).values
            u = (ra | rb).sum()
            M.loc[a, b] = (ra & rb).sum() / u if u else np.nan
    return M

def combo_counts(rules, y):
    df = pd.DataFrame({k: pd.Series(v).fillna(False).astype(bool).values for k, v in rules.items()})
    df['y'] = pd.Series(y).astype(bool).values
    g = df.groupby(list(rules)).agg(n=('y', 'size'), events=('y', 'sum')).reset_index()
    return g.sort_values('n', ascending=False)

def save(df, name):
    os.makedirs(RES, exist_ok=True)
    p = os.path.join(RES, name)
    df.to_csv(p + '.tmp', index='jaccard' in name, encoding='utf-8-sig')
    os.replace(p + '.tmp', p)
    return p

def score_freq(db, scores, outcomes):
    rows = []
    for s, v in scores.items():
        df = pd.DataFrame({'value': np.asarray(v, dtype=float)})
        for k, o in outcomes.items():
            df[k] = np.asarray(o).astype(int)
        df = df.dropna(subset=['value'])
        g = df.groupby(['value'] + list(outcomes)).size().rename('n').reset_index()
        rows.append(g.assign(db=db, score=s))
    return pd.concat(rows, ignore_index=True)

def completeness(db, cols):
    rows = [dict(db=db, variable=k, n_measured=int(pd.Series(np.asarray(v, dtype=float)).notna().sum()), N=len(v)) for k, v in cols.items()]
    out = pd.DataFrame(rows)
    out['pct'] = (out.n_measured / out.N).round(4)
    return out
