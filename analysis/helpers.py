# -*- coding: utf-8 -*-
"""Parsers for the local ward spreadsheet: laboratory strings, organ-failure duration fields and demographics."""
import re
import numpy as np, pandas as pd

def to_num(s):
    if pd.isna(s):
        return np.nan
    if isinstance(s, (int, float)):
        return float(s)
    t = str(s).strip().replace('＜', '<').replace('＞', '>')
    m = re.search('[-+]?\\d+\\.?\\d*', t)
    if m is None:
        return np.nan
    han = len(re.findall('[\\u4e00-\\u9fff]', t))
    if han >= 2 and (not t.startswith(('<', '>'))):
        return np.nan
    return float(m.group())
NL = chr(10)
SER = re.compile('(\\d{1,2})\\.(\\d{1,2})\\s*(?:肌酐)?\\s*(\\d+(?:\\.\\d+)?)(?:\\s*/\\s*(\\d+(?:\\.\\d+)?))?')
DATE = re.compile('\\s*(\\d{1,2})\\.(\\d{1,2})')

def _series_days(s, organ):
    pts = []
    for line in str(s).split(NL):
        if '正常' in line:
            m = DATE.match(line)
            if m:
                pts.append((int(m.group(1)), int(m.group(2)), False))
            continue
        m = SER.search(line)
        if not m:
            continue
        mo, dy, v = (int(m.group(1)), int(m.group(2)), float(m.group(3)))
        if organ == 'resp':
            fi = float(m.group(4)) / 100 if m.group(4) else 0.21
            ab = v / fi <= 300
        else:
            ab = v >= 170
        pts.append((mo, dy, ab))
    pts = [p for p in pts if 1 <= p[0] <= 12 and 1 <= p[1] <= 31]
    if not pts:
        return np.nan
    if not any((p[2] for p in pts)):
        return 0.0
    best, start, prev = (0, None, None)
    for mo, dy, ab in pts:
        t = pd.Timestamp(2001, mo, min(dy, 28))
        if prev is not None and t < prev:
            t = t + pd.DateOffset(years=1)
        prev = t
        if ab:
            start = start if start is not None else t
            best = max(best, (t - start).days)
        else:
            start = None
    return float(best + 1) if best >= 2 else float(max(best, 1))

def of_days(s, organ):
    if pd.isna(s):
        return np.nan
    s = str(s).strip()
    if re.search('大于\\s*2|>\\s*2', s):
        return 3.0
    if s in ('无', '否'):
        return 0.0
    if NL in s or re.search('\\d+\\.\\d+\\s+\\d', s) or '肌酐' in s:
        return _series_days(s, organ)
    m = re.findall('(\\d+)\\s*天', s)
    if m:
        return max((float(x) for x in m))
    return np.nan

def local_demographics(xlsx):
    f = pd.ExcelFile(xlsx).parse('2017-2021胰腺炎数据最终版', header=None, skiprows=2)
    f = f[f[0].notna()].reset_index(drop=True)
    assert len(f) == 1343
    return pd.DataFrame({'age': f[4].map(to_num), 'male': (f[3].astype(str).str.strip() == '男').astype(int), 'death': (f[54].astype(str).str.strip() == '死亡').astype(int)})
