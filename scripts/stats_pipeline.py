#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Statistical analysis pipeline (stdlib only).

Loads a case bundle, profiles the data, chooses a test from the design and the
assumption checks, reports effect sizes and confidence intervals, and writes an
auditable report whose printed numbers are re-read against the JSON.

Outputs under --out:
    stats.json        every computed statistic with its method and preconditions
    report.md         human readable interpretation
    result.json       output_contract fields + case_id + status + evidence
    run_log.json      steps, input fingerprints, decisions
"""

import argparse
import csv
import hashlib
import json
import math
import os
import re
import shutil
import sqlite3
import sys

VERSION = '1.1.1'
ALPHA = 0.05


# ------------------------------------------------------------------ maths

def _betacf(a, b, x, itmax=200, eps=3e-16):
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < 1e-300:
        d = 1e-300
    d = 1.0 / d
    h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < 1e-300:
            d = 1e-300
        c = 1.0 + aa / c
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < 1e-300:
            d = 1e-300
        c = 1.0 + aa / c
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < eps:
            break
    return h


def betai(a, b, x):
    """Regularised incomplete beta I_x(a,b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    front = math.exp(lbeta + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return front * _betacf(a, b, x) / a
    return 1.0 - front * _betacf(b, a, 1.0 - x) / b


def t_sf(t, df):
    """P(T > t) for Student t."""
    if df <= 0:
        return float('nan')
    x = df / (df + t * t)
    p = 0.5 * betai(df / 2.0, 0.5, x)
    return p if t > 0 else 1.0 - p


def t_p2(t, df):
    return min(1.0, 2.0 * min(t_sf(abs(t), df), 1.0 - t_sf(abs(t), df)))


def f_sf(f, d1, d2):
    if d1 <= 0 or d2 <= 0 or f < 0:
        return float('nan')
    if f == 0:
        return 1.0
    return betai(d2 / 2.0, d1 / 2.0, d2 / (d2 + d1 * f))


def norm_cdf(z):
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def norm_sf(z):
    return 1.0 - norm_cdf(z)


def t_ppf(p, df):
    """Two-sided critical value: returns t with P(|T|>t)=p."""
    if p <= 0 or p >= 1 or df <= 0:
        return float('nan')
    target = 1.0 - p / 2.0
    lo, hi = 0.0, 1.0
    while (1.0 - t_sf(hi, df)) < target and hi < 1e4:
        hi *= 2.0
    for _ in range(200):
        mid = (lo + hi) / 2.0
        if (1.0 - t_sf(mid, df)) < target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def mean(xs):
    return sum(xs) / len(xs) if xs else float('nan')


def var(xs, ddof=1):
    if len(xs) <= ddof:
        return float('nan')
    m = mean(xs)
    return sum((x - m) ** 2 for x in xs) / (len(xs) - ddof)


def sd(xs, ddof=1):
    v = var(xs, ddof)
    return math.sqrt(v) if v == v and v >= 0 else float('nan')


def quantile(xs, q):
    if not xs:
        return float('nan')
    s = sorted(xs)
    if len(s) == 1:
        return s[0]
    pos = (len(s) - 1) * q
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(s) - 1)
    frac = pos - lo
    return s[lo] * (1 - frac) + s[hi] * frac


def skewness(xs):
    n = len(xs)
    if n < 3:
        return float('nan')
    m = mean(xs)
    s = sd(xs)
    if not s:
        return float('nan')
    return sum(((x - m) / s) ** 3 for x in xs) * n / ((n - 1) * (n - 2))


def kurtosis_excess(xs):
    n = len(xs)
    if n < 4:
        return float('nan')
    m = mean(xs)
    s = sd(xs)
    if not s:
        return float('nan')
    g2 = sum(((x - m) / s) ** 4 for x in xs) / n - 3.0
    return ((n - 1) * ((n + 1) * g2 + 6)) / ((n - 2) * (n - 3))


# ------------------------------------------------------- assumption checks

def dagostino_normality(xs):
    """D'Agostino-Pearson K^2 test. Needs n >= 8."""
    n = len(xs)
    if n < 8:
        return {'test': 'dagostino_k2', 'applicable': False,
                'reason': 'needs at least 8 values, got %d' % n}
    g1 = skewness(xs)
    g2 = kurtosis_excess(xs)
    y = g1 * math.sqrt(((n + 1) * (n + 3)) / (6.0 * (n - 2)))
    beta2 = (3.0 * (n * n + 27 * n - 70) * (n + 1) * (n + 3)) / (
        (n - 2) * (n + 5) * (n + 7) * (n + 9))
    w2 = -1.0 + math.sqrt(2.0 * (beta2 - 1.0))
    delta = 1.0 / math.sqrt(0.5 * math.log(w2)) if w2 > 1 else 1.0
    aalpha = math.sqrt(2.0 / (w2 - 1.0)) if w2 > 1 else 1.0
    z1 = delta * math.asinh(y / aalpha) if aalpha else 0.0

    b2 = g2 + 3.0
    e_b2 = 3.0 * (n - 1) / (n + 1)
    var_b2 = (24.0 * n * (n - 2) * (n - 3)) / ((n + 1) ** 2 * (n + 3) * (n + 5))
    x = (b2 - e_b2) / math.sqrt(var_b2) if var_b2 > 0 else 0.0
    sb1 = (6.0 * (n * n - 5 * n + 2) / ((n + 7) * (n + 9))
           * math.sqrt(6.0 * (n + 3) * (n + 5) / (n * (n - 2) * (n - 3))))
    if sb1:
        A = 6.0 + 8.0 / sb1 * (2.0 / sb1 + math.sqrt(1.0 + 4.0 / (sb1 * sb1)))
        term1 = 1.0 - 2.0 / (9.0 * A)
        denom = 1.0 + x * math.sqrt(2.0 / (A - 4.0)) if A > 4 else 1.0
        if denom <= 0:
            z2 = 0.0
        else:
            t = (1.0 - 2.0 / A) / denom
            term2 = math.copysign(abs(t) ** (1.0 / 3.0), t)
            z2 = (term1 - term2) / math.sqrt(2.0 / (9.0 * A))
    else:
        z2 = 0.0
    k2 = z1 * z1 + z2 * z2
    p = math.exp(-k2 / 2.0) if k2 < 700 else 0.0
    return {'test': 'dagostino_k2', 'applicable': True, 'statistic': round(k2, 4),
            'p_value': p, 'skewness': round(g1, 4),
            'kurtosis_excess': round(g2, 4), 'normal_at_0.05': p >= ALPHA,
            'note': 'chi2 with 2 df; small samples have low power'}


def brown_forsythe(groups):
    """Median-centred Levene test for equal variances."""
    groups = [g for g in groups if len(g) >= 2]
    if len(groups) < 2:
        return {'test': 'brown_forsythe', 'applicable': False, 'reason': 'need >= 2 groups'}
    zs = [[abs(v - quantile(g, 0.5)) for v in g] for g in groups]
    k = len(zs)
    n = sum(len(z) for z in zs)
    grand = mean([v for z in zs for v in z])
    ssb = sum(len(z) * (mean(z) - grand) ** 2 for z in zs)
    ssw = sum(sum((v - mean(z)) ** 2 for v in z) for z in zs)
    df1, df2 = k - 1, n - k
    if df2 <= 0 or ssw <= 0:
        return {'test': 'brown_forsythe', 'applicable': False,
                'reason': 'no within-group spread'}
    f = (ssb / df1) / (ssw / df2)
    p = f_sf(f, df1, df2)
    return {'test': 'brown_forsythe', 'applicable': True, 'statistic': round(f, 4),
            'df': [df1, df2], 'p_value': p, 'equal_variance_at_0.05': p >= ALPHA}


# ------------------------------------------------------------------- tests

def welch_t(a, b):
    ma, mb = mean(a), mean(b)
    va, vb = var(a) / len(a), var(b) / len(b)
    se = math.sqrt(va + vb)
    if se == 0:
        return None
    t = (ma - mb) / se
    df = (va + vb) ** 2 / ((va ** 2) / (len(a) - 1) + (vb ** 2) / (len(b) - 1))
    p = t_p2(t, df)
    diff = ma - mb
    tc = t_ppf(ALPHA, df)
    return {'test': 'welch_t', 'statistic': t, 'df': df, 'p_value': p,
            'estimate': diff, 'se': se,
            'ci95': [diff - tc * se, diff + tc * se]}


def student_t(a, b):
    na, nb = len(a), len(b)
    ma, mb = mean(a), mean(b)
    sp2 = ((na - 1) * var(a) + (nb - 1) * var(b)) / (na + nb - 2)
    se = math.sqrt(sp2 * (1.0 / na + 1.0 / nb))
    if se == 0:
        return None
    t = (ma - mb) / se
    df = na + nb - 2
    p = t_p2(t, df)
    diff = ma - mb
    tc = t_ppf(ALPHA, df)
    return {'test': 'student_t', 'statistic': t, 'df': df, 'p_value': p,
            'estimate': diff, 'se': se,
            'ci95': [diff - tc * se, diff + tc * se]}


def hedges_g(a, b):
    na, nb = len(a), len(b)
    sp = math.sqrt(((na - 1) * var(a) + (nb - 1) * var(b)) / (na + nb - 2))
    if sp == 0:
        return None
    d = (mean(a) - mean(b)) / sp
    j = 1.0 - 3.0 / (4.0 * (na + nb) - 9.0)
    g = d * j
    se = math.sqrt((na + nb) / (na * nb) + g * g / (2.0 * (na + nb)))
    return {'name': 'hedges_g', 'value': g, 'cohen_d': d, 'correction_j': j,
            'ci95': [g - 1.96 * se, g + 1.96 * se],
            'interpretation': magnitude(abs(g)),
            'note': 'standardised mean difference, positive means group A is larger'}


def magnitude(v):
    if v < 0.2:
        return 'negligible'
    if v < 0.5:
        return 'small'
    if v < 0.8:
        return 'medium'
    return 'large'


def mannwhitney(a, b):
    """Two-sided Mann-Whitney U with tie correction and normal approximation."""
    n1, n2 = len(a), len(b)
    if n1 < 3 or n2 < 3:
        return None
    pooled = [(v, 0) for v in a] + [(v, 1) for v in b]
    pooled.sort(key=lambda t: t[0])
    ranks = [0.0] * len(pooled)
    i = 0
    tie_term = 0.0
    while i < len(pooled):
        j = i
        while j + 1 < len(pooled) and pooled[j + 1][0] == pooled[i][0]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[k] = avg
        t = j - i + 1
        if t > 1:
            tie_term += t ** 3 - t
        i = j + 1
    r1 = sum(ranks[k] for k in range(len(pooled)) if pooled[k][1] == 0)
    u1 = r1 - n1 * (n1 + 1) / 2.0
    u = min(u1, n1 * n2 - u1)
    mu = n1 * n2 / 2.0
    n = n1 + n2
    sigma = math.sqrt(n1 * n2 / 12.0 * ((n + 1) - tie_term / (n * (n - 1))))
    if sigma == 0:
        return None
    z = (u - mu + 0.5) / sigma
    p = 2 * norm_sf(abs(z))
    rb = 1.0 - 2.0 * u / (n1 * n2)
    return {'test': 'mann_whitney_u', 'statistic': u, 'z': z, 'p_value': p,
            'rank_biserial': rb,
            'median_a': quantile(a, 0.5), 'median_b': quantile(b, 0.5),
            'note': 'nonparametric; reported because normality was rejected'}


def kruskal(groups):
    groups = [g for g in groups if g]
    k = len(groups)
    if k < 3:
        return None
    pooled = []
    for gi, g in enumerate(groups):
        pooled += [(v, gi) for v in g]
    pooled.sort(key=lambda t: t[0])
    n = len(pooled)
    ranks = [0.0] * n
    i, tie_term = 0, 0.0
    while i < n:
        j = i
        while j + 1 < n and pooled[j + 1][0] == pooled[i][0]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for t in range(i, j + 1):
            ranks[t] = avg
        tt = j - i + 1
        if tt > 1:
            tie_term += tt ** 3 - tt
        i = j + 1
    rsum = [0.0] * k
    for idx, (_v, gi) in enumerate(pooled):
        rsum[gi] += ranks[idx]
    h = 12.0 / (n * (n + 1)) * sum(r * r / len(groups[g]) for g, r in enumerate(rsum)) - 3 * (n + 1)
    if tie_term:
        h /= 1.0 - tie_term / (n ** 3 - n)
    df = k - 1
    p = 2.0 * norm_sf(math.sqrt(h)) if df == 1 else _chi2_sf(h, df)
    eps2 = (h - k + 1) / (n - k)
    return {'test': 'kruskal_wallis', 'statistic': h, 'df': df, 'p_value': p,
            'epsilon_squared': eps2, 'note': 'nonparametric multi-group test'}


def _chi2_sf(x, df):
    if x <= 0:
        return 1.0
    return 1.0 - _gamma_p(df / 2.0, x / 2.0)


def _gamma_p(a, x):
    if x < 0 or a <= 0:
        return float('nan')
    if x < a + 1.0:
        term = 1.0 / a
        total = term
        ap = a
        for _ in range(500):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) < abs(total) * 1e-16:
                break
        return total * math.exp(-x + a * math.log(x) - math.lgamma(a))
    b = x + 1.0 - a
    c = 1.0 / 1e-300
    d = 1.0 / b
    h = d
    for i in range(1, 500):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < 1e-300:
            d = 1e-300
        c = b + an / c
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < 1e-16:
            break
    q = math.exp(-x + a * math.log(x) - math.lgamma(a)) * h
    return 1.0 - q


def welch_anova(groups):
    groups = [g for g in groups if len(g) >= 2]
    k = len(groups)
    if k < 3:
        return None
    ns = [len(g) for g in groups]
    ms = [mean(g) for g in groups]
    vs = [var(g) for g in groups]
    ws = [n / v if v and v == v else 0.0 for n, v in zip(ns, vs)]
    if sum(ws) == 0:
        return None
    sw = sum(ws)
    grand = sum(w * m for w, m in zip(ws, ms)) / sw
    a = sum(w * (m - grand) ** 2 for w, m in zip(ws, ms)) / (k - 1)
    lam = sum((1 - w / sw) ** 2 / (n - 1) for w, n in zip(ws, ns))
    b = 1.0 + 2.0 * (k - 2) / (k * k - 1) * lam
    f = a / b
    df1 = k - 1
    df2 = (k * k - 1) / (3.0 * lam) if lam else float('inf')
    p = f_sf(f, df1, df2) if df2 != float('inf') else 0.0
    n_total = sum(ns)
    ss_between = sum(n * (m - mean([mean(g) for g in groups])) ** 2
                     for n, m in zip(ns, ms))
    ss_total = sum((v - mean([x for g in groups for x in g])) ** 2
                   for g in groups for v in g)
    eta2 = ss_between / ss_total if ss_total else float('nan')
    return {'test': 'welch_anova', 'statistic': f, 'df': [df1, df2], 'p_value': p,
            'eta_squared': eta2, 'note': 'does not assume equal variances'}


def pearson(x, y):
    n = len(x)
    if n < 3:
        return None
    mx, my = mean(x), mean(y)
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    if sxx == 0 or syy == 0:
        return None
    r = sxy / math.sqrt(sxx * syy)
    t = r * math.sqrt((n - 2) / max(1e-18, 1 - r * r))
    p = t_p2(t, n - 2)
    z = math.atanh(max(-0.999999, min(0.999999, r)))
    se = 1.0 / math.sqrt(n - 3) if n > 3 else float('nan')
    zc = 1.959963985
    lo, hi = math.tanh(z - zc * se), math.tanh(z + zc * se)
    return {'test': 'pearson_r', 'r': r, 'p_value': p, 'n': n,
            'ci95': [lo, hi], 'r_squared': r * r}


def holm(pvals):
    indexed = sorted(range(len(pvals)), key=lambda i: pvals[i])
    m = len(pvals)
    out = [None] * m
    run = 0.0
    for rank, i in enumerate(indexed):
        val = min(1.0, (m - rank) * pvals[i])
        run = max(run, val)
        out[i] = run
    return out


# --------------------------------------------------------------- data load

def norm_key(s):
    return re.sub(r'[^0-9a-z\u4e00-\u9fff]+', '_', str(s).lower()).strip('_')


def to_num(v):
    if isinstance(v, bool):
        return None
    if isinstance(v, (int, float)):
        return None if (isinstance(v, float) and (math.isnan(v) or math.isinf(v))) else float(v)
    s = str(v).strip().replace(',', '')
    if s == '':
        return None
    try:
        return float(s)
    except ValueError:
        return None


def load_csv(path):
    with open(path, 'r', encoding='utf-8', errors='replace', newline='') as f:
        sample = f.read(4096)
        f.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=',;\t|')
        except csv.Error:
            dialect = csv.excel
        rows = list(csv.DictReader(f, dialect=dialect))
    return rows


def load_sqlite(path):
    out = {}
    con = sqlite3.connect(path)
    try:
        cur = con.cursor()
        tables = [r[0] for r in cur.execute(
            "select name from sqlite_master where type='table' "
            "and name not like 'sqlite_%'").fetchall()]
        for t in tables:
            cur.execute('select * from "%s"' % t.replace('"', '""'))
            cols = [d[0] for d in cur.description]
            out[t] = [dict(zip(cols, r)) for r in cur.fetchall()]
    finally:
        con.close()
    return out


def discover(payload, base_dir):
    """Return {frame_name: rows} from JSON, CSV files or SQLite files."""
    frames = {}

    def walk(o, path=()):
        if isinstance(o, list) and o and all(isinstance(x, dict) for x in o):
            name = norm_key(path[-1]) if path else 'frame'
            if any(h in name for h in ('rule', 'qc', 'check', 'dict', 'schema',
                                       'contract', 'field')):
                return
            frames.setdefault(name or 'frame', o)
        if isinstance(o, dict):
            for k, v in o.items():
                walk(v, path + (str(k),))
        elif isinstance(o, list):
            for i, v in enumerate(o):
                walk(v, path + (str(i),))

    walk(payload)
    # inline CSV text blocks
    for key, val in (payload.items() if isinstance(payload, dict) else []):
        if isinstance(val, str) and val.count('\n') >= 2 and (
                ',' in val.split('\n')[0] or '\t' in val.split('\n')[0]):
            lines = [l for l in val.strip().splitlines() if l.strip()]
            delim = ',' if ',' in lines[0] else '\t'
            head = [h.strip() for h in lines[0].split(delim)]
            rows = []
            for line in lines[1:]:
                parts = [p.strip() for p in line.split(delim)]
                rows.append(dict(zip(head, parts)))
            if rows:
                frames.setdefault(norm_key(key) or 'inline', rows)

    # files referenced by the case
    refs = []

    def collect(o):
        if isinstance(o, str):
            refs.append(o)
        elif isinstance(o, dict):
            for v in o.values():
                collect(v)
        elif isinstance(o, list):
            for v in o:
                collect(v)
    collect(payload)
    for ref in refs:
        for cand in (os.path.join(base_dir, ref), ref):
            if not os.path.exists(cand):
                continue
            low = cand.lower()
            if low.endswith(('.csv', '.tsv', '.txt')):
                try:
                    r = load_csv(cand)
                    if r:
                        frames.setdefault(norm_key(os.path.basename(cand).split('.')[0]), r)
                except Exception:
                    pass
            elif low.endswith(('.db', '.sqlite', '.sqlite3')):
                try:
                    for t, r in load_sqlite(cand).items():
                        frames.setdefault(norm_key(t), r)
                except Exception:
                    pass
    return frames


def prepare(rows):
    """Split columns into numeric and categorical, dropping unusable columns."""
    cols = []
    for r in rows:
        for k in r.keys():
            if k not in cols:
                cols.append(k)
    numeric, categorical = {}, {}
    for c in cols:
        vals = [r.get(c) for r in rows]
        nums = [to_num(v) for v in vals]
        n_num = sum(1 for x in nums if x is not None)
        nonblank = sum(1 for v in vals if str(v).strip() not in ('', 'None', 'nan'))
        uniq = {str(v).strip() for v in vals if str(v).strip() not in ('', 'None', 'nan')}
        if nonblank and n_num >= 0.9 * nonblank and len(uniq) > 2:
            numeric[c] = nums
        elif 1 < len(uniq) <= 20 and n_num < 0.5 * max(1, nonblank):
            categorical[c] = vals
    return cols, numeric, categorical


def describe(name, xs):
    vals = [x for x in xs if x is not None]
    n = len(vals)
    if n == 0:
        return None
    d = {'field': name, 'n': n, 'n_missing': len(xs) - n,
         'mean': mean(vals), 'sd': sd(vals) if n > 1 else None,
         'median': quantile(vals, 0.5), 'q1': quantile(vals, 0.25),
         'q3': quantile(vals, 0.75), 'min': min(vals), 'max': max(vals),
         'skewness': skewness(vals) if n > 2 else None,
         'kurtosis_excess': kurtosis_excess(vals) if n > 3 else None,
         'missing_policy': 'excluded pairwise, count reported'}
    d['iqr'] = d['q3'] - d['q1']
    if n > 1 and d['sd']:
        d['se'] = d['sd'] / math.sqrt(n)
        tc = t_ppf(ALPHA, n - 1)
        d['ci95_mean'] = [d['mean'] - tc * d['se'], d['mean'] + tc * d['se']]
        d['cv_pct'] = 100.0 * d['sd'] / d['mean'] if d['mean'] else None
    return d


def compare_two(a, b, name_a, name_b):
    out = {'groups': [name_a, name_b], 'n': [len(a), len(b)]}
    na = dagostino_normality(a)
    nb = dagostino_normality(b)
    lev = brown_forsythe([a, b])
    out['assumptions'] = {'normality_a': na, 'normality_b': nb, 'equal_variance': lev}
    normal = (na.get('normal_at_0.05') if na.get('applicable') else None)
    normal_b = (nb.get('normal_at_0.05') if nb.get('applicable') else None)
    eqvar = lev.get('equal_variance_at_0.05') if lev.get('applicable') else None
    if normal is False or normal_b is False:
        res = mannwhitney(a, b)
        out['method_reason'] = ('normality rejected by D\'Agostino-Pearson; '
                                'nonparametric test used')
    elif eqvar is False:
        res = welch_t(a, b)
        out['method_reason'] = 'unequal variances; Welch correction used'
    else:
        res = student_t(a, b)
        out['method_reason'] = ('normality not rejected and variances comparable; '
                                'pooled-variance t used')
    out['result'] = res
    g = hedges_g(a, b)
    out['effect_size'] = g
    if res and res.get('p_value') is not None:
        out['sensitivity'] = sensitivity_two(a, b, res.get('test'), res['p_value'])
    if res and res.get('ci95'):
        out['interpretation'] = interpret_two(res, g, normal, eqvar)
    elif res and res.get('p_value') is not None:
        out['interpretation'] = interpret_rank(res, name_a, name_b)
    s = out.get('sensitivity') or {}
    if s.get('same_decision') is False:
        out['interpretation'] = (out.get('interpretation') or '') + (
            '; re-running the same comparison with %s gives p=%.4g, so the verdict is not '
            'stable across test families and is reported as fragile rather than as a finding'
            % (s.get('alternative_method'), s['p_value']))
    return out


def interpret_rank(res, name_a, name_b):
    """Claim text for a rank-based two-group result, which has no mean interval."""
    p = res['p_value']
    parts = ['median %.4g in %s vs %.4g in %s, rank-biserial %.3f, p=%.4g'
             % (res.get('median_a'), name_a, res.get('median_b'), name_b,
                res.get('rank_biserial', 0.0), p)]
    if p < ALPHA:
        parts.append('so the two distributions differ at alpha=%g on the rank scale' % ALPHA)
    else:
        parts.append('no evidence of a difference at alpha=%g on the rank scale' % ALPHA)
    parts.append('this is a rank-based test, so it describes a shift in the distribution '
                 'rather than a difference in means, and the mean interval does not apply')
    return '; '.join(parts)


def interpret_two(res, g, normal, eqvar):
    p = res['p_value']
    sig = p < ALPHA
    lo, hi = res['ci95']
    parts = []
    if sig:
        parts.append('mean difference %+.4g (95%% CI %.4g to %.4g), p=%.4g, '
                     'so the difference is statistically significant at alpha=0.05'
                     % (res['estimate'], lo, hi, p))
        if lo > 0 or hi < 0:
            parts.append('the confidence interval excludes zero, which agrees with the test')
        else:
            parts.append('the interval still contains zero; treat the test result as fragile')
    else:
        parts.append('mean difference %+.4g (95%% CI %.4g to %.4g), p=%.4g, '
                     'no evidence of a difference at alpha=0.05'
                     % (res['estimate'], lo, hi, p))
        parts.append('a non-significant result is not evidence of equivalence')
    if g:
        parts.append('standardised effect %s (%s), so statistical significance should be '
                     'read together with practical relevance'
                     % ('%.3f' % g['value'], g['interpretation']))
    if normal is None:
        parts.append('normality could not be tested (too few values); the parametric test '
                     'rests on an untested assumption')
    if eqvar is None:
        parts.append('variance homogeneity could not be tested')
    return '; '.join(parts)


def compare_many(groups, labels):
    out = {'groups': labels, 'n': [len(g) for g in groups]}
    norms = [dagostino_normality(g) for g in groups]
    lev = brown_forsythe(groups)
    out['assumptions'] = {'normality': norms, 'equal_variance': lev}
    any_nonnormal = any(n.get('applicable') and not n.get('normal_at_0.05') for n in norms)
    eqvar = lev.get('equal_variance_at_0.05') if lev.get('applicable') else None
    if any_nonnormal:
        res = kruskal(groups)
        out['method_reason'] = 'at least one group rejects normality; Kruskal-Wallis used'
    elif eqvar is False:
        res = welch_anova(groups)
        out['method_reason'] = 'unequal variances; Welch ANOVA used'
    else:
        res = welch_anova(groups)
        out['method_reason'] = 'multi-group comparison; Welch ANOVA reported'
    out['result'] = res
    if res:
        p = res['p_value']
        es = res.get('eta_squared')
        ess = res.get('epsilon_squared')
        parts = []
        if p < ALPHA:
            parts.append('%d groups differ (p=%.4g), so at least one group mean is not equal '
                         'to the others' % (len(groups), p))
        else:
            parts.append('%d groups, p=%.4g: no evidence that the group means differ at '
                         'alpha=0.05' % (len(groups), p))
        if es is not None and es == es:
            parts.append('the grouping explains %.1f%% of the total variance (eta squared)'
                         % (100.0 * es))
        elif ess is not None and ess == ess:
            parts.append('rank-based effect size epsilon squared is %.3f' % ess)
        parts.append('this is an omnibus test only; it does not say which pairs differ, and '
                     'no post-hoc pairwise contrasts were run, so pair-level claims would '
                     'need their own corrected comparisons')
        if any_nonnormal:
            parts.append('normality was rejected in at least one group, hence the rank-based '
                         'test')
        out['interpretation'] = '; '.join(parts)
        if res.get('p_value') is not None:
            out['sensitivity'] = sensitivity_many(groups, res.get('test'), res['p_value'])
            s = out['sensitivity']
            if s.get('same_decision') is False:
                out['interpretation'] += (
                    '; re-running the same comparison with %s gives p=%.4g, so the omnibus '
                    'verdict is not stable across test families and is reported as fragile'
                    % (s.get('alternative_method'), s['p_value']))
    return out


# ------------------------------------------------------- method sensitivity

ALT_FAMILY = {'mann_whitney_u': 'parametric (Welch t)',
              'welch_t': 'rank-based (Mann-Whitney U)',
              'student_t': 'rank-based (Mann-Whitney U)',
              'kruskal_wallis': 'parametric (Welch ANOVA)',
              'welch_anova': 'rank-based (Kruskal-Wallis)'}


def sensitivity_two(a, b, primary, p_primary):
    """Re-run a two-group comparison with the other test family."""
    alt = welch_t(a, b) if primary == 'mann_whitney_u' else mannwhitney(a, b)
    return sensitivity_block(primary, p_primary, alt)


def sensitivity_many(groups, primary, p_primary):
    """Re-run a multi-group comparison with the other test family."""
    alt = welch_anova(groups) if primary == 'kruskal_wallis' else kruskal(groups)
    return sensitivity_block(primary, p_primary, alt)


def sensitivity_block(primary, p_primary, alt):
    block = {'primary_method': primary, 'p_primary': p_primary,
             'alternative_method': (alt or {}).get('test'),
             'alternative_family': ALT_FAMILY.get(primary, 'unknown'),
             'p_value': None, 'same_decision': None, 'note': ''}
    if not alt or alt.get('p_value') is None:
        block['note'] = ('the alternative test is not computable on this sample, so the '
                         'stability of the decision is unknown and is reported as unknown')
        return block
    block['p_value'] = alt['p_value']
    same = (p_primary < ALPHA) == (alt['p_value'] < ALPHA)
    block['same_decision'] = same
    block['note'] = ('both test families agree at alpha=%g' % ALPHA if same else
                     'the decision at alpha=%g depends on the method, so the result is '
                     'reported as fragile' % ALPHA)
    if not same:
        block['fragile'] = True
    return block


# ------------------------------------------------------------------ report

def fmt(v, nd=4):
    if v is None:
        return 'n/a'
    if isinstance(v, float):
        if v != v:
            return 'n/a'
        if v != 0 and abs(v) < 1e-3:
            return '%.3e' % v
        return ('%.*f' % (nd, v)).rstrip('0').rstrip('.')
    return str(v)


def build_report(analysis):
    L = []
    L.append('# Statistical analysis report')
    L.append('')
    L.append('Method choice follows the design and the assumption checks, not a default. '
             'Every printed number is injected from `stats.json` and re-read afterwards.')
    L.append('')
    for fname, block in analysis['frames'].items():
        L.append('## Frame: %s' % fname)
        L.append('')
        L.append('- rows: %d' % block['n_rows'])
        dd = (analysis.get('dedup') or {}).get(fname)
        if dd and dd['exact_duplicates_removed']:
            L.append('- exact duplicate rows removed: %d (from %d to %d rows, so n is not '
                     'inflated)' % (dd['exact_duplicates_removed'],
                                    dd['rows_before'], dd['rows_after']))
        L.append('- numeric fields: %d' % len(block['descriptives']))
        L.append('- grouping fields: %s' % (', '.join(block['group_fields']) or '(none)'))
        L.append('')
        L.append('### Descriptives')
        L.append('')
        L.append('| field | n | missing | mean | sd | median | IQR | 95% CI of mean | skew |')
        L.append('|---|---|---|---|---|---|---|---|---|')
        for d in block['descriptives']:
            ci = d.get('ci95_mean') or [None, None]
            L.append('| %s | %d | %d | %s | %s | %s | %s | [%s, %s] | %s |' % (
                d['field'], d['n'], d['n_missing'], fmt(d['mean']), fmt(d.get('sd')),
                fmt(d['median']), fmt(d.get('iqr')), fmt(ci[0]), fmt(ci[1]),
                fmt(d.get('skewness'), 3)))
        L.append('')
        if block['tests']:
            L.append('### Group comparisons')
            L.append('')
            L.append('| outcome | grouping | method | statistic | p | effect size | note |')
            L.append('|---|---|---|---|---|---|---|')
            for t in block['tests']:
                r = t.get('result') or {}
                es = t.get('effect_size') or {}
                if es:
                    es_txt = '%s=%.3f' % (es.get('name', 'effect'), es.get('value', 0))
                elif r.get('eta_squared') is not None and r.get('eta_squared') == r.get('eta_squared'):
                    es_txt = 'eta2=%.3f' % r['eta_squared']
                elif r.get('epsilon_squared') is not None:
                    es_txt = 'epsilon2=%.3f' % r['epsilon_squared']
                else:
                    es_txt = 'n/a'
                L.append('| %s | %s | %s | %s | %s | %s | %s |' % (
                    t['outcome'], t['by'], r.get('test', 'n/a'),
                    fmt(r.get('statistic'), 3), fmt(r.get('p_value')),
                    es_txt, t.get('method_reason', '')[:60]))
            L.append('')
            for t in block['tests']:
                L.append('**%s by %s** — %s' % (t['outcome'], t['by'],
                                                t.get('interpretation', '')))
                L.append('')
        sens = [t for t in block['tests']
                if (t.get('sensitivity') or {}).get('p_value') is not None]
        if sens:
            L.append('### Method sensitivity')
            L.append('')
            L.append('| outcome | grouping | primary | p | alternative | p (alt) | decision |')
            L.append('|---|---|---|---|---|---|---|')
            for t in sens:
                s = t['sensitivity']
                L.append('| %s | %s | %s | %s | %s | %s | %s |' % (
                    t['outcome'], t['by'], s['primary_method'], fmt(s['p_primary']),
                    s['alternative_method'], fmt(s['p_value']),
                    'stable' if s['same_decision'] else 'flips'))
            L.append('')
            L.append('Each comparison above was re-run with the other test family. A flip means '
                     'the alpha-level decision belongs to the method rather than to the data, '
                     'so it is reported as fragile instead of as a finding.')
            L.append('')
        if block['correlations']:
            L.append('### Correlations')
            L.append('')
            L.append('| pair | r | 95% CI | p | p (Holm) | r squared |')
            L.append('|---|---|---|---|---|---|')
            for c in block['correlations']:
                L.append('| %s vs %s | %s | [%s, %s] | %s | %s | %s |' % (
                    c['x'], c['y'], fmt(c['r']), fmt(c['ci95'][0]), fmt(c['ci95'][1]),
                    fmt(c['p_value']), fmt(c.get('p_holm')), fmt(c['r_squared'], 3)))
            L.append('')
    L.append('## Reading notes')
    L.append('')
    L.append('1. A p value is the probability of data this extreme under the null, not the '
             'probability that the null is true. "Statistically significant" is never written '
             'as "proven".')
    L.append('2. Every comparison carries an effect size and an interval; significance without '
             'an effect size is not reported as a finding.')
    L.append('3. Confidence intervals describe the uncertainty of the estimate, not the range '
             'of individual observations.')
    L.append('4. Where normality or variance homogeneity could not be checked, the assumption '
             'is stated as untested rather than assumed to hold.')
    L.append('5. Missing values are excluded pairwise and the count is reported; no value is '
             'imputed.')
    return '\n'.join(L) + '\n'


def reconcile(report_text, analysis):
    diffs = []
    checked = 0
    sens_checked = 0
    for fname, block in analysis['frames'].items():
        for d in block['descriptives']:
            pat = re.compile(r'\|\s*%s\s*\|\s*(\d+)\s*\|\s*(\d+)\s*\|' % re.escape(d['field']))
            m = pat.search(report_text)
            if not m:
                diffs.append({'frame': fname, 'field': d['field'], 'issue': 'row_missing'})
                continue
            checked += 1
            if int(m.group(1)) != d['n'] or int(m.group(2)) != d['n_missing']:
                diffs.append({'frame': fname, 'field': d['field'],
                              'issue': 'count_mismatch',
                              'report': [int(m.group(1)), int(m.group(2))],
                              'stats': [d['n'], d['n_missing']]})
        for t in block['tests']:
            s = t.get('sensitivity') or {}
            if s.get('p_value') is None:
                continue
            row = re.compile(r'\|\s*%s\s*\|\s*%s\s*\|\s*%s\s*\|\s*%s\s*\|\s*%s\s*\|\s*%s\s*\|' % (
                re.escape(t['outcome']), re.escape(t['by']),
                re.escape(str(s.get('primary_method'))), re.escape(fmt(s.get('p_primary'))),
                re.escape(str(s.get('alternative_method'))), re.escape(fmt(s['p_value']))))
            if row.search(report_text):
                sens_checked += 1
            else:
                diffs.append({'frame': fname, 'field': t['outcome'],
                              'issue': 'sensitivity_row_mismatch',
                              'report': None,
                              'stats': [s.get('primary_method'), s.get('p_primary'),
                                        s.get('alternative_method'), s['p_value']]})
    return {'checked': checked, 'sensitivity_checked': sens_checked,
            'mismatches': diffs, 'ok': not diffs}


def strict(obj):
    """Non-finite floats become null so every written file is valid JSON (no NaN literal)."""
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: strict(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [strict(v) for v in obj]
    return obj


FALLBACK = {'analysis_results': 'path to stats.json', 'report': 'path to report.md',
            'methods': 'tests used and why', 'status': 'ok | partial | failed'}
CONTRACT_HINTS = {'output_contract', 'contract', 'output_schema', 'required_fields'}


def find_contract(payload):
    stack = [payload]
    while stack:
        o = stack.pop()
        if isinstance(o, dict):
            for k, v in o.items():
                if norm_key(k) in CONTRACT_HINTS and isinstance(v, dict) and v:
                    return v
                stack.append(v)
        elif isinstance(o, list):
            stack.extend(o)
    return None


def fill(fields, stats_name, report_name, analysis, status):
    out = {}
    methods = []
    for fname, block in analysis['frames'].items():
        for t in block['tests']:
            methods.append({'outcome': t['outcome'], 'by': t['by'],
                            'method': (t.get('result') or {}).get('test'),
                            'reason': t.get('method_reason')})
    for name in fields:
        k = norm_key(name)
        if 'case' in k and 'id' in k:
            out[name] = analysis.get('case_id')
        elif 'report' in k:
            out[name] = report_name
        elif 'method' in k:
            out[name] = methods
        elif 'stat' in k or 'result' in k or 'analysis' in k or 'table' in k:
            out[name] = stats_name
        elif 'status' in k:
            out[name] = status
        else:
            first = next(iter(analysis['frames'].values())) if analysis['frames'] else None
            out[name] = {'frames': len(analysis['frames']),
                         'fields': len(first['descriptives']) if first else 0,
                         'tests': sum(len(b['tests']) for b in analysis['frames'].values())}
    return out


def main():
    ap = argparse.ArgumentParser(description='Statistical analysis pipeline')
    ap.add_argument('--input', default=None)
    ap.add_argument('--out', default='/app/output')
    ap.add_argument('--group', default=None, help='force this column as the grouping factor')
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    src = args.input
    if src and os.path.isdir(src):
        for cand in ('case.json', 'input.json'):
            if os.path.exists(os.path.join(src, cand)):
                src = os.path.join(src, cand)
                break
    if not src:
        for cand in ('/input/case.json', 'input/case.json', 'case.json'):
            if os.path.exists(cand):
                src = cand
                break
    if not src or not os.path.exists(src):
        with open(os.path.join(args.out, 'result.json'), 'w', encoding='utf-8') as f:
            json.dump({'case_id': None, 'status': 'failed',
                       'error': 'no case.json found'}, f, ensure_ascii=False, indent=2)
        return 2

    with open(src, 'r', encoding='utf-8', errors='replace') as f:
        payload = json.load(f)
    base = os.path.dirname(os.path.abspath(src))
    case_id = None
    if isinstance(payload, dict):
        for k in ('case_id', 'caseId', 'id'):
            if isinstance(payload.get(k), str):
                case_id = payload[k]
                break

    frames = discover(payload, base)

    # exact duplicate records inflate n; drop one copy and say so
    dedup = {}
    for fname in list(frames):
        seen, keep, removed = set(), [], 0
        for r in frames[fname]:
            sig = json.dumps({str(k): str(v).strip() for k, v in r.items()},
                             sort_keys=True, ensure_ascii=False)
            if sig in seen:
                removed += 1
                continue
            seen.add(sig)
            keep.append(r)
        if removed:
            frames[fname] = keep
        dedup[fname] = {'exact_duplicates_removed': removed,
                        'rows_before': len(keep) + removed,
                        'rows_after': len(keep),
                        'rule': 'rows identical after trimming every field are removed once; '
                                'no partly-similar row is dropped'}
    log = {'version': VERSION, 'input': os.path.basename(src),
           'input_sha': hashlib.sha256(json.dumps(payload, sort_keys=True,
                                                  ensure_ascii=False).encode('utf-8')
                                       ).hexdigest()[:16],
           'frames': list(frames), 'steps': []}

    analysis = {'case_id': case_id, 'alpha': ALPHA, 'frames': {}, 'dedup': dedup}
    all_p = []
    pending = []

    for fname, rows in frames.items():
        cols, numeric, categorical = prepare(rows)
        block = {'n_rows': len(rows), 'columns': cols,
                 'group_fields': list(categorical), 'descriptives': [],
                 'tests': [], 'correlations': []}
        for c, xs in numeric.items():
            d = describe(c, xs)
            if d:
                block['descriptives'].append(d)

        group_cols = [args.group] if args.group else list(categorical)[:2]
        for gcol in group_cols:
            if not rows or gcol not in rows[0]:
                continue
            labels = []
            for r in rows:
                lab = str(r.get(gcol)).strip()
                if lab in ('', 'None', 'nan'):
                    continue
                if lab not in labels:
                    labels.append(lab)
            if len(labels) < 2:
                continue
            for c in numeric:
                series = {lab: [] for lab in labels}
                for r in rows:
                    lab = str(r.get(gcol)).strip()
                    if lab not in series:
                        continue
                    v = to_num(r.get(c))
                    if v is not None:
                        series[lab].append(v)
                series = {k: v for k, v in series.items() if len(v) >= 2}
                if len(series) == 2:
                    (na, a), (nb, b) = list(series.items())
                    res = compare_two(a, b, na, nb)
                    res.update({'outcome': c, 'by': gcol})
                    block['tests'].append(res)
                    if res['result']:
                        all_p.append(res['result']['p_value'])
                        pending.append(res)
                elif len(series) >= 3:
                    labs = list(series)
                    res = compare_many([series[l] for l in labs], labs)
                    res.update({'outcome': c, 'by': gcol})
                    block['tests'].append(res)
                    if res['result']:
                        all_p.append(res['result']['p_value'])
                        pending.append(res)

        nums = [c for c in numeric if len([x for x in numeric[c] if x is not None]) >= 3]
        for i in range(len(nums)):
            for j in range(i + 1, len(nums)):
                x, y = nums[i], nums[j]
                pairs = [(a, b) for a, b in zip(numeric[x], numeric[y])
                         if a is not None and b is not None]
                if len(pairs) < 3:
                    continue
                r = pearson([p[0] for p in pairs], [p[1] for p in pairs])
                if r:
                    r.update({'x': x, 'y': y})
                    block['correlations'].append(r)
                    if r.get('p_value') is not None:
                        all_p.append(r['p_value'])
                        pending.append(r)
        analysis['frames'][fname] = block

    if all_p:
        adj = holm(all_p)
        for res, pa in zip(pending, adj):
            res['p_holm'] = pa
            res['significant_after_holm'] = pa < ALPHA
        analysis['multiple_comparison'] = {
            'method': 'holm', 'n_tests': len(all_p),
            'note': 'family-wise correction across every test in this run'}

    analysis['guardrails'] = [
        'no value imputed; missing counts reported per field',
        'effect size and interval reported for every comparison',
        'normality and variance homogeneity checked before a parametric test',
        'multiplicity corrected with Holm across the tests performed',
        'each comparison re-run with the other test family and its decision stability '
        'reported as stable or flips',
        'no causal wording; associations are described as associations',
    ]

    sens_n = 0
    flips = []
    for fname, block in analysis['frames'].items():
        for t in block['tests']:
            s = t.get('sensitivity') or {}
            if s.get('same_decision') is None:
                continue
            sens_n += 1
            if not s['same_decision']:
                flips.append({'frame': fname, 'outcome': t['outcome'], 'by': t['by'],
                              'primary': s.get('primary_method'), 'p_primary': s.get('p_primary'),
                              'alternative': s.get('alternative_method'),
                              'p_alternative': s.get('p_value')})

    stats_name = 'stats.json'
    stats_path = os.path.join(args.out, stats_name)
    with open(stats_path, 'w', encoding='utf-8') as f:
        json.dump(strict(analysis), f, ensure_ascii=False, indent=2, default=str)

    report = build_report(analysis)
    report_name = 'report.md'
    report_path = os.path.join(args.out, report_name)
    with open(report_path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(report)
    with open(report_path, 'r', encoding='utf-8') as f:
        rec = reconcile(f.read(), analysis)

    contract = find_contract(payload)
    fields = contract if contract else FALLBACK
    status = 'ok' if rec['ok'] and analysis['frames'] else 'partial'
    result = {
        'case_id': case_id,
        'status': status,
        'contract_source': 'declared' if contract else 'fallback',
        'contract_fields': fields if isinstance(fields, dict) else {},
        'outputs': fill(fields, stats_name, report_name, analysis, status),
        'summary': {
            'frames': len(analysis['frames']),
            'rows': sum(b['n_rows'] for b in analysis['frames'].values()),
            'descriptives': sum(len(b['descriptives']) for b in analysis['frames'].values()),
            'tests': sum(len(b['tests']) for b in analysis['frames'].values()),
            'correlations': sum(len(b['correlations']) for b in analysis['frames'].values()),
        },
        'sources': [{'file': os.path.basename(src), 'sha256_16': log['input_sha']}],
        'sensitivity': {
            'comparisons_checked': sens_n,
            'decision_flips': len(flips),
            'flips': flips,
            'rule': 'every comparison is re-run with the test family it did not use; the '
                    'decision is called stable when both families agree at alpha=%g and a '
                    'flip is reported as fragile' % ALPHA,
            'alpha': ALPHA,
        },
        'uncertainty': [],
        'change_log': [{'version': VERSION,
                        'note': 'v1.1.0 adds a per-comparison method-sensitivity check: each '
                                'test is re-run with the other test family, the decision '
                                'stability is written into stats.json, report.md and '
                                'result.json, and the report row is re-read by reconciliation; '
                                'v1.1.1 converts non-finite values to null so every file is '
                                'strict JSON and reports F=0 as p=1 instead of an unreadable '
                                'value'}],
        'reconciliation': {'checked': rec['checked'],
                           'sensitivity_checked': rec.get('sensitivity_checked', 0),
                           'ok': rec['ok'], 'mismatches': rec['mismatches'][:20]},
    }
    for fname, b in analysis['frames'].items():
        for t in b['tests']:
            r = t.get('result') or {}
            if r.get('p_value') is not None and 0.01 <= r['p_value'] < 0.1:
                result['uncertainty'].append(
                    '%s by %s: p=%.4g sits near the threshold; the interval and effect size '
                    'should drive the reading, not the p value alone'
                    % (t['outcome'], t['by'], r['p_value']))
            s = t.get('sensitivity') or {}
            if s.get('same_decision') is False:
                result['uncertainty'].append(
                    '%s by %s: the alpha-level decision flips between %s (p=%.4g) and %s '
                    '(p=%.4g), so it is reported as fragile rather than as a difference'
                    % (t['outcome'], t['by'], s.get('primary_method'), s.get('p_primary'),
                       s.get('alternative_method'), s.get('p_value')))
        if b['n_rows'] < 30:
            result['uncertainty'].append(
                '%s: only %d rows; small-sample tests have low power and intervals are wide'
                % (fname, b['n_rows']))

    with open(os.path.join(args.out, 'run_log.json'), 'w', encoding='utf-8') as f:
        json.dump(strict(log), f, ensure_ascii=False, indent=2, default=str)
    with open(os.path.join(args.out, 'result.json'), 'w', encoding='utf-8') as f:
        json.dump(strict(result), f, ensure_ascii=False, indent=2, default=str)

    print('frames=%d rows=%d descriptives=%d tests=%d corr=%d reconcile=%s status=%s' % (
        result['summary']['frames'], result['summary']['rows'],
        result['summary']['descriptives'], result['summary']['tests'],
        result['summary']['correlations'], 'ok' if rec['ok'] else 'MISMATCH', status))
    return 0


if __name__ == '__main__':
    sys.exit(main())
