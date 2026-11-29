#!/usr/bin/env python3
"""Statistical benchmark analyses for the Trinidad and Tobago effluent manuscript.

The source Excel workbooks are read through artifact_tool in extract_recent.py. This
script operates on the harmonised records and does not modify the source workbooks.
"""
from __future__ import annotations

import csv
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
import statsmodels.api as sm
from scipy.stats import norm, rankdata, theilslopes
from statsmodels.gam.api import GLMGam
from statsmodels.gam.smooth_basis import (
    GenericSmoothers,
    UnivariateBSplines,
    UnivariateCubicCyclicSplines,
)

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from extract_recent import BASE, CURRENT, extract_summary  # noqa: E402
from analyze_recent import build_series, hac_fit, bh  # noqa: E402

OUT = ROOT / 'derived'
OUT.mkdir(exist_ok=True)
START = date(2021, 1, 1)
END = date(2025, 12, 1)
MASS_PARAMS = {
    'BOD5', 'COD', 'TSS', 'O&G', 'NH3-N', 'TP', 'TRC', 'Chloride',
    'TPH', 'Iron', 'Zinc', 'Cr(VI)', 'Lead'
}


def month_time(d: date, origin: date) -> float:
    return ((d.year * 12 + d.month) - (origin.year * 12 + origin.month)) / 12.0


def mk_score(x: Sequence[float]) -> float:
    a = np.asarray(x, dtype=float)
    n = len(a)
    s = 0.0
    for k in range(n - 1):
        s += np.sum(a[k + 1:] > a[k]) - np.sum(a[k + 1:] < a[k])
    return float(s)


def mk_variance(x: Sequence[float]) -> float:
    a = np.asarray(x, dtype=float)
    n = len(a)
    _, counts = np.unique(a, return_counts=True)
    tie = np.sum(counts * (counts - 1) * (2 * counts + 5))
    return float((n * (n - 1) * (2 * n + 5) - tie) / 18.0)


def z_from_s(s: float, var_s: float) -> float:
    if not np.isfinite(var_s) or var_s <= 0:
        return 0.0
    if s > 0:
        return float((s - 1) / math.sqrt(var_s))
    if s < 0:
        return float((s + 1) / math.sqrt(var_s))
    return 0.0


def seasonal_mk(series: Sequence[tuple[date, float]]) -> dict:
    """Hirsch seasonal Mann-Kendall test using calendar month as season.

    Scores and tie-corrected variances are computed separately within each
    calendar month and summed. Seasonal Sen slope is the median of all
    within-month pairwise slopes expressed per year.
    """
    by_month: dict[int, list[tuple[date, float]]] = defaultdict(list)
    for d, y in sorted(series):
        by_month[d.month].append((d, float(y)))
    s_total = 0.0
    v_total = 0.0
    denom = 0.0
    slopes: list[float] = []
    informative = 0
    for m in range(1, 13):
        vals = sorted(by_month.get(m, []))
        if len(vals) < 2:
            continue
        informative += 1
        x = [y for _, y in vals]
        s_total += mk_score(x)
        v_total += mk_variance(x)
        denom += 0.5 * len(x) * (len(x) - 1)
        for i in range(len(vals) - 1):
            for j in range(i + 1, len(vals)):
                dt = month_time(vals[j][0], vals[i][0])
                if dt > 0:
                    slopes.append((vals[j][1] - vals[i][1]) / dt)
    z = z_from_s(s_total, v_total)
    p = float(2 * norm.sf(abs(z)))
    slope = float(np.nanmedian(slopes)) if slopes else math.nan
    tau = float(s_total / denom) if denom else math.nan
    return {
        's': s_total, 'var_s': v_total, 'z': z, 'p': p,
        'slope': slope, 'tau': tau, 'informative_months': informative,
        'pairs': len(slopes),
    }


def _acf_reference(x: Sequence[float], nlags: int) -> np.ndarray:
    """Autocorrelation convention used by pyMannKendall/Hamed-Rao code."""
    a = np.asarray(x, dtype=float)
    y = a - np.mean(a)
    n = len(a)
    acov = (np.correlate(y, y, 'full') / (n * np.ones(2 * n - 1)))[n - 1:]
    if acov[0] != 0:
        return acov[:nlags + 1] / acov[0]
    return acov[:nlags + 1]


def hamed_rao_mk(series: Sequence[tuple[date, float]], lag: int = 3) -> dict:
    """Hamed-Rao variance-corrected Mann-Kendall test.

    The first three observation lags are considered, matching the manuscript's pre-specified dependence window.
    The variance correction follows the established implementation: detrend
    by the Sen slope, rank the detrended values, retain only significant rank
    autocorrelations, and inflate the tie-corrected variance.
    """
    vals = sorted(series)
    dates = [d for d, _ in vals]
    x = np.asarray([y for _, y in vals], dtype=float)
    n = len(x)
    s = mk_score(x)
    var0 = mk_variance(x)
    # Standard Hamed-Rao implementation detrends on observation order.
    index = np.arange(n, dtype=float)
    sen_index = float(theilslopes(x, index, 0.95).slope)
    detrended = x - (np.arange(1, n + 1, dtype=float) * sen_index)
    ranks = rankdata(detrended)
    max_lag = min(int(lag), n - 1)
    acf = _acf_reference(ranks, max_lag)
    threshold = float(norm.ppf(0.975) / math.sqrt(n))
    sni = 0.0
    used: list[tuple[int, float]] = []
    for i in range(1, max_lag + 1):
        rho = float(acf[i])
        if abs(rho) > threshold:
            sni += (n - i) * (n - i - 1) * (n - i - 2) * rho
            used.append((i, rho))
    factor = 1.0 + (2.0 / (n * (n - 1) * (n - 2))) * abs(sni) if n > 2 else 1.0
    var_adj = var0 * factor
    z = z_from_s(s, var_adj)
    p = float(2 * norm.sf(abs(z)))
    t = np.asarray([month_time(d, dates[0]) for d in dates], dtype=float)
    ts = theilslopes(x, t, 0.95)
    return {
        's': s, 'var_s': var_adj, 'var_factor': factor, 'z': z, 'p': p,
        'slope': float(ts.slope), 'slope_lo': float(ts.low_slope),
        'slope_hi': float(ts.high_slope), 'significant_acf': used,
        'acf_threshold': threshold,
    }


def gam_hac(series: Sequence[tuple[date, float]]) -> dict:
    """Low-rank penalized GAM sensitivity with cyclic month and HAC(3) covariance.

    A cubic B-spline smooth of elapsed time and cyclic cubic smooth of month
    are fitted under a Gaussian identity-link model. Separate time/month
    penalties are selected from a prespecified grid by AICc. To avoid an
    unstable single-boundary comparison, the reported direction is the
    annualized contrast between mean season-averaged fitted ERBI in the first
    and last 12 observed months (six months when n<24). A joint Wald test of
    the time-smooth basis is also returned to identify non-monotonic temporal
    structure.
    """
    vals = sorted(series)
    dates = [d for d, _ in vals]
    y = np.asarray([v for _, v in vals], dtype=float)
    t = np.asarray([month_time(d, dates[0]) for d in dates], dtype=float)
    month = np.asarray([d.month for d in dates], dtype=float)
    # Compact basis is important for n=18--56 monthly records.
    time_s = UnivariateBSplines(
        t, df=4, degree=3, include_intercept=False,
        constraints='center', variable_name='time'
    )
    month_s = UnivariateCubicCyclicSplines(
        month, df=4, constraints='center', variable_name='month'
    )
    smoother = GenericSmoothers(np.column_stack([t, month]), [time_s, month_s])
    grid = [0.0, 0.001, 0.01, 0.1, 1.0, 10.0, 100.0]
    candidates: list[tuple[float, float, float, object, float]] = []
    for at in grid:
        for am in grid:
            try:
                model = GLMGam(
                    y, exog=np.ones((len(y), 1)), smoother=smoother,
                    alpha=[at, am], family=sm.families.Gaussian()
                )
                res = model.fit(
                    cov_type='HAC',
                    cov_kwds={'maxlags': 3, 'use_correction': True},
                    maxiter=1000,
                )
                k_eff = float(np.sum(res.edf))
                aic = float(res.aic)
                if len(y) - k_eff - 1 > 0:
                    aicc = aic + 2 * k_eff * (k_eff + 1) / (len(y) - k_eff - 1)
                else:
                    aicc = math.inf
                if np.isfinite(aicc):
                    candidates.append((aicc, at, am, res, k_eff))
            except Exception:
                continue
    if not candidates:
        raise RuntimeError('No GAM candidate converged')
    aicc, alpha_time, alpha_month, res, edf = min(candidates, key=lambda z: z[0])

    # Season-average each time point over a full calendar cycle, then compare
    # stable early/late windows rather than two potentially influential edges.
    design_by_time = []
    for tt in t:
        new_x = np.column_stack([np.full(12, tt), np.arange(1, 13, dtype=float)])
        basis = smoother.transform(new_x)
        design_by_time.append(np.concatenate([[1.0], np.mean(basis, axis=0)]))
    design_by_time = np.asarray(design_by_time)
    window = 6 if len(y) < 24 else 12
    contrast = np.mean(design_by_time[-window:], axis=0) - np.mean(design_by_time[:window], axis=0)
    span = float(np.mean(t[-window:]) - np.mean(t[:window]))
    beta = np.asarray(res.params, dtype=float)
    cov = np.asarray(res.cov_params(), dtype=float)
    diff = float(contrast @ beta)
    se_diff = float(math.sqrt(max(0.0, contrast @ cov @ contrast)))
    annual = diff / span if span > 0 else math.nan
    se_annual = se_diff / span if span > 0 else math.nan
    z = annual / se_annual if se_annual > 0 else 0.0
    p = float(2 * norm.sf(abs(z)))

    # Joint test of the time smooth. A significant joint test with a
    # non-significant early/late contrast flags non-monotonicity rather than a
    # supported monotonic direction.
    n_time_basis = int(smoother.smoothers[0].dim_basis)
    restriction = np.zeros((n_time_basis, len(beta)))
    restriction[:, 1:1 + n_time_basis] = np.eye(n_time_basis)
    wald = res.wald_test(restriction, scalar=True)
    joint_p = float(wald.pvalue)
    return {
        'annual_contrast': annual, 'se': se_annual, 'lo': annual - 1.96 * se_annual,
        'hi': annual + 1.96 * se_annual, 'z': z, 'p': p,
        'joint_time_p': joint_p, 'window_months': window,
        'alpha_time': alpha_time, 'alpha_month': alpha_month,
        'edf': edf, 'aicc': aicc, 'span_years': span,
    }


def classify(effect: float, q: float, alpha: float = 0.05) -> str:
    if not np.isfinite(effect) or not np.isfinite(q):
        return 'insufficient data'
    if q < alpha:
        return 'decline' if effect < 0 else 'increase'
    return 'no supported trend'


def build_paired_trajectories(facility: str, records: list[dict]) -> dict[str, list[dict]]:
    """Create facility-month paired concentration, flow and nominal-load series."""
    by_key: dict[tuple[date, str], dict[str, float]] = defaultdict(dict)
    for r in records:
        if START <= r['date'] <= END:
            by_key[(r['date'], r['station'])][r['parameter']] = float(r['value'])
    station_rows: dict[str, list[dict]] = defaultdict(list)
    for (d, station), vals in by_key.items():
        flow = vals.get('Flow')
        if flow is None or not np.isfinite(flow) or flow <= 0:
            continue
        for p in MASS_PARAMS:
            c = vals.get(p)
            if c is None or not np.isfinite(c) or c < 0:
                continue
            station_rows[p].append({
                'date': d, 'station': station, 'conc': c,
                'flow': flow, 'load': c * flow / 1000.0,
            })
    out: dict[str, list[dict]] = {}
    for p, rows in station_rows.items():
        by_date: dict[date, list[dict]] = defaultdict(list)
        for r in rows:
            by_date[r['date']].append(r)
        traj = []
        for d in sorted(by_date):
            rr = by_date[d]
            traj.append({
                'date': d,
                'conc': float(statistics.median(x['conc'] for x in rr)),
                'flow': float(statistics.median(x['flow'] for x in rr)),
                'load': float(statistics.median(x['load'] for x in rr)),
                'stations': len(rr),
            })
        if len(traj) >= 18 and sum(x['load'] > 0 for x in traj) >= 6:
            out[p] = traj
    return out


def seasonal_hac_regression(rows: Sequence[dict], response: str, adjust_flow: bool = False) -> dict:
    dates = [r['date'] for r in rows]
    y_raw = np.asarray([float(r[response]) for r in rows], dtype=float)
    y = np.log1p(y_raw)
    t = np.asarray([month_time(d, dates[0]) for d in dates], dtype=float)
    m = np.asarray([d.month for d in dates], dtype=float)
    cols = [np.ones(len(rows)), t, np.sin(2 * np.pi * m / 12), np.cos(2 * np.pi * m / 12)]
    if adjust_flow:
        q = np.asarray([float(r['flow']) for r in rows], dtype=float)
        cols.append(np.log(q))
    X = np.column_stack(cols)
    fit = sm.OLS(y, X).fit(cov_type='HAC', cov_kwds={'maxlags': 3, 'use_correction': True})
    ci = fit.conf_int()[1]
    return {
        'n': len(rows), 'slope': float(fit.params[1]), 'se': float(fit.bse[1]),
        'lo': float(ci[0]), 'hi': float(ci[1]), 'p': float(fit.pvalues[1]),
        'flow_coef': float(fit.params[4]) if adjust_flow else math.nan,
        'flow_p': float(fit.pvalues[4]) if adjust_flow else math.nan,
    }


def fmt_p(x: float) -> str:
    if x < 0.0001:
        return '<0.0001'
    return f'{x:.4f}'


def write_csv(path: Path, rows: list[dict], fields: Sequence[str]) -> None:
    with path.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    # Read and cache source records once.
    data: dict[str, tuple[list[dict], dict]] = {}
    for fac, fn in CURRENT.items():
        records, limits, _ = extract_summary(fac, BASE / fn)
        data[fac] = (records, limits)

    erbi_rows: list[dict] = []
    for fac in CURRENT:
        records, limits = data[fac]
        panel, series = build_series(fac, records, limits)
        if len(series) < 18:
            erbi_rows.append({
                'facility': fac, 'n': len(series), 'stable_panel': '; '.join(panel),
                'status': 'insufficient data'
            })
            continue
        hac = hac_fit(series)
        smk = seasonal_mk(series)
        hr = hamed_rao_mk(series, lag=3)
        gam = gam_hac(series)
        erbi_rows.append({
            'facility': fac, 'n': len(series), 'stable_panel': '; '.join(panel),
            'hac_effect': hac['slope'], 'hac_lo': hac['lo'], 'hac_hi': hac['hi'], 'hac_p': hac['p'],
            'seasonal_mk_effect': smk['slope'], 'seasonal_mk_p': smk['p'],
            'seasonal_mk_months': smk['informative_months'], 'seasonal_mk_pairs': smk['pairs'],
            'hamed_rao_effect': hr['slope'], 'hamed_rao_p': hr['p'],
            'hamed_rao_factor': hr['var_factor'],
            'hamed_rao_acf': json.dumps(hr['significant_acf']),
            'gam_effect': gam['annual_contrast'], 'gam_lo': gam['lo'], 'gam_hi': gam['hi'], 'gam_p': gam['p'],
            'gam_joint_p': gam['joint_time_p'], 'gam_window_months': gam['window_months'],
            'gam_edf': gam['edf'], 'gam_alpha_time': gam['alpha_time'],
            'gam_alpha_month': gam['alpha_month'], 'gam_aicc': gam['aicc'],
        })
    eligible = [r for r in erbi_rows if r.get('hac_p') is not None]
    for prefix in ['hac', 'seasonal_mk', 'hamed_rao', 'gam']:
        qvals = bh([float(r[f'{prefix}_p']) for r in eligible])
        for r, q in zip(eligible, qvals):
            r[f'{prefix}_q'] = q
            effect_key = 'gam_effect' if prefix == 'gam' else f'{prefix}_effect'
            r[f'{prefix}_class'] = classify(float(r[effect_key]), q)
    gam_joint_q = bh([float(r['gam_joint_p']) for r in eligible])
    for r, q in zip(eligible, gam_joint_q):
        r['gam_joint_q'] = q
        if r['gam_class'] == 'no supported trend' and q < 0.05:
            r['gam_class'] = 'non-monotonic'
    for r in erbi_rows:
        if r.get('hac_p') is None:
            for prefix in ['hac', 'seasonal_mk', 'hamed_rao', 'gam']:
                r[f'{prefix}_q'] = math.nan
                r[f'{prefix}_class'] = 'insufficient data'
            r['gam_joint_q'] = math.nan
        # Preserve the manuscript's pre-specified stricter primary label for drinks.
        if r['facility'] == 'Drinks' and r.get('hac_class') == 'decline':
            r['hac_class_manuscript'] = 'definition-sensitive'
        else:
            r['hac_class_manuscript'] = r['hac_class']

    erbi_fields = [
        'facility','n','stable_panel',
        'hac_effect','hac_lo','hac_hi','hac_p','hac_q','hac_class','hac_class_manuscript',
        'seasonal_mk_effect','seasonal_mk_p','seasonal_mk_q','seasonal_mk_class','seasonal_mk_months','seasonal_mk_pairs',
        'hamed_rao_effect','hamed_rao_p','hamed_rao_q','hamed_rao_class','hamed_rao_factor','hamed_rao_acf',
        'gam_effect','gam_lo','gam_hi','gam_p','gam_q','gam_class','gam_joint_p','gam_joint_q','gam_window_months','gam_edf','gam_alpha_time','gam_alpha_month','gam_aicc',
    ]
    write_csv(OUT / 'erbi_model_benchmark.csv', erbi_rows, erbi_fields)

    # Flow-aware concentration/load sensitivity.
    flow_rows: list[dict] = []
    for fac in CURRENT:
        records, _ = data[fac]
        for p, traj in sorted(build_paired_trajectories(fac, records).items()):
            load = seasonal_hac_regression(traj, 'load', adjust_flow=False)
            conc = seasonal_hac_regression(traj, 'conc', adjust_flow=False)
            conc_q = seasonal_hac_regression(traj, 'conc', adjust_flow=True)
            load_q = seasonal_hac_regression(traj, 'load', adjust_flow=True)
            flow_rows.append({
                'facility': fac, 'parameter': p, 'n': len(traj),
                'load_slope': load['slope'], 'load_lo': load['lo'], 'load_hi': load['hi'], 'load_p': load['p'],
                'conc_slope': conc['slope'], 'conc_lo': conc['lo'], 'conc_hi': conc['hi'], 'conc_p': conc['p'],
                'flow_adjusted_conc_slope': conc_q['slope'], 'flow_adjusted_conc_lo': conc_q['lo'],
                'flow_adjusted_conc_hi': conc_q['hi'], 'flow_adjusted_conc_p': conc_q['p'],
                'flow_coef_conc': conc_q['flow_coef'], 'flow_coef_conc_p': conc_q['flow_p'],
                'flow_adjusted_load_slope': load_q['slope'], 'flow_adjusted_load_lo': load_q['lo'],
                'flow_adjusted_load_hi': load_q['hi'], 'flow_adjusted_load_p': load_q['p'],
                'flow_coef_load': load_q['flow_coef'], 'flow_coef_load_p': load_q['flow_p'],
            })
    for prefix in ['load', 'conc', 'flow_adjusted_conc', 'flow_adjusted_load']:
        qvals = bh([float(r[f'{prefix}_p']) for r in flow_rows])
        for r, q in zip(flow_rows, qvals):
            r[f'{prefix}_q'] = q
            r[f'{prefix}_class'] = classify(float(r[f'{prefix}_slope']), q)
    flow_fields = [
        'facility','parameter','n',
        'load_slope','load_lo','load_hi','load_p','load_q','load_class',
        'conc_slope','conc_lo','conc_hi','conc_p','conc_q','conc_class',
        'flow_adjusted_conc_slope','flow_adjusted_conc_lo','flow_adjusted_conc_hi','flow_adjusted_conc_p','flow_adjusted_conc_q','flow_adjusted_conc_class',
        'flow_coef_conc','flow_coef_conc_p',
        'flow_adjusted_load_slope','flow_adjusted_load_lo','flow_adjusted_load_hi','flow_adjusted_load_p','flow_adjusted_load_q','flow_adjusted_load_class',
        'flow_coef_load','flow_coef_load_p',
    ]
    write_csv(OUT / 'flow_adjusted_trends.csv', flow_rows, flow_fields)

    # Human-readable summaries used for manuscript editing and audit.
    summary = {
        'erbi_eligible': len(eligible),
        'erbi_class_counts': {
            method: dict(Counter(r[f'{method}_class'] for r in eligible))
            for method in ['hac','seasonal_mk','hamed_rao','gam']
        },
        'flow_trajectories': len(flow_rows),
        'flow_class_counts': {
            method: dict(Counter(r[f'{method}_class'] for r in flow_rows))
            for method in ['load','conc','flow_adjusted_conc','flow_adjusted_load']
        },
        'erbi_rows': erbi_rows,
    }
    (OUT / 'benchmark_summary.json').write_text(json.dumps(summary, indent=2, default=str), encoding='utf-8')

    print('\nERBI benchmark')
    for r in erbi_rows:
        print(r['facility'], r['n'], '|', r['hac_class_manuscript'], fmt_p(r.get('hac_q', math.nan)) if np.isfinite(r.get('hac_q', math.nan)) else '-',
              '| SMK', r['seasonal_mk_class'], fmt_p(r.get('seasonal_mk_q', math.nan)) if np.isfinite(r.get('seasonal_mk_q', math.nan)) else '-',
              '| HR', r['hamed_rao_class'], fmt_p(r.get('hamed_rao_q', math.nan)) if np.isfinite(r.get('hamed_rao_q', math.nan)) else '-',
              '| GAM', r['gam_class'], fmt_p(r.get('gam_q', math.nan)) if np.isfinite(r.get('gam_q', math.nan)) else '-')
    print('\nFlow trajectory counts', len(flow_rows))
    for method, counts in summary['flow_class_counts'].items():
        print(method, counts)


if __name__ == '__main__':
    main()
