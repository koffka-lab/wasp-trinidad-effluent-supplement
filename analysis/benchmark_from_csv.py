#!/usr/bin/env python3
"""Re-run the manuscript's statistical benchmark from de-identified monthly CSVs.

This script does not require the source Excel workbooks or artifact_tool. It reads
``derived/erbi_facility_month_series.csv`` and
``derived/paired_flow_monthly_series.csv`` by default and writes reproduced result
CSVs to ``reproduced/``. Paths can be overridden on the command line.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path
from typing import Sequence

FACILITY_ORDER = ["Biscuit", "Bread/cake", "Cigarette", "Catering", "Concrete", "Drinks", "Poultry", "Quarry", "WWTP", "WTP"]

import numpy as np
import statsmodels.api as sm
from scipy.stats import norm, rankdata, theilslopes
from statsmodels.gam.api import GLMGam
from statsmodels.gam.smooth_basis import (
    GenericSmoothers,
    UnivariateBSplines,
    UnivariateCubicCyclicSplines,
)


def month_time(d: date, origin: date) -> float:
    return ((d.year * 12 + d.month) - (origin.year * 12 + origin.month)) / 12.0


def bh(pvals: Sequence[float]) -> list[float]:
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [math.nan] * n
    previous = 1.0
    for reverse_rank in range(n - 1, -1, -1):
        i = order[reverse_rank]
        rank = reverse_rank + 1
        value = min(previous, float(pvals[i]) * n / rank)
        q[i] = value
        previous = value
    return q


def classify(effect: float, q: float, alpha: float = 0.05) -> str:
    if not np.isfinite(effect) or not np.isfinite(q):
        return "insufficient data"
    if q < alpha:
        return "decline" if effect < 0 else "increase"
    return "no supported trend"


def hac_fit(series: Sequence[tuple[date, float]]) -> dict[str, float]:
    dates = [d for d, _ in series]
    y = np.asarray([v for _, v in series], dtype=float)
    t = np.asarray([month_time(d, dates[0]) for d in dates], dtype=float)
    month = np.asarray([d.month for d in dates], dtype=float)
    X = np.column_stack(
        [np.ones(len(y)), t, np.sin(2 * np.pi * month / 12), np.cos(2 * np.pi * month / 12)]
    )
    fit = sm.OLS(y, X).fit(
        cov_type="HAC", cov_kwds={"maxlags": 3, "use_correction": True}
    )
    ci = fit.conf_int()[1]
    return {
        "slope": float(fit.params[1]),
        "lo": float(ci[0]),
        "hi": float(ci[1]),
        "p": float(fit.pvalues[1]),
    }


def mk_score(values: Sequence[float]) -> float:
    x = np.asarray(values, dtype=float)
    score = 0.0
    for i in range(len(x) - 1):
        score += np.sum(x[i + 1 :] > x[i]) - np.sum(x[i + 1 :] < x[i])
    return float(score)


def mk_variance(values: Sequence[float]) -> float:
    x = np.asarray(values, dtype=float)
    n = len(x)
    _, counts = np.unique(x, return_counts=True)
    tie_term = np.sum(counts * (counts - 1) * (2 * counts + 5))
    return float((n * (n - 1) * (2 * n + 5) - tie_term) / 18.0)


def z_from_score(score: float, variance: float) -> float:
    if not np.isfinite(variance) or variance <= 0:
        return 0.0
    if score > 0:
        return float((score - 1) / math.sqrt(variance))
    if score < 0:
        return float((score + 1) / math.sqrt(variance))
    return 0.0


def seasonal_mk(series: Sequence[tuple[date, float]]) -> dict[str, float | int]:
    by_month: dict[int, list[tuple[date, float]]] = defaultdict(list)
    for d, value in sorted(series):
        by_month[d.month].append((d, float(value)))
    score = 0.0
    variance = 0.0
    slopes: list[float] = []
    informative = 0
    for month in range(1, 13):
        group = by_month.get(month, [])
        if len(group) < 2:
            continue
        informative += 1
        values = [v for _, v in group]
        score += mk_score(values)
        variance += mk_variance(values)
        for i in range(len(group) - 1):
            for j in range(i + 1, len(group)):
                years = month_time(group[j][0], group[i][0])
                if years > 0:
                    slopes.append((group[j][1] - group[i][1]) / years)
    z = z_from_score(score, variance)
    return {
        "s": score,
        "var_s": variance,
        "z": z,
        "p": float(2 * norm.sf(abs(z))),
        "slope": float(statistics.median(slopes)) if slopes else math.nan,
        "informative_months": informative,
        "pairs": len(slopes),
    }


def hamed_rao_mk(
    series: Sequence[tuple[date, float]], lag: int = 3
) -> dict[str, object]:
    values = sorted(series)
    dates = [d for d, _ in values]
    x = np.asarray([v for _, v in values], dtype=float)
    n = len(x)
    score = mk_score(x)
    variance_0 = mk_variance(x)
    t_index = np.arange(1, n + 1, dtype=float)
    sen_per_observation = theilslopes(x, t_index, 0.95).slope
    detrended = x - sen_per_observation * t_index
    ranks = rankdata(detrended)
    centered = ranks - ranks.mean()
    denominator = float(np.sum(centered**2))
    max_lag = min(lag, n - 1)
    acf = [1.0]
    for k in range(1, max_lag + 1):
        acf.append(
            float(np.sum(centered[:-k] * centered[k:]) / denominator)
            if denominator > 0
            else 0.0
        )
    threshold = 1.96 / math.sqrt(n)
    correction_sum = 0.0
    used: list[tuple[int, float]] = []
    for k in range(1, max_lag + 1):
        rho = acf[k]
        if abs(rho) > threshold:
            correction_sum += (n - k) * (n - k - 1) * (n - k - 2) * rho
            used.append((k, rho))
    factor = (
        1.0
        + (2.0 / (n * (n - 1) * (n - 2))) * abs(correction_sum)
        if n > 2
        else 1.0
    )
    variance = variance_0 * factor
    z = z_from_score(score, variance)
    elapsed = np.asarray([month_time(d, dates[0]) for d in dates], dtype=float)
    sen = theilslopes(x, elapsed, 0.95)
    return {
        "s": score,
        "var_s": variance,
        "var_factor": factor,
        "z": z,
        "p": float(2 * norm.sf(abs(z))),
        "slope": float(sen.slope),
        "slope_lo": float(sen.low_slope),
        "slope_hi": float(sen.high_slope),
        "significant_acf": used,
        "acf_threshold": threshold,
    }


def gam_hac(series: Sequence[tuple[date, float]]) -> dict[str, float | int]:
    values = sorted(series)
    dates = [d for d, _ in values]
    y = np.asarray([v for _, v in values], dtype=float)
    t = np.asarray([month_time(d, dates[0]) for d in dates], dtype=float)
    month = np.asarray([d.month for d in dates], dtype=float)
    time_smoother = UnivariateBSplines(
        t,
        df=4,
        degree=3,
        include_intercept=False,
        constraints="center",
        variable_name="time",
    )
    month_smoother = UnivariateCubicCyclicSplines(
        month, df=4, constraints="center", variable_name="month"
    )
    smoother = GenericSmoothers(
        np.column_stack([t, month]), [time_smoother, month_smoother]
    )
    penalty_grid = [0.0, 0.001, 0.01, 0.1, 1.0, 10.0, 100.0]
    candidates: list[tuple[float, float, float, object, float]] = []
    for alpha_time in penalty_grid:
        for alpha_month in penalty_grid:
            try:
                model = GLMGam(
                    y,
                    exog=np.ones((len(y), 1)),
                    smoother=smoother,
                    alpha=[alpha_time, alpha_month],
                    family=sm.families.Gaussian(),
                )
                result = model.fit(
                    cov_type="HAC",
                    cov_kwds={"maxlags": 3, "use_correction": True},
                    maxiter=1000,
                )
                edf = float(np.sum(result.edf))
                aic = float(result.aic)
                denominator = len(y) - edf - 1
                aicc = (
                    aic + 2 * edf * (edf + 1) / denominator
                    if denominator > 0
                    else math.inf
                )
                if np.isfinite(aicc):
                    candidates.append((aicc, alpha_time, alpha_month, result, edf))
            except Exception:
                continue
    if not candidates:
        raise RuntimeError("No GAM candidate converged")
    aicc, alpha_time, alpha_month, result, edf = min(candidates, key=lambda x: x[0])

    season_averaged_design: list[np.ndarray] = []
    for elapsed in t:
        new_x = np.column_stack(
            [np.full(12, elapsed), np.arange(1, 13, dtype=float)]
        )
        basis = smoother.transform(new_x)
        season_averaged_design.append(
            np.concatenate([[1.0], np.mean(basis, axis=0)])
        )
    design = np.asarray(season_averaged_design)
    window = 6 if len(y) < 24 else 12
    contrast = np.mean(design[-window:], axis=0) - np.mean(design[:window], axis=0)
    span = float(np.mean(t[-window:]) - np.mean(t[:window]))
    beta = np.asarray(result.params, dtype=float)
    covariance = np.asarray(result.cov_params(), dtype=float)
    difference = float(contrast @ beta)
    se_difference = float(math.sqrt(max(0.0, contrast @ covariance @ contrast)))
    annual = difference / span if span > 0 else math.nan
    se_annual = se_difference / span if span > 0 else math.nan
    z = annual / se_annual if se_annual > 0 else 0.0

    n_time_basis = int(smoother.smoothers[0].dim_basis)
    restriction = np.zeros((n_time_basis, len(beta)))
    restriction[:, 1 : 1 + n_time_basis] = np.eye(n_time_basis)
    wald = result.wald_test(restriction, scalar=True)
    return {
        "annual_contrast": annual,
        "se": se_annual,
        "lo": annual - 1.96 * se_annual,
        "hi": annual + 1.96 * se_annual,
        "p": float(2 * norm.sf(abs(z))),
        "joint_time_p": float(wald.pvalue),
        "window_months": window,
        "alpha_time": alpha_time,
        "alpha_month": alpha_month,
        "edf": edf,
        "aicc": aicc,
        "span_years": span,
    }


def seasonal_hac_regression(
    rows: Sequence[dict[str, object]], response: str, adjust_flow: bool = False
) -> dict[str, float | int]:
    dates = [r["date"] for r in rows]
    raw = np.asarray([float(r[response]) for r in rows], dtype=float)
    y = np.log1p(raw)
    t = np.asarray([month_time(d, dates[0]) for d in dates], dtype=float)
    month = np.asarray([d.month for d in dates], dtype=float)
    columns = [
        np.ones(len(rows)),
        t,
        np.sin(2 * np.pi * month / 12),
        np.cos(2 * np.pi * month / 12),
    ]
    if adjust_flow:
        flow = np.asarray([float(r["flow"]) for r in rows], dtype=float)
        columns.append(np.log(flow))
    X = np.column_stack(columns)
    fit = sm.OLS(y, X).fit(
        cov_type="HAC", cov_kwds={"maxlags": 3, "use_correction": True}
    )
    ci = fit.conf_int()[1]
    return {
        "n": len(rows),
        "slope": float(fit.params[1]),
        "se": float(fit.bse[1]),
        "lo": float(ci[0]),
        "hi": float(ci[1]),
        "p": float(fit.pvalues[1]),
        "flow_coef": float(fit.params[4]) if adjust_flow else math.nan,
        "flow_p": float(fit.pvalues[4]) if adjust_flow else math.nan,
    }


def write_csv(path: Path, rows: list[dict[str, object]], fields: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def load_erbi(path: Path) -> dict[str, dict[str, object]]:
    grouped: dict[str, list[tuple[date, float]]] = defaultdict(list)
    panels: dict[str, str] = {}
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            facility = row["facility"]
            grouped[facility].append((date.fromisoformat(row["date"]), float(row["erbi"])))
            panels[facility] = row.get("stable_panel", "")
    return {
        facility: {"series": sorted(series), "stable_panel": panels.get(facility, "")}
        for facility, series in grouped.items()
    }


def load_flow(path: Path) -> dict[tuple[str, str], list[dict[str, object]]]:
    grouped: dict[tuple[str, str], list[dict[str, object]]] = defaultdict(list)
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            key = (row["facility"], row["parameter"])
            grouped[key].append(
                {
                    "date": date.fromisoformat(row["date"]),
                    "conc": float(row["concentration_mg_L"]),
                    "flow": float(row["flow_m3_d"]),
                    "load": float(row["nominal_load_kg_d"]),
                }
            )
    return {key: sorted(rows, key=lambda r: r["date"]) for key, rows in grouped.items()}


def run(erbi_file: Path, flow_file: Path, output_dir: Path) -> None:
    erbi_data = load_erbi(erbi_file)
    erbi_rows: list[dict[str, object]] = []
    for facility in FACILITY_ORDER:
        series = erbi_data.get(facility, {}).get("series", [])
        panel = erbi_data.get(facility, {}).get("stable_panel", "")
        if len(series) < 18:
            erbi_rows.append(
                {
                    "facility": facility,
                    "n": len(series),
                    "stable_panel": panel,
                    "status": "insufficient data",
                }
            )
            continue
        hac = hac_fit(series)
        smk = seasonal_mk(series)
        hr = hamed_rao_mk(series, lag=3)
        gam = gam_hac(series)
        erbi_rows.append(
            {
                "facility": facility,
                "n": len(series),
                "stable_panel": panel,
                "hac_effect": hac["slope"],
                "hac_lo": hac["lo"],
                "hac_hi": hac["hi"],
                "hac_p": hac["p"],
                "seasonal_mk_effect": smk["slope"],
                "seasonal_mk_p": smk["p"],
                "seasonal_mk_months": smk["informative_months"],
                "seasonal_mk_pairs": smk["pairs"],
                "hamed_rao_effect": hr["slope"],
                "hamed_rao_p": hr["p"],
                "hamed_rao_factor": hr["var_factor"],
                "hamed_rao_acf": json.dumps(hr["significant_acf"]),
                "gam_effect": gam["annual_contrast"],
                "gam_lo": gam["lo"],
                "gam_hi": gam["hi"],
                "gam_p": gam["p"],
                "gam_joint_p": gam["joint_time_p"],
                "gam_window_months": gam["window_months"],
                "gam_edf": gam["edf"],
                "gam_alpha_time": gam["alpha_time"],
                "gam_alpha_month": gam["alpha_month"],
                "gam_aicc": gam["aicc"],
            }
        )

    eligible = [r for r in erbi_rows if r.get("hac_p") is not None]
    for prefix in ["hac", "seasonal_mk", "hamed_rao", "gam"]:
        q_values = bh([float(r[f"{prefix}_p"]) for r in eligible])
        for row, q in zip(eligible, q_values):
            row[f"{prefix}_q"] = q
            effect_key = "gam_effect" if prefix == "gam" else f"{prefix}_effect"
            row[f"{prefix}_class"] = classify(float(row[effect_key]), q)
    joint_q = bh([float(r["gam_joint_p"]) for r in eligible])
    for row, q in zip(eligible, joint_q):
        row["gam_joint_q"] = q
        if row["gam_class"] == "no supported trend" and q < 0.05:
            row["gam_class"] = "non-monotonic"
    for row in erbi_rows:
        if row.get("hac_p") is None:
            for prefix in ["hac", "seasonal_mk", "hamed_rao", "gam"]:
                row[f"{prefix}_q"] = math.nan
                row[f"{prefix}_class"] = "insufficient data"
            row["gam_joint_q"] = math.nan
        row["hac_class_manuscript"] = (
            "definition-sensitive"
            if row["facility"] == "Drinks" and row.get("hac_class") == "decline"
            else row["hac_class"]
        )

    erbi_fields = [
        "facility",
        "n",
        "stable_panel",
        "hac_effect",
        "hac_lo",
        "hac_hi",
        "hac_p",
        "hac_q",
        "hac_class",
        "hac_class_manuscript",
        "seasonal_mk_effect",
        "seasonal_mk_p",
        "seasonal_mk_q",
        "seasonal_mk_class",
        "seasonal_mk_months",
        "seasonal_mk_pairs",
        "hamed_rao_effect",
        "hamed_rao_p",
        "hamed_rao_q",
        "hamed_rao_class",
        "hamed_rao_factor",
        "hamed_rao_acf",
        "gam_effect",
        "gam_lo",
        "gam_hi",
        "gam_p",
        "gam_q",
        "gam_class",
        "gam_joint_p",
        "gam_joint_q",
        "gam_window_months",
        "gam_edf",
        "gam_alpha_time",
        "gam_alpha_month",
        "gam_aicc",
    ]
    write_csv(output_dir / "erbi_model_benchmark_rerun.csv", erbi_rows, erbi_fields)

    flow_data = load_flow(flow_file)
    flow_rows: list[dict[str, object]] = []
    for (facility, parameter), trajectory in sorted(flow_data.items()):
        load = seasonal_hac_regression(trajectory, "load", adjust_flow=False)
        concentration = seasonal_hac_regression(trajectory, "conc", adjust_flow=False)
        concentration_adjusted = seasonal_hac_regression(
            trajectory, "conc", adjust_flow=True
        )
        load_adjusted = seasonal_hac_regression(trajectory, "load", adjust_flow=True)
        flow_rows.append(
            {
                "facility": facility,
                "parameter": parameter,
                "n": len(trajectory),
                "load_slope": load["slope"],
                "load_lo": load["lo"],
                "load_hi": load["hi"],
                "load_p": load["p"],
                "conc_slope": concentration["slope"],
                "conc_lo": concentration["lo"],
                "conc_hi": concentration["hi"],
                "conc_p": concentration["p"],
                "flow_adjusted_conc_slope": concentration_adjusted["slope"],
                "flow_adjusted_conc_lo": concentration_adjusted["lo"],
                "flow_adjusted_conc_hi": concentration_adjusted["hi"],
                "flow_adjusted_conc_p": concentration_adjusted["p"],
                "flow_coef_conc": concentration_adjusted["flow_coef"],
                "flow_coef_conc_p": concentration_adjusted["flow_p"],
                "flow_adjusted_load_slope": load_adjusted["slope"],
                "flow_adjusted_load_lo": load_adjusted["lo"],
                "flow_adjusted_load_hi": load_adjusted["hi"],
                "flow_adjusted_load_p": load_adjusted["p"],
                "flow_coef_load": load_adjusted["flow_coef"],
                "flow_coef_load_p": load_adjusted["flow_p"],
            }
        )
    for prefix in ["load", "conc", "flow_adjusted_conc", "flow_adjusted_load"]:
        q_values = bh([float(r[f"{prefix}_p"]) for r in flow_rows])
        for row, q in zip(flow_rows, q_values):
            row[f"{prefix}_q"] = q
            row[f"{prefix}_class"] = classify(float(row[f"{prefix}_slope"]), q)
    flow_fields = [
        "facility",
        "parameter",
        "n",
        "load_slope",
        "load_lo",
        "load_hi",
        "load_p",
        "load_q",
        "load_class",
        "conc_slope",
        "conc_lo",
        "conc_hi",
        "conc_p",
        "conc_q",
        "conc_class",
        "flow_adjusted_conc_slope",
        "flow_adjusted_conc_lo",
        "flow_adjusted_conc_hi",
        "flow_adjusted_conc_p",
        "flow_adjusted_conc_q",
        "flow_adjusted_conc_class",
        "flow_coef_conc",
        "flow_coef_conc_p",
        "flow_adjusted_load_slope",
        "flow_adjusted_load_lo",
        "flow_adjusted_load_hi",
        "flow_adjusted_load_p",
        "flow_adjusted_load_q",
        "flow_adjusted_load_class",
        "flow_coef_load",
        "flow_coef_load_p",
    ]
    write_csv(output_dir / "flow_adjusted_trends_rerun.csv", flow_rows, flow_fields)

    print("ERBI benchmark")
    for row in erbi_rows:
        print(
            row["facility"],
            row["n"],
            row["hac_class_manuscript"],
            row["seasonal_mk_class"],
            row["hamed_rao_class"],
            row["gam_class"],
        )
    print("Flow trajectory counts", len(flow_rows))
    for method in ["load", "conc", "flow_adjusted_conc", "flow_adjusted_load"]:
        print(method, dict(Counter(r[f"{method}_class"] for r in flow_rows)))


def parse_args() -> argparse.Namespace:
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--erbi",
        type=Path,
        default=root / "derived" / "erbi_facility_month_series.csv",
    )
    parser.add_argument(
        "--flow",
        type=Path,
        default=root / "derived" / "paired_flow_monthly_series.csv",
    )
    parser.add_argument("--output", type=Path, default=root / "reproduced")
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    run(args.erbi, args.flow, args.output)
