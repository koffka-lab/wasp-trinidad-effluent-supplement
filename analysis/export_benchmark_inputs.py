#!/usr/bin/env python3
"""Export analysis-ready monthly series used in the statistical benchmark.

Source Excel workbooks are read with artifact_tool through extract_recent.py.
No raw workbook is modified. Outputs are de-identified facility-month CSV files.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from extract_recent import BASE, CURRENT, extract_summary  # noqa: E402
from analyze_recent import build_series  # noqa: E402
from benchmark_models import build_paired_trajectories  # noqa: E402

OUT = ROOT / 'derived'
OUT.mkdir(exist_ok=True)


def write(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    erbi_rows: list[dict] = []
    flow_rows: list[dict] = []
    for facility, filename in CURRENT.items():
        records, limits, _ = extract_summary(facility, BASE / filename)
        stable_panel, series = build_series(facility, records, limits)
        for d, erbi in series:
            erbi_rows.append({
                'facility': facility,
                'date': d.isoformat(),
                'erbi': erbi,
                'stable_panel': '; '.join(stable_panel),
                'series_months': len(series),
            })
        for parameter, trajectory in sorted(build_paired_trajectories(facility, records).items()):
            for row in trajectory:
                flow_rows.append({
                    'facility': facility,
                    'parameter': parameter,
                    'date': row['date'].isoformat(),
                    'concentration_mg_L': row['conc'],
                    'flow_m3_d': row['flow'],
                    'nominal_load_kg_d': row['load'],
                    'station_count': row['stations'],
                    'trajectory_months': len(trajectory),
                })
    write(
        OUT / 'erbi_facility_month_series.csv',
        ['facility', 'date', 'erbi', 'stable_panel', 'series_months'],
        erbi_rows,
    )
    write(
        OUT / 'paired_flow_monthly_series.csv',
        ['facility', 'parameter', 'date', 'concentration_mg_L', 'flow_m3_d',
         'nominal_load_kg_d', 'station_count', 'trajectory_months'],
        flow_rows,
    )
    dictionary = [
        {'file': 'erbi_facility_month_series.csv', 'field': 'facility', 'definition': 'Anonymised monitored facility descriptor.'},
        {'file': 'erbi_facility_month_series.csv', 'field': 'date', 'definition': 'First day of the monitoring month (ISO 8601).'},
        {'file': 'erbi_facility_month_series.csv', 'field': 'erbi', 'definition': 'Facility-month median of station-month mean regulatory severity over the stable panel.'},
        {'file': 'erbi_facility_month_series.csv', 'field': 'stable_panel', 'definition': 'Parameters observed in at least 70% of available 2021-2025 facility-months.'},
        {'file': 'paired_flow_monthly_series.csv', 'field': 'concentration_mg_L', 'definition': 'Facility-month median of paired station concentration; non-microbial analytes only.'},
        {'file': 'paired_flow_monthly_series.csv', 'field': 'flow_m3_d', 'definition': 'Facility-month median of paired station daily flow.'},
        {'file': 'paired_flow_monthly_series.csv', 'field': 'nominal_load_kg_d', 'definition': 'Facility-month median of station-level C*Q/1000; not a flow-integrated daily mass.'},
        {'file': 'paired_flow_monthly_series.csv', 'field': 'station_count', 'definition': 'Number of station records contributing to the facility-month median.'},
    ]
    write(OUT / 'benchmark_data_dictionary.csv', ['file', 'field', 'definition'], dictionary)
    print(f'ERBI rows: {len(erbi_rows)}')
    print(f'Paired-flow rows: {len(flow_rows)}')


if __name__ == '__main__':
    main()
