# Public-deposit verification

Executed the unmodified `analysis/benchmark_from_csv.py` against the archived de-identified CSV inputs on 28 November 2026.

Verification environment: Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, statsmodels 0.14.6. The original recorded Python version was 3.13.5; this check used the listed verification runtime.

The results were compared with the archived ERBI and paired-flow outputs by facility and parameter, using numerical tolerances of 1e-7 relative and 1e-10 absolute. See `benchmark_comparison.json` for counts and differences. The archived manuscript estimates were retained. This check covers the CSV benchmark only, not raw-data extraction or all historical analyses.

All compared model classifications and numerical outputs agree within tolerance. Three ACF JSON strings differ only in last-digit floating-point serialization; their parsed numerical values also pass. Maximum absolute scalar discrepancy: 4.45e-16 for ERBI; zero for paired-flow outputs.
