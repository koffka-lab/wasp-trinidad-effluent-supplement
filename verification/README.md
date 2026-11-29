# Public-deposit verification

Executed the unmodified `analysis/benchmark_from_csv.py` against the archived de-identified CSV inputs on 28 November 2026.

Verification environment: Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, statsmodels 0.14.6. The original recorded Python version was 3.13.5; this check used the listed verification runtime.

The results were compared with the archived ERBI and paired-flow outputs by facility and parameter, using numerical tolerances of 1e-7 relative and 1e-10 absolute. See `benchmark_comparison.json` for counts and differences. The archived manuscript estimates were retained. This check covers the CSV benchmark only, not raw-data extraction or all historical analyses.

All compared model classifications and numerical outputs agree within tolerance. Three ACF JSON strings differ only in last-digit floating-point serialization; their parsed numerical values also pass. Maximum absolute scalar discrepancy: 4.45e-16 for ERBI; zero for paired-flow outputs.

## Reviewer 1 Comment 5 figure verification

`analysis/all_facility_gam_figures.py` regenerated the four-basis GAM fits for all eight eligible facilities using the same 296 saved observations. All nine checked quantities per facility (annual contrast, interval bounds, p values, EDF, AICc and selected penalties) agree with the archived `gam_basis_sensitivity.csv` within relative tolerance 1e-7 and absolute tolerance 1e-10. No archived model table or input was overwritten.

`all_facility_gam_verification.json` records the eight sample sizes, selected penalties, covariance eigenvalues, band critical values, seed and excluded facilities. Each fit and derivative plot has its own within-facility simultaneous band over the finite plotted grid, generated from 8,000 draws. Bands do not adjust across facilities or incorporate model-selection uncertainty. All covariance matrices had positive minimum eigenvalues. `derived/all_facility_gam_plot_data.csv` supplies the 2,848 plotted rows. The verification used Python 3.12.14 with the pinned package versions.

## Reviewer 1 Comment 6: four-model main figure

`analysis/plot_model_comparison.py` copies 32 facility/model estimates and their directional q values from the unchanged `derived/erbi_model_benchmark.csv`. All eight facilities are shown for each of the four models. The source hash, observation count and interpretation of available intervals are recorded in `model_comparison_verification.json`. No model refitting or replacement of existing result tables is involved. The former HAC-only source CSV is retained; `derived/figure2_model_comparison.csv` is the current figure source.
