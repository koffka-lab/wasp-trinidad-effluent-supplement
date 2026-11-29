# Trinidad effluent study: public supplementary materials

Supplement to **Seasonal variability of effluent quality and estimated nominal daily loads: A management prioritisation framework for Trinidad and Tobago** (Koffka Khan, Winston Elibox and Shanta Ramnath), submitted to *Water, Air, & Soil Pollution*.

Public supplementary revision through Reviewer 1, Comment 6, with the author-supplied facility location map added on 29 November 2026.

- [Online Resource 1: technical supplement](supplement/ESM_1.pdf), with Tables S1–S8 and Figures S1–S2.
- Online Resource 2: the `analysis/`, `derived/`, `data/` and verification files in this repository. Use GitHub **Code → Download ZIP** for a local copy.
- [Section 2.4 model/data guide](supplement/ESM_1.pdf): Section S3 maps the manuscript models and figures to their data and results.
- [Main Figure 1: facility monitoring locations](map/Fig1.svg), with [category-coded coordinates](map/facility_locations.csv) and [coordinate provenance](map/SOURCE_AND_LICENSE.txt).
- [Main Figure 2](figures/Main_Figure_2.pdf) and [its four-model plotted data](derived/figure2_model_comparison.csv). This was Figure 1 before insertion of the study-area map.

## Data and result map

| Item | Data or result | Supplement location |
|---|---|---|
| Shared ERBI input | `derived/erbi_facility_month_series.csv`: 308 rows; 296 observations in eight eligible facilities, plus 12 ineligible WTP observations | S1; Tables S1–S2 |
| Seasonal HAC, Seasonal MK/Sen, Hamed–Rao/Sen and GAM | `derived/erbi_model_benchmark.csv` | Table S3 |
| Model diagnostics | Rank-test counts, rank autocorrelation, GAM windows, penalties, EDF and AICc | Table S5 |
| HAC lag sensitivity | `derived/hac_lag_sensitivity.csv` | Table S7 |
| GAM basis sensitivity | `derived/gam_basis_sensitivity.csv` | Table S8 |
| GAM fits and derivatives for all eight eligible facilities | `supplement/figures/figureS1_all_facilities_gam.pdf` and `figureS2_all_facilities_derivative.pdf`; plotted data in `derived/all_facility_gam_plot_data.csv` | Figures S1–S2 |
| Paired concentration/flow input | `derived/paired_flow_monthly_series.csv`: 1,168 rows | S1 and S3 |
| 35 paired-flow trajectories | `derived/flow_adjusted_trends.csv` | Tables S4 and S6 |
| Main Figure 2 | Four models × eight facilities in `figure2_model_comparison.csv`, copied from `erbi_model_benchmark.csv` | Table S3 |

## Rerun the CSV benchmark

The recorded original environment is Python 3.13.5; pinned package versions are in `requirements.txt`.

```sh
python -m pip install -r requirements.txt
python analysis/benchmark_from_csv.py --output reproduced
```

This reruns eight eligible ERBI series and 35 paired-flow trajectories. All four ERBI models consume each facility's same saved series. The files in `derived/` are the archived inputs and results; new runs write to `reproduced/`. Verification performed for this public deposit is recorded in `verification/README.md`.

`analysis/sensitivity_checks.py` reads the same saved ERBI input and regenerates the lag/basis tables and diagnostic figures. It writes sensitivity CSVs under `derived/` and figures under `manuscript/figures/`; run it on a working copy if preserving the deposit files. It also generates historical main-figure layouts, which precede the present figure numbering and terminology. Its drinks-only figures are historical outputs. The current all-facility figures use the separate command below.

## Reproduce the all-facility figures

```sh
python analysis/all_facility_gam_figures.py --output reproduced_all_facility_figures
```

Figures S1 and S2 cover biscuit, bread/cake, cigarette, catering, drinks, poultry, quarry and WWTP (296 observations). WTP has 12 observations, below the 18-observation threshold; concrete has no recent series. The script reuses the archived four-basis GAM and AICc/HAC(3) specification and verifies each model against the archived outputs before plotting. Bands use 8,000 coefficient draws and are simultaneous over each facility’s plotted grid separately, conditional on the selected model and penalties. They are not simultaneous across facilities, fit/derivative quantities or an uncountable continuum. These are model-shape displays, not residual diagnostic plots; Table S5 contains the numerical diagnostics. Plotted data and the verification JSON are included.

## Reproduce the four-model main figure

```sh
python analysis/plot_model_comparison.py --output reproduced_model_comparison
```

Main Figure 2 (formerly Figure 1) now has four panels: seasonal HAC, seasonal Mann–Kendall/Sen, Hamed–Rao/Sen and penalised GAM. The common order and scale show all eight eligible facilities. The 32 plotted estimates and model-specific directional q values are copied from the archived Table S3 results; no models are refitted. HAC and GAM show the available unadjusted 95% intervals; no rank-test intervals are supplied in the archive, so none are invented. Filled markers indicate directional q < 0.05. The GAM effect is an annualised early–late contrast, not a constant slope; its joint smooth q is a separate test. The drinks joint smooth is supported although its directional contrast is not. `derived/figure2_source.csv` is retained unchanged as the historical HAC-only figure source. The current source is `derived/figure2_model_comparison.csv`; verification is in `verification/model_comparison_verification.json`.

## Reproducibility boundary

The analysis-ready inputs are de-identified facility-month summaries. Original regulatory Excel workbooks, company names and permit identifiers are not published. The author-authorised map addition supplies one coordinate pair per facility category, labelled F01–F10; its WGS 84 / UTM zone 20N interpretation is explicitly assumed because the source workbook omits the CRS. These facility-level coordinates do not resolve every individual sampling station. Workbook-dependent scripts (`extract_recent.py`, `analyze_recent.py`, `benchmark_models.py`, `export_benchmark_inputs.py`) are supplied to document processing; they require authorised source workbooks and the original `artifact_tool` reader. They are not the public rerun entry point.

The CSV runner does not reproduce the original-pH sensitivity, the 36-trajectory primary nominal-load family, November–December contrasts, regulatory-era comparisons or raw-data extraction. The 35 paired-flow trajectories are a separate reconstruction. The revised pH score is documented in main Section 2.2 and implemented by `severity` in `analysis/analyze_recent.py`. Agreement between models is shared-data sensitivity evidence, not independent replication.

The original input/output CSVs and analysis scripts were recovered from the retained full-source archive. Numerical values and script content are retained; the public UTF-8 text files use LF line endings. The technical supplement retains Tables S1–S8 and Section S3. Reviewer 1 Comment 5 expands Figures S1–S2 from drinks alone to all eight eligible facilities, with matching captions, code, plotted data and verification. The previous drinks-only files remain available in the repository history. These updates introduce no new environmental observations or replacement manuscript estimates. `SHA256SUMS.txt` records the deposited file checksums. Original workbooks remain subject to EMA/data-owner/permit-holder authorisation and confidentiality conditions.

## Reproduce the facility location map

```sh
python -m pip install -r map/requirements.txt
python map/render_facility_map.py
```

The author supplied ten category-matched eastings/northings in a separate coordinate workbook. `map/facility_locations.csv` preserves those values and adds F01–F10 labels. WGS 84 / UTM zone 20N (EPSG:32620) is **assumed**, as authorised by the author; the source workbook supplies no datum, zone or positional accuracy. Converted longitude/latitude values are conditional on that assumption. The figure, Methods and caption disclose it. The map shows one supplied monitoring location per facility, with a category legend and an island-context inset. It is not a complete SP/L station inventory, a pollution-severity map or a hydrological attribution analysis. No company identity was inferred from a public register. Coordinate source metadata and checks are in `map/coordinate_metadata.json` and `map/coordinate_checks.json`; coastline attribution and licence texts are retained in `map/`. The original coordinate spreadsheet is not deposited. Existing analytical inputs, model outputs and supplementary Tables S1–S8/Figures S1–S2 are unchanged.

Checksum maintenance: the current SHA256SUMS.txt records the actual deposited bytes. The 29 November map update also reconciles legacy CRLF-versus-LF checksums for eleven CSV files; their already-published data values were not changed. Historical verification JSON source hashes may refer to the original CRLF exports.
