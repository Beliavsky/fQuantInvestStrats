# fqis — Fortran translation of qis (QuantInvestStrats)

A modern-Fortran (2018) translation of the numerical core of
[qis — Quantitative Investment Strategies](https://github.com/ArturSepp/QuantInvestStrats)
by Artur Sepp: performance analytics, return conventions, EWM models, regressions and
statistical inference, bootstrap, regime analysis, portfolio backtesting, risk models,
attribution, FX accounting, stress testing and signal evaluation.

License: MIT (see `LICENSE`), the same license as the original Python package, whose
copyright notice is retained.

## Scope

The Python package is about 100,000 lines, much of it pandas plumbing. Every Python module
that computes numbers has a Fortran counterpart (listed below). The parts that depend on
Python-only libraries are mapped to portable equivalents:

- **plotting** (matplotlib in `qis/plots`): `qis_plots` writes standalone SVG charts for the
  core plot types (time series, NAVs with performance labels, drawdowns, bars, heatmaps such as
  the monthly returns table, scatter with regression line, histogram);
  `example/xfactsheet.f90` builds a mini factsheet. The factsheet layouts of
  `qis/portfolio/reports` (multi-asset, strategy, strategy-vs-benchmark, tracking-error,
  multi-portfolio and the PyBloqs block report, with the `FactsheetConfig` presets) are in
  `qis_factsheets`: they write self-contained multi-page HTML (inline SVG charts, HTML tables,
  CSS page breaks for printing) or direct PDF (`qis_pdf`, no library needed), chosen by the
  file extension; `example/xfactsheets.f90` writes them for `data/prices.csv`. Every generator
  takes the risk-free rate (`rate_dates` / `rates`, or a `factsheet_config_t` built with them:
  the `rates_data` that Python downloads with yfinance) for the excess-return columns, labels
  and the inference appendices; the strategy factsheet has the grouped / look-through pages and
  every optional `add_*` sheet - including the current-signal and weight-change sheets of
  `strategy_signal_factsheet.py`, built from a `StrategySignalData` (`strategy_signal_data_t` of
  `qis_signal_data`, passed as `signal_data`, grouped by `signal_group_data`) - the coverage-audit
  pages of an alpha coverage policy and the performance inference appendix; the strategy-vs-benchmark report adds the Brinson page and its
  optional sheets; the tracking-error report takes a covariance history (`covar_dict` /
  `RiskModel`, e.g. `estimate_rolling_ewma_covar`) for the ex-ante tracking error, risk
  contribution, Brinson and factor pages; the multi-portfolio factsheet has the multi-strategy
  inference overview (one Holm family) and the PyBloqs report the parameter-sensitivity scatter.
  Charts use true alpha (SVG `fill-opacity`, PDF ExtGState `/ca`) for regime shading, matplotlib
  legend locations and the regplot confidence band of the returns scatter. `test_factsheets`
  compares the tables, legends, bar-panel frames, inference summaries and coverage texts cell for
  cell with the real qis factsheets (`python/ref_factsheets.py`).
- **file storage** (`file_utils.py`, `local_path.py`): `qis_file_utils` provides the CSV
  functions (save / load / update panels and dictionaries of panels, file naming) and the
  settings.yaml path lookup. `qis_storage` translates the Excel, feather and parquet functions
  and `sql_engine.py` without external libraries: `.xlsx` (zip + XML; STORED zips written,
  STORED/DEFLATE read via a built-in inflate), feather v2 / Arrow IPC (uncompressed or ZSTD
  written; uncompressed, LZ4 or ZSTD read), parquet (PLAIN uncompressed or ZSTD written;
  PLAIN/dictionary pages, uncompressed/Snappy/GZIP/LZ4 (Hadoop framing)/LZ4_RAW/ZSTD/BROTLI read) and SQL
  as a portable script of CREATE TABLE / INSERT statements (optionally executed into SQLite by the
  `sqlite3` shell). `qis_zstd` is a complete Zstandard (RFC 8878) decompressor (Huffman and FSE
  entropy coding, all block / literals / sequence modes, XXH64 content checksum verified; no
  dictionaries); its compressor writes valid frames of raw and RLE blocks only, so ZSTD files
  written by Fortran are readable by pyarrow but barely smaller than uncompressed ones.
  `qis_brotli` is a complete Brotli (RFC 7932) decompressor (simple and complex prefix codes,
  block switching, context modeling, distance codes, the static dictionary with its 121
  transforms). The 122,784-byte static dictionary (RFC 7932 Appendix A; `c/common/dictionary.bin`
  of [google/brotli](https://github.com/google/brotli), Copyright 2013 Google Inc., MIT License)
  is the data file `data/brotli_dictionary.bin`, read at its first use relative to the working
  directory (the project root); set the environment variable `QIS_BROTLI_DICT` (or call
  `set_brotli_dictionary_path`) to its full path to run from elsewhere. The `sqlite3` shell
  command is `sqlite3` on PATH, or the value of the environment variable `QIS_SQLITE3` (or of
  `set_sqlite3_command`); `python/sqlite3_cli.py` emulates the shell with Python's bundled
  sqlite3 module, e.g. `set QIS_SQLITE3=python c:/path/to/python/sqlite3_cli.py`, and
  `test_storage` uses it when no `sqlite3` is installed. `python/ref_storage.py` writes the files
  that `test_storage` reads (including zstd feather / parquet files and raw zstd frames from
  pyarrow at levels -5 to 22, brotli parquet files at levels 1 to 11 with many pages per column
  and raw brotli streams of Python's `brotli` module (`pip install brotli`) from text-like inputs
  that use the static dictionary and its transforms); after the test, `python python/check_storage.py` checks the files
  the Fortran code wrote (left in `storage_out/`), and the SQLite database, with pandas, pyarrow,
  openpyxl and sqlite3.
- pure pandas reshaping and string formatting (`df_melt.py`, `df_str.py`, `struct_ops.py`)
  have no numeric content and are replaced by plain arrays.

Every translated module is verified against the real Python `qis`: the scripts in `python/`
run the Python functions on the same inputs and write reference outputs to `data/ref/`, and
the programs in `test/` compare the Fortran results (relative tolerance 1e-9 almost
everywhere). About 51,000 checks in 38 test programs pass.

## Conventions

- Dates are integer serial days from 1970-01-01 (`qis_dates`); weekday 0 = Monday.
  Pandas frequency strings (`'B'`, `'W-FRI'`, `'ME'`, `'QE'`, `'YE'`, `'BME'`, `'M-FRI'`, ...)
  are parsed and calendar schedules, `infer_freq` and annualisation factors follow pandas/qis.
- Panels are `x(t, n)` (rows = dates, columns = assets), tensors `a(t, n, n)`; missing values
  are IEEE NaN, as in numpy. `type(tseries)` (`qis_timeseries`) is a minimal DataFrame:
  dates, values and column names, with `read_csv` / `write_csv`.
- Python enums are integer parameters with the Python values (e.g. `NAN_FFILL`, `INIT_X0`,
  `RT_LOG`); keyword defaults are optional arguments; dataclasses are derived types.
- Random procedures (bootstraps, Monte Carlo, synthetic data) accept the random draws or
  indices as optional inputs, so they can reproduce numpy exactly when fed numpy's draws;
  otherwise they use the seedable generator in `qis_stats`.

## Build

With the Fortran Package Manager:

```
fpm build
fpm test
```

or with the bundled script (gfortran), which orders modules by their `use` dependencies:

```
python python/build.py --run                 # build everything and run all tests
python python/build.py --run --only test_ewm # one test
```

Run from the project root (tests read `data/`). Example:
`example/xperf_table.f90` prints a risk-adjusted performance table, drawdown episodes and
EWM volatilities for `data/prices.csv`.

To regenerate the reference data (needs Python with the qis dependencies):
`python python/make_data.py` and then the `python/ref_*.py` scripts.

## Speed

`python python/bench_report.py --run` times representative functions in Python qis
(`python/bench_qis.py`) and in this translation (`bench/bench.f90`, built with
`-O3 -march=native`) on the same data, checks that both computed the same results, and writes
[BENCHMARKS.md](BENCHMARKS.md). On an Intel i3-8350K (one thread on both sides) the Fortran code
is faster in every case: 9-250x on the 2608 x 5 test data, where pandas overhead dominates the
Python times, and 3-18x on a 10000 x 100 panel, where Python spends more of its time in numpy
and numba-compiled code. Fortran also has no warm-up cost, while the first call of a
numba-accelerated qis function in a Python session compiles it (up to 8 s for the EWM covariance
tensor).

[CPP_VS_FORTRAN.md](CPP_VS_FORTRAN.md) discusses how a C++ translation would compare in
effort and speed.

[REUSABLE_CODE.md](REUSABLE_CODE.md) lists the modules that could serve other Fortran projects
(compression codecs, Parquet/Feather/xlsx/PDF writers, pandas-style dates, inference).

## Calling from Python

[pyqis/](pyqis/README.md) holds `qis_fast`, a Python package that calls this Fortran code
through a C interface (`capi/`) with `ctypes`. Its functions (`to_returns`, `compute_ewm`,
`compute_ewm_vol`, `compute_ewm_covar_tensor`, `compute_ra_perf_table`,
`backtest_model_portfolio`, `estimate_rolling_ewma_covar`, `bootstrap_price_data`) take the
arguments of their qis namesakes and return the same pandas / numpy objects, so they can replace
qis calls in existing code; uncovered argument combinations fall back to qis. Fortran errors
raise a Python exception instead of stopping the process.

```
python python/build.py --builddir build_lib --shared   # builds qis_fast.dll into pyqis/qis_fast/
python -m pytest pyqis/tests -q                         # 50 comparisons with qis
```

## Modules (Python source → Fortran module)

| Python | Fortran |
|---|---|
| utils/dates.py, utils/annualisation.py | qis_dates |
| utils/np_ops.py | qis_np_ops |
| utils/df_freq.py (df_asfreq), DataFrame I/O | qis_timeseries |
| scipy.stats / numpy.linalg equivalents | qis_stats, qis_linalg |
| perfstats/returns.py, perfstats/config.py | qis_returns |
| perfstats/perf_stats.py | qis_perf_stats |
| perfstats/desc_table.py | qis_desc_table |
| perfstats/turnover.py, perfstats/drawdown_events.py | qis_turnover |
| perfstats/timeseries_bfill.py | qis_timeseries_bfill |
| perfstats/forward_return_targets.py | qis_forward_return_targets |
| perfstats/sharpe_inference.py | qis_sharpe_inference |
| perfstats/multiple_testing.py | qis_multiple_testing |
| perfstats/tail_risk.py | qis_tail_risk |
| perfstats/significance.py, bootstrap_significance.py | qis_significance, qis_bootstrap_significance |
| perfstats/paired_signal_inference.py | qis_paired_signal_inference |
| perfstats/regime_classifier.py | qis_regime_classifier |
| perfstats/signal_diagnostics.py, signal_ic.py, signal_ic_attribution.py | qis_signal_diagnostics, qis_signal_ic, qis_signal_ic_attribution |
| perfstats/signal_ic_model.py, grouped_asset_ic.py, rolling_signal_monitor.py | qis_signal_ic_model, qis_grouped_asset_ic, qis_rolling_signal_monitor |
| models/linear/ewm.py, ewm_convolution.py, ewm_winsor_outliers.py | qis_ewm, qis_ewm_convolution, qis_ewm_winsor |
| models/linear/corr_cov_matrix.py, auto_corr.py, pca.py, ra_returns.py | qis_corr_cov_matrix, qis_auto_corr, qis_pca, qis_ra_returns |
| models/stats/rolling_stats.py | qis_rolling_stats |
| models/bootstrap/bootstrap_numba.py | qis_bootstrap |
| models/unsmoothing/ar_lag.py, factor_lag.py, joint_lag.py, price_panel.py, dimson_beta.py | qis_ar_lag, qis_factor_lag, qis_joint_lag, qis_price_panel, qis_dimson_beta |
| utils/regression.py, hac_intercept_prewhitening.py, rolling_regression.py | qis_regression, qis_hac, qis_rolling_regression |
| utils/df_agg.py, df_groups.py, df_cut.py, df_to_scores.py, df_to_weights.py, quantile_buckets.py | qis_df_agg, qis_df_cut, qis_df_to_scores, qis_df_to_weights, qis_df_to_weights_ext, qis_quantile_buckets |
| regimes/partition.py, nulls.py, betas.py, premium.py, covariance.py, ewma.py | qis_regime_partition, qis_regime_nulls, qis_regime_betas, qis_regime_premium, qis_regime_covariance, qis_regime_ewma |
| plots/derived/regime_scatter.py, plots/scatter.py (fits) | qis_cond_regression |
| plots/derived/returns_heatmap.py (tables) | qis_periodic_returns |
| portfolio/backtester.py, portfolio_data.py (numerics) | qis_backtester |
| portfolio/risk/contributions.py, risk_model.py, factor_groups.py | qis_risk_contributions, qis_risk_model |
| portfolio/risk/gaussian_var.py, stress_testing.py, one_year_tail_risk.py | qis_gaussian_var, qis_stress_testing, qis_one_year_tail_risk |
| portfolio/risk/ex_post_tracking_error.py, ewm_covar_risk.py | qis_ex_post_tracking_error, qis_ewm_covar_risk |
| portfolio/risk/factor_model.py, ewm_factor_model.py, covariance_forecast.py | qis_factor_model, qis_covariance_forecast |
| portfolio/attribution/* | qis_group_exposures, qis_group_exposures_ext, qis_model_layer, qis_model_feature, qis_brinson, qis_asset_class_beta, qis_portfolio_breadth, qis_component_score_tilt, qis_score_tilt |
| portfolio/stress/* | qis_stress_instruments, qis_stress_accounting, qis_stress_portfolio, qis_stress_scenarios, qis_stress_analytics |
| portfolio/smart_diversification/overlay_curve.py | qis_overlay_curve |
| portfolio/signal_data.py | qis_signal_data |
| portfolio/reports (numeric parts), portfolio_data.py / multi_portfolio_data.py analytics | qis_sharpe_difference, qis_performance_inference, qis_holdings_alpha, qis_portfolio_analytics, qis_portfolio_analytics_ext |
| portfolio_data.py / multi_portfolio_data.py / reports/lookthrough_exposures.py data of the optional factsheet pages (group navs, grouped exposures and pnls, VaR snapshots and stacks, best/worst returns, contributors, attribution data, aligned weights, Brinson) | qis_portfolio_report_data |
| fx/*, portfolio/fx_accounting.py, fx_liquidity.py | qis_fx_rates_data, qis_fx_hedging, qis_fx_returns, qis_fx_returns_ext, qis_fx_accounting, qis_fx_liquidity |
| discrete_portfolio/* | qis_discrete_portfolio |
| datasets/synthetic.py, datasets/significance.py | qis_synthetic, qis_significance_dgp |
| file_utils.py, local_path.py (CSV, paths) | qis_file_utils |
| file_utils.py (Excel, feather, parquet), sql_engine.py | qis_storage (with qis_xlsx, qis_feather, qis_parquet, qis_sql_script, qis_zip, qis_deflate, qis_codecs, qis_zstd, qis_brotli, qis_bytes) |
| plots/* (core chart types, SVG output) | qis_plots |
| plots/derived/*, plots/{bars,boxplot,stackplot,scatter,pie}.py (canvas charts for SVG and PDF) | qis_plots_ext |
| plots/table.py, figure / page layout, HTML (PyBloqs) and PDF output | qis_report_html, qis_pdf |
| portfolio/reports/{config,multi_assets_factsheet,strategy_factsheet,strategy_signal_factsheet,strategy_benchmark_factsheet,strategy_benchmark_tre_factsheet,multi_strategy_factsheet,*_pybloqs}.py | qis_factsheets |

Each source file names the Python file(s) it translates, and each public procedure names
the Python function it translates.

## Notes

- Developed with gfortran 15. That (experimental) compiler miscompiles `intent(out)` dummy
  arrays whose explicit shape is taken from another argument, so the code uses assumed-shape
  dummies throughout.
- All the code is new; no third-party Fortran code was needed. Third-party data: the Brotli
  static dictionary `data/brotli_dictionary.bin` and the context / transform tables in
  `qis_brotli` come from google/brotli (Copyright 2013 Google Inc., MIT License).
