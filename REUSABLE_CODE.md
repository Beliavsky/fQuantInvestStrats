# Reusable Fortran code in this project

Several modules written for this translation of qis (QuantInvestStrats) fill real gaps in the
Fortran ecosystem and could serve other projects. They fall into three groups by how unusual
they are and how easy they'd be to extract. This isn't based on an exhaustive search, but no
pure-Fortran equivalents are known for most of the first group.

## Most distinctive: file formats and compression in pure Fortran

Fortran programs normally reach these through C libraries, or not at all.

| Module | Lines | What it does | Dependencies |
|---|---:|---|---|
| `qis_deflate` | 337 | Inflate (raw Deflate, gzip, zlib) and CRC-32 | `qis_bytes` only |
| `qis_zip` | 191 | Read ZIP archives (stored and Deflate entries); write archives with stored entries | bytes, deflate |
| `qis_codecs` | 232 | Snappy and LZ4 (block, frame and Hadoop framing), decompression | bytes |
| `qis_zstd` | 971 | Zstandard decompression, XXH64 hash, and a basic compressor | bytes |
| `qis_brotli` | 942 | Full RFC 7932 Brotli decoder, including the static dictionary and all 121 transforms | bytes, plus the dictionary file |
| `qis_parquet` | 1037 | Read and write Apache Parquet: Thrift metadata, dictionary pages, page v1/v2, five codecs | codecs + `tseries` |
| `qis_feather` | 638 | Read and write Feather / Arrow IPC | codecs + `tseries` |
| `qis_xlsx` | 607 | Read and write Excel `.xlsx` (ZIP plus SpreadsheetML), with date conversion | zip + `tseries` |
| `qis_pdf` | 356 | Minimal PDF writer: pages, text, lines, rectangles, text-width metrics | `qis_kinds` only |
| `qis_sql_script` | 695 | SQL script generation, plus SQLite access through the `sqlite3` command-line tool | `tseries` |

These are verified against the reference implementations, not just round-tripped:

- The Brotli decoder matches Python's `brotli` byte for byte on 136 streams (qualities 0–11,
  window sizes from 2¹⁰ to 2²⁴).
- The Parquet and Feather files are tested in both directions with pyarrow and pandas.
- The `.xlsx` files are tested with openpyxl.

**Limits:**

- Deflate, Snappy, LZ4 and Brotli are decompress-only.
- The ZSTD compressor emits only raw and run-length blocks, so its output is valid but barely
  smaller than the input.
- The ZIP writer stores entries uncompressed. Excel and Python read its archives fine, but it
  is not a compressor.

The compression modules depend only on `qis_bytes`, a byte-buffer and file-I/O helper of 335
lines, so they could become a standalone fpm package almost as they are. Parquet, Feather and
xlsx are coupled to the `tseries` type, so reusing them means decoupling them first to work on
plain arrays plus column names.

## Valuable for numerical and financial work

- **`qis_dates` (872 lines): pandas-compatible calendars.** Dates are integer days, and the
  module parses and generates pandas frequency strings: `B`, `W-FRI`, `ME`, `BME`, `QE-NOV`,
  `YE`, `MS`, nth-weekday-of-month, and more. It also handles `infer_freq`, rebalancing
  schedules and annualisation factors, all verified against pandas on 1,714 checks. General
  date libraries such as datetime-fortran exist, but pandas offset semantics like business
  month-end, anchored quarters and frequency inference are rarely available in Fortran.
  Data-pipeline and time-series codes could use it directly.
- **Econometric inference:**
  - `qis_hac`: Newey–West / Bartlett HAC standard errors, including prewhitened variants
  - `qis_regression`, `qis_rolling_regression`: OLS with inference, rolling and EWM betas
  - `qis_multiple_testing`: Bonferroni, Holm and Benjamini–Hochberg-style corrections
  - `qis_sharpe_inference`, `qis_sharpe_difference`: standard errors and tests for Sharpe
    ratios and their differences
  - `qis_bootstrap`: stationary (Politis–Romano), fixed-block and IID bootstraps, with optional
    supplied draws for reproducibility
  - `qis_tail_risk` and `qis_gaussian_var`: tail-risk measures and Gaussian value at risk
- **`qis_ewm` (1,907 lines): exponentially weighted statistics.** EWM means, volatilities,
  covariance and correlation matrices and betas, with explicit missing-value policies (forward
  fill, deflated forward fill, zero fill, NaN fill) and variants such as Newey–West EWM
  volatility. Signal-processing and risk codes need exactly this, and it usually gets
  re-implemented badly.
- **`qis_np_ops` and `qis_stats`: numpy/scipy-style helpers.** NaN-skipping reductions, forward
  and back fill, quantiles, skewness and kurtosis matching `scipy.stats`, and so on. Small, but
  handy when porting numpy code.
- **Portfolio analytics:** the backtester (rebalancing, costs, funding, carry), performance and
  drawdown statistics, risk contributions, and Brinson attribution. These are domain-specific
  but complete, and verified against qis.

## Useful but less unusual

- **`qis_plots` and `qis_plots_ext`: SVG charts with no dependencies.** Line, bar, scatter,
  heatmap and table charts. Fortran has plotting through gnuplot, PLplot or Python bridges; a
  self-contained SVG writer is convenient but not unique.
- **`qis_report_html`: HTML/PDF report layout.** Built around qis factsheets, so it's less
  general.
- **`qis_linalg`: Cholesky and symmetric eigendecomposition.** Fine for small matrices, but
  LAPACK and Fortran stdlib already cover this better.

## Candidates for standalone packages

Two pieces offer the most value for little work:

1. **A standalone compression package**, say `fcompress`: `qis_bytes`, `qis_deflate`,
   `qis_zip`, `qis_codecs`, `qis_zstd` and `qis_brotli`, about 3,000 lines with no other
   dependencies. The Brotli module embeds Google's MIT-licensed dictionary file
   (`data/brotli_dictionary.bin`), so its notice would travel with it.
2. **A pandas-style dates package**: `qis_dates` on its own, which depends only on `qis_kinds`.

A Parquet/Feather reader-writer would be the most novel package of all, but it would first need
decoupling from `tseries` into a column-oriented API. That's a few days of work rather than a
copy.

Both kinds of extraction would fit the list at
[beliavsky.github.io/Fortran-code-on-GitHub](https://beliavsky.github.io/Fortran-code-on-GitHub/),
which has no known pure-Fortran Parquet, Brotli or ZSTD entries.
