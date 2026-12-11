# qis_fast: qis functions computed by the Fortran translation

`qis_fast` is a small Python package that calls the Fortran translation of qis (this repository)
through a C interface with `ctypes`. Its functions take the arguments of their qis namesakes and
return the same kinds of objects, so they can replace the qis calls in existing code:

```python
import qis_fast as qf

returns = qf.to_returns(prices, freq='ME')                    # DataFrame, as qis.to_returns
vol = qf.compute_ewm_vol(returns, span=20, annualize=True)    # DataFrame
table = qf.compute_ra_perf_table(prices)                      # the qis table, same columns
portfolio = qf.backtest_model_portfolio(prices, weights=[0.3, 0.3, 0.2, 0.1, 0.1])  # qis PortfolioData
covars = qf.estimate_rolling_ewma_covar(prices, rebalancing_freq='ME')  # {date: DataFrame}
paths = qf.bootstrap_price_data(prices, num_samples=100, index_length=261, seed=1)  # [ndarray]
```

| function | qis original |
|---|---|
| `to_returns` | `qis.perfstats.returns.to_returns` |
| `compute_ewm`, `compute_ewm_vol`, `compute_ewm_covar_tensor` | `qis.models.linear.ewm` |
| `compute_ra_perf_table` | `qis.perfstats.perf_stats.compute_ra_perf_table` |
| `backtest_model_portfolio` | `qis.portfolio.backtester.backtest_model_portfolio` |
| `estimate_rolling_ewma_covar` | `qis.models.linear.corr_cov_matrix.estimate_rolling_ewma_covar` |
| `bootstrap_price_data` | `qis.models.bootstrap.bootstrap_numba.bootstrap_price_data` |

Results agree with qis to a relative tolerance of 1e-9: `tests/test_qis_fast.py` runs 50
comparisons over argument combinations on data with missing values. The speed against qis is in
[../BENCHMARKS.md](../BENCHMARKS.md) (the "qis_fast" column): typically 5–25x on 2600 x 5 daily
data and 2–7x on a 10000 x 100 panel, with no numba compilation on the first call.

## Building and installing

The package needs the shared library `qis_fast.dll` (Windows) or `libqis_fast.so`, built from
the Fortran sources with gfortran and gcc:

```
python python/build.py --builddir build_lib --shared               # from the repository root
python python/build.py --builddir build_lib "--opt=-O3 -march=native" --shared   # tuned to this CPU
```

This compiles `src/` and the C interface `capi/`, links the gfortran runtime statically (the
library depends only on system DLLs) and copies the library into `pyqis/qis_fast/`. Then either
add `pyqis` to `sys.path` or install the package, which includes the library:

```
pip install ./pyqis
```

The library is looked up in the environment variable `QIS_FAST_LIB`, then in the package
directory, then in `build/` of the repository. `qf.available()`, `qf.library_path()` and
`qf.load_error()` report the result. A library built with `-march=native` runs only on CPUs with
the same instruction set; the default build is portable.

## Coverage and fallbacks

Each function covers the common arguments of its qis namesake. Arguments outside that coverage
are passed to qis itself when qis is importable (`qf.FALLBACKS['count']` counts these calls),
otherwise `NotImplementedError` is raised:

- `backtest_model_portfolio`: fixed weights (dict, list, ndarray or Series) on a calendar
  rebalancing frequency, with initial nav, management fee, scalar or per-asset rebalancing costs,
  constant trade level and first-date rebalancing. Dated weights (DataFrame), `funding_rate`,
  `instruments_carry` and dated rebalancing costs fall back to qis. The result is a qis
  `PortfolioData` (a `FastPortfolioData` with the same fields when qis is missing), and the qis
  warnings about untraded legs and stale quotes are issued as in qis.
- `compute_ra_perf_table`: default or explicit `PerfParams` (frequencies, return type, a rates
  Series); a non-default `sharpe_convention` falls back to qis.
- `compute_ewm_covar_tensor`: scalar span or decay (per-column spans fall back). The returned
  (t, n, n) array is column-major (numpy order='F'); it indexes like the qis array.
- `bootstrap_price_data`: the `DF_TO_LIST_ARRAYS` output. Without `bootstrapped_indices` the
  indices are drawn by qis `generate_bootstrapped_indices`, so a seed gives the qis paths; with
  qis missing, pass the indices.
- Every function needs a DatetimeIndex of whole days (dates cross the interface as days); an
  index with intraday times falls back to qis.

## Errors

The Fortran code reports invalid input through its `qis_error` (the analogue of qis raising
`ValueError`). Inside the library each entry point guards the call, so such an error raises
`qf.QisFastError` with the Fortran message, and the process and the library keep working:

```python
>>> qf.to_returns(prices, freq='XYZ')
QisFastError: parse_freq: unsupported frequency 'XYZ'
```

Memory the Fortran code allocated before an error is not freed on that path. Calls are serialised
with a lock (the error guard and the result store of the library are global), so threads calling
`qis_fast` concurrently run one after another.

## How it works

- `capi/qis_capi.f90`: `bind(c)` procedures `qfi_<name>` that take column-major arrays with
  explicit sizes, optional arguments as flag-value pairs and strings with their lengths, and call
  the Fortran modules. Results of unknown size (to_returns with a frequency, the rolling
  covariance) are kept in a module store that Python reads with `qf_result_dims` /
  `qf_result_copy`.
- `capi/qis_capi_shim.c`: the exported entry points `qf_<name>`, which set a jump point
  (`__builtin_setjmp`) before calling `qfi_<name>`; the error hook that `qis_error` calls jumps
  back, and the entry point returns -1.
- `qis_fast/_lib.py`: loads the library and declares the entry points for `ctypes`.
- `qis_fast/_core.py`: the qis-compatible functions: pandas / numpy in, one conversion to
  Fortran-order arrays, pandas / numpy out.

## License

MIT. Original Python package qis by Artur Sepp; Fortran translation and this package by
Beliavsky.
