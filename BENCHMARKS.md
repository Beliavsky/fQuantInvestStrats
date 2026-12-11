# Fortran vs Python speed comparison

Median wall time of one call, measured by `python python/bench_report.py --run` (Python: `python/bench_qis.py`, Fortran: `bench/bench.f90`). Both sides read the same prices and bootstrap indices and time the computation only (no file I/O). Each case is called once to warm up (numba compilation, caches), then repeatedly (at least 3 calls and 1 s); the median is reported. "Python 1st call" is the warm-up call, which includes numba compilation for the numba-accelerated functions. "Check" compares checksums of the two results (relative difference below 1e-8).

Data sets: **S** = `data/prices.csv` (2608 business days x 5 ETFs, with missing values); **M** = 5000 x 25 and **L** = 10000 x 100 synthetic random-walk prices. The (t, n, n) EWM covariance tensor is skipped for L (8 GB).

- CPU: Intel(R) Core(TM) i3-8350K CPU @ 4.00GHz, single thread on both sides
- Python: Python 3.14.3, numpy 2.4.3, pandas 3.0.1, numba 0.68.1
- Fortran: GCC version 15.0.0 20240707 (experimental), flags `-O3 -march=native`

| set | t x n | function | Python ms | Fortran ms | speedup | Python 1st call ms | check |
|---|---|---|---:|---:|---:|---:|:---:|
| S | 2608 x 5 | `to_returns` | 4.68 | 0.093 | 50.3x | 4.61 | ok |
| S | 2608 x 5 | `compute_ewm span=30` | 4 | 0.154 | 26.0x | 211 | ok |
| S | 2608 x 5 | `compute_ewm_vol` | 4.04 | 0.191 | 21.2x | 13 | ok |
| S | 2608 x 5 | `compute_ewm_covar_tensor` | 3.51 | 0.252 | 13.9x | 8327 | ok |
| S | 2608 x 5 | `compute_ra_perf_table` | 52.3 | 1.74 | 30.1x | 55.9 | ok |
| S | 2608 x 5 | `backtest_model_portfolio QE` | 7.48 | 0.433 | 17.3x | 5242 | ok |
| S | 2608 x 5 | `estimate_rolling_ewma_covar ME` | 50.5 | 0.201 | 251.5x | 2996 | ok |
| S | 2608 x 5 | `bootstrap_price_data 20 paths` | 9.85 | 1.07 | 9.2x | 829 | ok |
| M | 5000 x 25 | `to_returns` | 18.6 | 0.412 | 45.2x | 18.4 | ok |
| M | 5000 x 25 | `compute_ewm span=30` | 9.27 | 1.44 | 6.4x | 9.58 | ok |
| M | 5000 x 25 | `compute_ewm_vol` | 9.51 | 1.72 | 5.5x | 10.3 | ok |
| M | 5000 x 25 | `compute_ewm_covar_tensor` | 42.3 | 13.5 | 3.1x | 41.2 | ok |
| M | 5000 x 25 | `compute_ra_perf_table` | 188 | 12.5 | 15.1x | 186 | ok |
| M | 5000 x 25 | `backtest_model_portfolio QE` | 16 | 3.64 | 4.4x | 15.8 | ok |
| M | 5000 x 25 | `estimate_rolling_ewma_covar ME` | 111 | 2.14 | 52.0x | 179 | ok |
| M | 5000 x 25 | `bootstrap_price_data 20 paths` | 54.2 | 11.6 | 4.7x | 48.8 | ok |
| L | 10000 x 100 | `to_returns` | 87.7 | 4.84 | 18.1x | 86.9 | ok |
| L | 10000 x 100 | `compute_ewm span=30` | 44.2 | 8.64 | 5.1x | 44.9 | ok |
| L | 10000 x 100 | `compute_ewm_vol` | 50.5 | 14.4 | 3.5x | 49.8 | ok |
| L | 10000 x 100 | `compute_ra_perf_table` | 820 | 100 | 8.2x | 824 | ok |
| L | 10000 x 100 | `backtest_model_portfolio QE` | 86.2 | 26.9 | 3.2x | 81.3 | ok |
| L | 10000 x 100 | `estimate_rolling_ewma_covar ME` | 443 | 60.7 | 7.3x | 430 | ok |
| L | 10000 x 100 | `bootstrap_price_data 20 paths` | 559 | 117 | 4.8x | 576 | ok |

Notes:

- `compute_ewm`, `compute_ewm_vol`, `compute_ewm_covar_tensor` and `bootstrap_price_data` call numba-compiled kernels in qis, so their Python times are compiled code plus pandas/numpy overhead; the other functions are pandas / numpy code.
- Fortran has no warm-up cost; the first numba call in a Python session compiles the kernel (seconds, see "Python 1st call"), unless numba's on-disk cache already holds it.
- Startup is not included: importing qis (pandas, scipy, matplotlib, numba) takes about a second or more, a Fortran executable starts in milliseconds.
- The numbers depend on the machine; rerun the benchmark to reproduce them.

