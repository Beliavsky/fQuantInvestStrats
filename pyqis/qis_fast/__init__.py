"""qis_fast: selected functions of qis (QuantInvestStrats) computed by its Fortran translation
(fQuantInvestStrats), called through a C interface with ctypes.

The functions take the arguments of their qis namesakes and return the same kinds of objects:

    to_returns, compute_ewm, compute_ewm_vol, compute_ewm_covar_tensor, compute_ra_perf_table,
    backtest_model_portfolio, estimate_rolling_ewma_covar, bootstrap_price_data

Argument combinations the Fortran interface does not cover are passed to qis itself when it is
importable. Errors reported by the Fortran code raise QisFastError. The shared library is built
with `python python/build.py --shared` in the fQuantInvestStrats repository.

Original Python package: qis by Artur Sepp (MIT License). Fortran translation: MIT License.
"""
from ._lib import QisFastError, available, library_path, load_error
from ._core import (FALLBACKS, FastPortfolioData, backtest_model_portfolio, bootstrap_price_data,
                    compute_ewm, compute_ewm_covar_tensor, compute_ewm_vol, compute_ra_perf_table,
                    estimate_rolling_ewma_covar, to_returns)

__version__ = '0.1.0'

__all__ = ['QisFastError', 'available', 'library_path', 'load_error', 'FALLBACKS', 'FastPortfolioData',
           'to_returns', 'compute_ewm', 'compute_ewm_vol', 'compute_ewm_covar_tensor',
           'compute_ra_perf_table', 'backtest_model_portfolio', 'estimate_rolling_ewma_covar',
           'bootstrap_price_data']
