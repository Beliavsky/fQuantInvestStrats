"""qis_fast against qis: the same calls on the same data must give the same results (relative
tolerance 1e-9). Needs the shared library (python python/build.py --shared) and qis: set QIS_SRC
to the qis source directory if qis is not installed.

    python -m pytest pyqis/tests -q
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd
import pytest

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.join(here, '..', '..')
sys.path.insert(0, os.path.join(root, 'pyqis'))
qis_src = os.environ.get('QIS_SRC', r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
if os.path.isdir(qis_src):
    sys.path.insert(0, qis_src)
warnings.filterwarnings('ignore')

import qis_fast as qf  # noqa: E402

qis_ret = pytest.importorskip('qis.perfstats.returns')
import qis.models.linear.ewm as ewm  # noqa: E402
import qis.perfstats.perf_stats as ps  # noqa: E402
import qis.models.bootstrap.bootstrap_numba as bn  # noqa: E402
from qis.perfstats.config import PerfParams, ReturnTypes  # noqa: E402
from qis.models.linear.ewm import NanBackfill, InitType, MeanAdjType  # noqa: E402
from qis.portfolio.backtester import backtest_model_portfolio  # noqa: E402
from qis.models.linear.corr_cov_matrix import estimate_rolling_ewma_covar  # noqa: E402
from qis.utils.dates import TimePeriod  # noqa: E402

pytestmark = pytest.mark.skipif(not qf.available(), reason=f'qis_fast library: {qf.load_error()}')

RTOL = 1e-9


@pytest.fixture(scope='module')
def prices():
    return pd.read_csv(os.path.join(root, 'data', 'prices.csv'), index_col=0, parse_dates=True)


@pytest.fixture(scope='module')
def rates():
    r = pd.read_csv(os.path.join(root, 'data', 'rates.csv'), index_col=0, parse_dates=True)
    return r.iloc[:, 0]


@pytest.fixture(scope='module')
def returns(prices):
    return qis_ret.to_returns(prices)


def close(a, b, what=''):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    assert a.shape == b.shape, f'{what}: shape {a.shape} vs {b.shape}'
    assert np.array_equal(np.isnan(a), np.isnan(b)), f'{what}: NaN pattern differs'
    m = ~np.isnan(a)
    np.testing.assert_allclose(a[m], b[m], rtol=RTOL, atol=1e-12, err_msg=what)


def same_frame(got, ref, what=''):
    assert list(got.columns) == list(ref.columns), what
    assert np.array_equal(got.index.values, ref.index.values), f'{what}: index'
    close(got.to_numpy(dtype=float), ref.to_numpy(dtype=float), what)


# ------------------------------------------------------------------ returns

@pytest.mark.parametrize('kw', [dict(), dict(is_log_returns=True), dict(return_type=ReturnTypes.DIFFERENCE),
                                dict(ffill_nans=False), dict(drop_first=True), dict(is_first_zero=True),
                                dict(freq='ME'), dict(freq='W-WED', is_log_returns=True),
                                dict(freq='QE', include_start_date=True, include_end_date=True)])
def test_to_returns(prices, kw):
    same_frame(qf.to_returns(prices, **kw), qis_ret.to_returns(prices, **kw), str(kw))


def test_to_returns_series(prices):
    got = qf.to_returns(prices['SPY'], freq='ME')
    ref = qis_ret.to_returns(prices['SPY'], freq='ME')
    assert isinstance(got, pd.Series) and got.name == ref.name
    close(got, ref)
    assert np.array_equal(got.index.values, ref.index.values)


# ------------------------------------------------------------------ EWM

@pytest.mark.parametrize('kw', [dict(span=30), dict(ewm_lambda=0.95), dict(span=10, init_type=InitType.ZERO),
                                dict(ewm_lambda=np.array([0.8, 0.85, 0.9, 0.95, 0.97])),
                                dict(ewm_lambda=0.9, init_value=0.01),
                                dict(span=10, is_unit_vol_scaling=True, init_type=InitType.ZERO),
                                dict(ewm_lambda=0.95, nan_backfill=NanBackfill.DEFLATED_FFILL),
                                dict(ewm_lambda=0.95, nan_backfill=NanBackfill.NAN_FILL)])
def test_compute_ewm(returns, kw):
    same_frame(qf.compute_ewm(returns, **kw), ewm.compute_ewm(returns, **kw), str(kw))


def test_compute_ewm_types(returns):
    got = qf.compute_ewm(returns['EEM'], span=15)
    assert isinstance(got, pd.Series)
    close(got, ewm.compute_ewm(returns['EEM'], span=15))
    a = returns.to_numpy()
    got = qf.compute_ewm(a, span=15)
    assert isinstance(got, np.ndarray) and got.shape == a.shape
    close(got, ewm.compute_ewm(a, span=15))


@pytest.mark.parametrize('kw', [dict(), dict(span=40, mean_adj_type=MeanAdjType.EWMA),
                                dict(span=40, mean_adj_type=MeanAdjType.INSAMPLE),
                                dict(span=40, mean_adj_type=MeanAdjType.EXPANDING),
                                dict(span=20, annualize=True), dict(span=20, annualization_factor=52.0),
                                dict(span=20, apply_sqrt=False), dict(span=20, warmup_period=30),
                                dict(span=20, vol_floor_quantile=0.16, vol_floor_quantile_roll_period=260)])
def test_compute_ewm_vol(returns, kw):
    same_frame(qf.compute_ewm_vol(returns, **kw), ewm.compute_ewm_vol(returns, **kw), str(kw))


@pytest.mark.parametrize('kw', [dict(span=30), dict(ewm_lambda=0.95, nan_backfill=NanBackfill.FFILL),
                                dict(ewm_lambda=0.95, nan_backfill=NanBackfill.ZERO_FILL),
                                dict(span=30, is_corr=True)])
def test_compute_ewm_covar_tensor(returns, kw):
    a = returns.to_numpy()
    close(qf.compute_ewm_covar_tensor(a, **kw), ewm.compute_ewm_covar_tensor(a, **kw), str(kw))


# ------------------------------------------------------------------ performance table

def perf_compare(got, ref, what):
    assert list(got.columns) == list(ref.columns), what
    assert list(got.index) == list(ref.index), what
    for c in ref.columns:
        if c in ('Start date', 'End date'):
            assert np.array_equal(pd.to_datetime(got[c]).values.astype('datetime64[D]'),
                                  pd.to_datetime(ref[c]).values.astype('datetime64[D]')), f'{what} {c}'
        else:
            close(got[c].to_numpy(dtype=float), ref[c].to_numpy(dtype=float), f'{what} {c}')


def test_ra_perf_table_default(prices):
    perf_compare(qf.compute_ra_perf_table(prices), ps.compute_ra_perf_table(prices), 'default')


def test_ra_perf_table_params(prices, rates):
    for p in [PerfParams(freq_vol='ME', freq_drawdown='W-FRI', rates_data=rates),
              PerfParams(freq='W-WED', return_type=ReturnTypes.RELATIVE), PerfParams()]:
        perf_compare(qf.compute_ra_perf_table(prices, p), ps.compute_ra_perf_table(prices, p), str(p))


# ------------------------------------------------------------------ backtester

@pytest.mark.parametrize('kw', [dict(weights=np.array([0.3, 0.3, 0.2, 0.1, 0.1])),
                                dict(weights={'SPY': 0.5, 'TLT': 0.3, 'GLD': 0.2}, rebalancing_freq='ME',
                                     rebalancing_costs=0.001, management_fee=0.01,
                                     is_rebalanced_at_first_date=True),
                                dict(weights=[0.2] * 5, rebalancing_freq='W-FRI', initial_nav=1.0,
                                     rebalancing_costs=pd.Series([0.001, 0.002, 0.0, 0.001, 0.003],
                                                                 index=['SPY', 'TLT', 'GLD', 'HYG', 'EEM'])),
                                dict(weights=pd.Series({'GLD': 0.6, 'EEM': 0.4}), rebalancing_freq='YE',
                                     constant_trade_level=100.0)])
def test_backtest_model_portfolio(prices, kw):
    got = qf.backtest_model_portfolio(prices, **kw)
    ref = backtest_model_portfolio(prices, **kw)
    close(got.nav, ref.nav, 'nav')
    assert got.nav.name == ref.nav.name
    for field in ('units', 'weights', 'realized_costs', 'instrument_pnl'):
        same_frame(getattr(got, field), getattr(ref, field), field)
    assert np.array_equal(got.is_rebalancing.to_numpy(), ref.is_rebalancing.to_numpy())
    assert type(got) is type(ref)


# ------------------------------------------------------------------ rolling covariance

@pytest.mark.parametrize('kw', [dict(rebalancing_freq='ME'), dict(),
                                dict(returns_freq='B', rebalancing_freq='ME', span=60, demean=False),
                                dict(rebalancing_freq='ME', is_apply_vol_normalised_returns=True),
                                dict(rebalancing_freq='ME', warmup_period=20, apply_an_factor=False),
                                dict(rebalancing_freq='ME', time_period=TimePeriod('2017-01-01', '2021-12-31'))])
def test_estimate_rolling_ewma_covar(prices, kw):
    got = qf.estimate_rolling_ewma_covar(prices, **kw)
    ref = estimate_rolling_ewma_covar(prices, **kw)
    assert list(pd.DatetimeIndex(list(got.keys())).values) == list(pd.DatetimeIndex(list(ref.keys())).values)
    for k in ref:
        same_frame(got[k], ref[k], str(k))


# ------------------------------------------------------------------ bootstrap

def test_bootstrap_price_data(prices):
    idx = bn.generate_bootstrapped_indices(len(prices) - 1, bn.BootstrapType.STATIONARY, num_samples=4,
                                           index_length=300, block_size=20, seed=3)
    for kw in [dict(), dict(is_log_returns=True), dict(init_to_end=False)]:
        got = qf.bootstrap_price_data(prices, bootstrapped_indices=idx, **kw)
        ref = bn.bootstrap_price_data(prices, bootstrapped_indices=idx, **kw)
        assert len(got) == len(ref)
        for g, r in zip(got, ref):
            close(g, r, str(kw))


def test_bootstrap_price_data_seeded(prices):
    # without indices, the draws are qis's for the same seed
    got = qf.bootstrap_price_data(prices, num_samples=3, index_length=200, seed=7)
    ref = bn.bootstrap_price_data(prices, num_samples=3, index_length=200, seed=7)
    for g, r in zip(got, ref):
        close(g, r, 'seeded')


# ------------------------------------------------------------------ errors and fallbacks

def test_fortran_error_raises(prices):
    with pytest.raises(qf.QisFastError, match='unsupported frequency'):
        qf.to_returns(prices, freq='XYZ')
    # the library keeps working after an error
    same_frame(qf.to_returns(prices, freq='ME'), qis_ret.to_returns(prices, freq='ME'), 'after error')


def test_fallback_dated_weights(prices):
    w = pd.DataFrame([[0.2] * 5], index=[prices.index[0]], columns=prices.columns)
    n0 = qf.FALLBACKS['count']
    got = qf.backtest_model_portfolio(prices, w)
    assert qf.FALLBACKS['count'] == n0 + 1
    close(got.nav, backtest_model_portfolio(prices, w).nav)


def test_no_fallback_on_supported_calls(prices, returns):
    n0 = qf.FALLBACKS['count']
    qf.to_returns(prices, freq='ME')
    qf.compute_ewm_vol(returns, span=20)
    qf.compute_ra_perf_table(prices)
    qf.backtest_model_portfolio(prices, [0.2] * 5)
    qf.estimate_rolling_ewma_covar(prices)
    assert qf.FALLBACKS['count'] == n0


def test_backtest_warnings_match_qis(prices):
    kw = dict(weights=pd.Series({'GLD': 0.6, 'EEM': 0.4}), rebalancing_freq='YE')
    with warnings.catch_warnings(record=True) as wg:
        warnings.simplefilter('always')
        qf.backtest_model_portfolio(prices, **kw)
    with warnings.catch_warnings(record=True) as wr:
        warnings.simplefilter('always')
        backtest_model_portfolio(prices, **kw)
    got = sorted(str(w.message) for w in wg if issubclass(w.category, UserWarning))
    ref = sorted(str(w.message) for w in wr if issubclass(w.category, UserWarning))
    assert got == ref and len(ref) == 2
