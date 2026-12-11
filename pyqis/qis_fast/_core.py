"""qis functions computed by the Fortran translation (fQuantInvestStrats) through its C
interface. Each function takes the arguments of its qis namesake and returns the same kind of
object; argument combinations the C interface does not cover are passed to qis itself when it
is importable (see FALLBACKS), otherwise NotImplementedError is raised.

Dates cross the interface as whole days: an index with intraday times is passed to qis.
"""
import warnings
from typing import Dict, List, Optional, Union

import numpy as np
import pandas as pd

from . import _lib as L

# the order of the qis enum members, which is also the 1-based code of the Fortran constants
_ENUMS = {
    'ReturnTypes': ['RELATIVE', 'LOG', 'DIFFERENCE', 'LEVEL', 'LEVEL0'],
    'NanBackfill': ['FFILL', 'DEFLATED_FFILL', 'ZERO_FILL', 'NAN_FILL'],
    'InitType': ['ZERO', 'X0', 'MEAN', 'VAR'],
    'MeanAdjType': ['NONE', 'INSAMPLE', 'EXPANDING', 'EWMA'],
    'BootstrapType': ['IID', 'STATIONARY', 'FIXED_BLOCK'],
}

# perf_stat_names of the Fortran module qis_perf_stats (values columns), and the qis table columns
_PERF_STATS = ['Total', 'P.a. return', 'P.a. excess return', 'An. log return', 'An. log return ex',
               '1$ Invested', 'Num Years', 'Start', 'End', 'Sharpe (rf=0)', 'Ex Sharpe', 'Log Sharpe',
               'Log Ex Sharpe', 'Sortino', 'Calmar', 'Vol', 'DownVol', 'AvgLogReturn',
               'Avg Arith Return', 'An. arith return', 'Avg Arith Ex return',
               'An. arith excess return', 'Sharpe Arith', 'Ex Sharpe Arith', 'Num Obs', 'Max DD',
               'Current DD', 'Max DD/Vol', 'Worst', 'Best', 'Skewness', 'Kurtosis', 'Ex-post TRE',
               'Alpha', 'An Alpha', 'Beta', 'R2', 'p-Alpha']
_RA_TABLE_COLUMNS = _PERF_STATS[:7] + ['Start date', 'End date'] + _PERF_STATS[7:32]

FALLBACKS = {'count': 0}  # number of calls passed to qis (for tests and benchmarks)


# ------------------------------------------------------------------ helpers

def _code(value, enum_name: str) -> int:
    """Fortran code of a qis enum member, its name, or an int code"""
    names = _ENUMS[enum_name]
    if isinstance(value, (int, np.integer)) and not isinstance(value, bool):
        if 1 <= int(value) <= len(names):
            return int(value)
        raise ValueError(f'{enum_name} code {value} out of range')
    name = getattr(value, 'name', value)
    if isinstance(name, str) and name.upper() in names:
        return names.index(name.upper()) + 1
    raise ValueError(f'unsupported {enum_name}: {value!r}')


def _qis(module: str):
    """import a qis module (for fallbacks and qis result types); None when qis is missing"""
    try:
        import importlib
        return importlib.import_module(module)
    except ImportError:
        return None


def _fallback(module: str, func: str, reason: str, *args, **kwargs):
    mod = _qis(module)
    if mod is None:
        raise NotImplementedError(f'qis_fast.{func}: {reason}, and qis is not importable for the fallback')
    FALLBACKS['count'] += 1
    return getattr(mod, func)(*args, **kwargs)


def _day_index(index) -> Optional[np.ndarray]:
    """int32 days since 1970-01-01 of a DatetimeIndex of whole days; None if not representable"""
    if not isinstance(index, pd.DatetimeIndex):
        return None
    idx = index.tz_localize(None) if index.tz is not None else index
    days = idx.values.astype('datetime64[D]')
    if not np.array_equal(days.astype(idx.values.dtype), idx.values):
        return None  # intraday times
    return days.astype(np.int64).astype(np.int32)


def _to_index(days: np.ndarray, like: pd.DatetimeIndex) -> pd.DatetimeIndex:
    """DatetimeIndex of int days with the dtype, time zone and name of like"""
    idx = pd.DatetimeIndex(days.astype('datetime64[D]').astype(like.dtype if like.tz is None
                                                                  else 'datetime64[ns]'))
    if like.tz is not None:
        idx = idx.tz_localize(like.tz)
    return idx.rename(like.name)


def _as_frame(data):
    """(DataFrame, kind) of a Series / DataFrame, kind restores the input type"""
    if isinstance(data, pd.Series):
        return data.to_frame(), 'series'
    return data, 'frame'


def _restore(df: pd.DataFrame, kind: str):
    return df.iloc[:, 0] if kind == 'series' else df


def _array2d(data):
    """(float64 F-order 2-D array, rebuild) for an ndarray / Series / DataFrame"""
    if isinstance(data, pd.DataFrame):
        return L.f64(data.to_numpy(dtype=float)), lambda a: pd.DataFrame(a, index=data.index, columns=data.columns, copy=False)
    if isinstance(data, pd.Series):
        return L.f64(data.to_numpy(dtype=float).reshape(-1, 1)), \
            lambda a: pd.Series(a[:, 0], index=data.index, name=data.name, copy=False)
    arr = np.asarray(data, dtype=float)
    if arr.ndim == 1:
        return L.f64(arr.reshape(-1, 1)), lambda a: a[:, 0].copy()
    if arr.ndim == 2:
        return L.f64(arr), lambda a: a
    raise ValueError('data must be one or two dimensional')


def _vector(x, n: int, what: str) -> np.ndarray:
    v = np.atleast_1d(np.asarray(x, dtype=float)).ravel()
    if v.size not in (1, n):
        raise ValueError(f'{what} must be a scalar or have one value per column ({n})')
    return L.f64(v)


def _lambdas(span, ewm_lambda, n: int) -> np.ndarray:
    """per-column decays: a span (scalar or array) takes precedence over ewm_lambda"""
    if span is not None:
        s = _vector(span, n, 'span')
        if np.any(~np.isfinite(s)) or np.any(s < 1.0):
            raise ValueError('span must be >= 1')
        return L.f64(1.0 - 2.0 / (s + 1.0))
    lam = _vector(ewm_lambda, n, 'ewm_lambda')
    if np.any(~np.isfinite(lam)) or np.any(lam < 0.0) or np.any(lam > 1.0):
        raise ValueError('ewm_lambda must be in [0, 1]')
    return lam


_EMPTY_D = np.zeros(1, dtype=np.float64)
_EMPTY_I = np.zeros(1, dtype=np.int32)


# ------------------------------------------------------------------ returns

def to_returns(prices: Union[pd.Series, pd.DataFrame],
               is_log_returns: bool = False,
               return_type='RELATIVE',
               freq: Optional[str] = None,
               include_start_date: bool = False,
               include_end_date: bool = False,
               ffill_nans: bool = True,
               drop_first: bool = False,
               is_first_zero: bool = False,
               **kwargs) -> Union[pd.Series, pd.DataFrame]:
    """qis.to_returns"""
    days = _day_index(prices.index)
    if days is None:
        return _fallback('qis.perfstats.returns', 'to_returns', 'the index is not a whole-day DatetimeIndex',
                         prices, is_log_returns=is_log_returns, return_type=return_type, freq=freq,
                         include_start_date=include_start_date, include_end_date=include_end_date,
                         ffill_nans=ffill_nans, drop_first=drop_first, is_first_zero=is_first_zero, **kwargs)
    df, kind = _as_frame(prices)
    rt = _code('LOG', 'ReturnTypes') if is_log_returns else _code(return_type, 'ReturnTypes')
    x = L.f64(df.to_numpy(dtype=float))
    d = L.i32(days)
    f = L.cstr(freq)
    dims, rdates, vals = L.call('qf_to_returns', x.shape[0], x.shape[1], L.ptr_i(d), L.ptr_d(x), rt,
                                int(ffill_nans), f, len(f), int(include_start_date),
                                int(include_end_date), int(drop_first), int(is_first_zero),
                                fetch_result=True)
    out = vals.reshape(dims[0], dims[1], order='F')
    if freq is None or len(str(freq).strip()) == 0:
        index = df.index[1:] if (drop_first and not is_first_zero and len(df.index) > 0) else df.index
    else:
        index = _to_index(rdates, df.index)
    return _restore(pd.DataFrame(out, index=index, columns=df.columns, copy=False), kind)


# ------------------------------------------------------------------ EWM

def compute_ewm(data: Union[pd.DataFrame, pd.Series, np.ndarray],
                span=None,
                ewm_lambda=0.94,
                init_value=None,
                init_type='X0',
                is_unit_vol_scaling: bool = False,
                nan_backfill='FFILL') -> Union[pd.DataFrame, pd.Series, np.ndarray]:
    """qis compute_ewm"""
    a, rebuild = _array2d(data)
    nt, n = a.shape
    lam = _lambdas(span, ewm_lambda, n)
    iv = _EMPTY_D if init_value is None else _vector(init_value, n, 'init_value')
    ninit = 0 if init_value is None else iv.size
    out = np.empty((nt, n), dtype=np.float64, order='F')
    L.call('qf_compute_ewm', nt, n, L.ptr_d(a), 0, 0.0, lam.size, L.ptr_d(lam), ninit, L.ptr_d(iv),
           _code(init_type, 'InitType'), int(is_unit_vol_scaling), _code(nan_backfill, 'NanBackfill'),
           L.ptr_d(out))
    return rebuild(out)


def compute_ewm_vol(data: Union[pd.DataFrame, pd.Series, np.ndarray],
                    span=None,
                    ewm_lambda=0.94,
                    mean_adj_type='NONE',
                    init_type='X0',
                    init_value=None,
                    apply_sqrt: bool = True,
                    annualize: bool = False,
                    annualization_factor: Optional[float] = None,
                    vol_floor_quantile: Optional[float] = None,
                    vol_floor_quantile_roll_period: int = 5 * 260,
                    warmup_period: Optional[int] = None,
                    nan_backfill='FFILL') -> Union[pd.DataFrame, pd.Series, np.ndarray]:
    """qis compute_ewm_vol"""
    a, rebuild = _array2d(data)
    nt, n = a.shape
    lam = _lambdas(span, ewm_lambda, n)
    iv = _EMPTY_D if init_value is None else _vector(init_value, n, 'init_value')
    ninit = 0 if init_value is None else iv.size
    days = None
    if annualize and annualization_factor is None and isinstance(data, (pd.Series, pd.DataFrame)):
        days = _day_index(data.index)
        if days is None:
            return _fallback('qis.models.linear.ewm', 'compute_ewm_vol',
                             'annualisation from a non whole-day index', data, span=span,
                             ewm_lambda=ewm_lambda, mean_adj_type=mean_adj_type, init_type=init_type,
                             init_value=init_value, apply_sqrt=apply_sqrt, annualize=annualize,
                             annualization_factor=annualization_factor,
                             vol_floor_quantile=vol_floor_quantile,
                             vol_floor_quantile_roll_period=vol_floor_quantile_roll_period,
                             warmup_period=warmup_period, nan_backfill=nan_backfill)
    d = _EMPTY_I if days is None else L.i32(days)
    out = np.empty((nt, n), dtype=np.float64, order='F')
    L.call('qf_compute_ewm_vol', nt, n, L.ptr_d(a), lam.size, L.ptr_d(lam),
           _code(mean_adj_type, 'MeanAdjType'), _code(init_type, 'InitType'), ninit, L.ptr_d(iv),
           int(apply_sqrt), int(annualize), int(annualization_factor is not None),
           float(annualization_factor or 0.0), int(vol_floor_quantile is not None),
           float(vol_floor_quantile or 0.0), int(vol_floor_quantile_roll_period),
           int(warmup_period is not None), int(warmup_period or 0), _code(nan_backfill, 'NanBackfill'),
           0 if days is None else nt, L.ptr_i(d), L.ptr_d(out))
    return rebuild(out)


def compute_ewm_covar_tensor(a: np.ndarray,
                             span=None,
                             ewm_lambda: float = 0.94,
                             covar0: np.ndarray = None,
                             is_corr: bool = False,
                             nan_backfill='DEFLATED_FFILL') -> np.ndarray:
    """qis compute_ewm_covar_tensor: the (t, n, n) EWM covariance at every date (the array is
    column-major, numpy order='F')"""
    if span is not None and np.ndim(span) > 0:
        return _fallback('qis.models.linear.ewm', 'compute_ewm_covar_tensor', 'per-column spans', a,
                         span=span, ewm_lambda=ewm_lambda, covar0=covar0, is_corr=is_corr,
                         nan_backfill=nan_backfill)
    x = L.f64(a)
    if x.ndim != 2:
        raise ValueError('a must be two dimensional')
    nt, n = x.shape
    lam = float(_lambdas(span, ewm_lambda, 1)[0])
    c0 = _EMPTY_D if covar0 is None else L.f64(covar0)
    if covar0 is not None and c0.shape != (n, n):
        raise ValueError(f'covar0 must be ({n}, {n})')
    out = np.empty((nt, n, n), dtype=np.float64, order='F')
    L.call('qf_compute_ewm_covar_tensor', nt, n, L.ptr_d(x), 0, 0.0, lam, int(covar0 is not None),
           L.ptr_d(c0), int(is_corr), _code(nan_backfill, 'NanBackfill'), L.ptr_d(out))
    return out


# ------------------------------------------------------------------ performance table

def compute_ra_perf_table(prices: Union[pd.DataFrame, pd.Series], perf_params=None) -> pd.DataFrame:
    """qis compute_ra_perf_table: one row per asset with the columns of the qis table"""
    days = _day_index(prices.index)
    reason = None
    if days is None:
        reason = 'the index is not a whole-day DatetimeIndex'
    elif perf_params is not None:
        conv = getattr(perf_params, 'sharpe_convention', None)
        if conv is not None and getattr(conv, 'name', conv) != 'PA':
            reason = f'sharpe_convention {conv}'
        rates = getattr(perf_params, 'rates_data', None)
        if rates is not None and not isinstance(rates, pd.Series):
            reason = 'rates_data that is not a Series'
        elif rates is not None and _day_index(rates.index) is None:
            reason = 'rates_data without a whole-day DatetimeIndex'
    if reason is not None:
        return _fallback('qis.perfstats.perf_stats', 'compute_ra_perf_table', reason, prices,
                         perf_params=perf_params)
    df, _ = _as_frame(prices)
    x = L.f64(df.to_numpy(dtype=float))
    nt, n = x.shape
    d = L.i32(days)
    nst = L.require().qf_n_perf_stats()
    values = np.empty((n, nst), dtype=np.float64, order='F')
    sd = np.empty(n, dtype=np.int32)
    ed = np.empty(n, dtype=np.int32)
    flen = 16
    if perf_params is None:
        fields = [b' ' * flen] * 6
        args = (1, *fields, flen, 2, 0, L.ptr_i(_EMPTY_I), L.ptr_d(_EMPTY_D))
        keep = None
    else:
        p = perf_params
        fields = [str(getattr(p, k) or '').ljust(flen)[:flen].encode('ascii') for k in
                  ('freq', 'freq_vol', 'freq_skewness', 'freq_drawdown', 'freq_reg', 'freq_excess_return')]
        rates = getattr(p, 'rates_data', None)
        if rates is not None:
            rs = rates.sort_index(kind='stable')
            rd, rv = L.i32(_day_index(rs.index)), L.f64(rs.to_numpy(dtype=float))
        else:
            rd, rv = _EMPTY_I, _EMPTY_D
        keep = (rd, rv)
        args = (0, *fields, flen, _code(p.return_type, 'ReturnTypes'), 0 if rates is None else rd.size,
                L.ptr_i(rd), L.ptr_d(rv))
    L.call('qf_compute_ra_perf_table', nt, n, L.ptr_i(d), L.ptr_d(x), *args, L.ptr_d(values),
           L.ptr_i(sd), L.ptr_i(ed))
    del keep
    table = pd.DataFrame(values[:, :32], index=df.columns, columns=_PERF_STATS[:32])
    table['Num Obs'] = table['Num Obs'].astype(np.int64)
    like = df.index
    start = pd.Series(_to_index(sd, like), index=df.columns).where(sd != 0)
    end = pd.Series(_to_index(ed, like), index=df.columns).where(ed != 0)
    table.insert(7, 'Start date', start)
    table.insert(8, 'End date', end)
    return table[_RA_TABLE_COLUMNS]


# ------------------------------------------------------------------ backtester

class FastPortfolioData:
    """the fields of qis PortfolioData, returned when qis is not importable"""

    def __init__(self, **fields):
        self.__dict__.update(fields)

    def get_portfolio_nav(self) -> pd.Series:
        return self.nav


def _align_weights(weights, columns: pd.Index) -> np.ndarray:
    """qis align_weights_to_columns: by name for a dict / Series (nan where not named), else
    positional"""
    if isinstance(weights, dict):
        weights = pd.Series(weights, dtype=float)
    if isinstance(weights, pd.Series):
        extra = [k for k in weights.index if k not in columns]
        if extra:
            raise ValueError(f'weights name instruments outside the price columns: {extra}')
        return weights.reindex(columns).to_numpy(dtype=float)
    w = np.asarray(weights, dtype=float)
    if w.ndim != 1 or w.size != len(columns):
        raise ValueError(f'positional weights must be one dimensional with {len(columns)} values')
    return w


def _backtest_warnings(prices: pd.DataFrame, w: np.ndarray, is_reb: np.ndarray, units: np.ndarray):
    """the UserWarnings of qis backtest_model_portfolio: weighted legs without a price on their
    traded date, and holdings valued on stale quotes"""
    missing = prices.isna().to_numpy()
    traded = np.flatnonzero(is_reb)
    is_weighted = ~np.isclose(np.nan_to_num(w), 0.0)
    unfunded = missing[traded, :] & is_weighted[None, :]
    if np.any(unfunded):
        names = prices.columns[np.any(unfunded, axis=0)].to_list()
        first = prices.index[traded[np.any(unfunded, axis=1)][0]]
        warnings.warn(f"weighted instruments {names} have no price on their traded date, first "
                      f"at {first:%d%b%Y}: these legs are not traded. Existing units "
                      f"are retained; an allocation to an unheld asset stays in the cash balance",
                      UserWarning, stacklevel=3)
    stale = missing & (units != 0.0)
    if np.any(stale):
        names = prices.columns[np.any(stale, axis=0)].to_list()
        first = prices.index[np.any(stale, axis=1)][0]
        warnings.warn(f"held instruments {names} have missing quotes, first at "
                      f"{first:%d%b%Y}: using the last observed price for valuation only; "
                      f"units are retained without trading. Supply explicit settlement prices "
                      f"and exit targets for terminal events",
                      UserWarning, stacklevel=3)


def backtest_model_portfolio(prices: pd.DataFrame,
                             weights,
                             rebalancing_freq: Optional[str] = 'QE',
                             initial_nav: float = 100,
                             funding_rate: pd.Series = None,
                             management_fee: float = None,
                             instruments_carry: pd.DataFrame = None,
                             rebalancing_costs=None,
                             weight_implementation_lag: Optional[int] = None,
                             constant_trade_level: float = None,
                             is_rebalanced_at_first_date: bool = False,
                             ticker: str = 'Portfolio'):
    """qis backtest_model_portfolio for fixed weights (dict / list / ndarray / Series) on a
    calendar rebalancing frequency; returns a qis PortfolioData (FastPortfolioData without qis)"""
    days = _day_index(prices.index)
    reason = None
    if isinstance(weights, pd.DataFrame):
        reason = 'dated weights'
    elif funding_rate is not None or instruments_carry is not None:
        reason = 'funding_rate / instruments_carry'
    elif isinstance(rebalancing_costs, pd.DataFrame):
        reason = 'dated rebalancing_costs'
    elif rebalancing_freq is None:
        reason = 'rebalancing_freq None'
    elif days is None:
        reason = 'the index is not a whole-day DatetimeIndex'
    elif prices.index.has_duplicates or not prices.index.is_monotonic_increasing:
        reason = 'an unsorted or duplicated index'
    if reason is not None:
        return _fallback('qis.portfolio.backtester', 'backtest_model_portfolio', reason, prices=prices,
                         weights=weights, rebalancing_freq=rebalancing_freq, initial_nav=initial_nav,
                         funding_rate=funding_rate, management_fee=management_fee,
                         instruments_carry=instruments_carry, rebalancing_costs=rebalancing_costs,
                         weight_implementation_lag=weight_implementation_lag,
                         constant_trade_level=constant_trade_level,
                         is_rebalanced_at_first_date=is_rebalanced_at_first_date, ticker=ticker)
    w = L.f64(_align_weights(weights, prices.columns))
    x = L.f64(prices.to_numpy(dtype=float))
    nt, n = x.shape
    d = L.i32(days)
    if rebalancing_costs is None:
        cost_kind, costs = 0, _EMPTY_D
    elif isinstance(rebalancing_costs, pd.Series):
        if isinstance(rebalancing_costs.index, pd.DatetimeIndex):
            raise ValueError('a date-indexed rebalancing_costs Series is ambiguous: '
                             'pass a DataFrame of dates x tickers')
        cost_kind, costs = 2, L.f64(rebalancing_costs[prices.columns].to_numpy(dtype=float))
    else:
        cost_kind, costs = 1, L.f64([float(rebalancing_costs)])
    nav = np.empty(nt, dtype=np.float64)
    units, eff, rc, pnl = (np.empty((nt, n), dtype=np.float64, order='F') for _ in range(4))
    isreb = np.empty(nt, dtype=np.int32)
    f = L.cstr(rebalancing_freq)
    L.call('qf_backtest_model_portfolio', nt, n, L.ptr_i(d), L.ptr_d(x), L.ptr_d(w), f, len(f),
           float(initial_nav), int(management_fee is not None), float(management_fee or 0.0),
           cost_kind, L.ptr_d(costs), int(bool(constant_trade_level)), float(constant_trade_level or 0.0),
           int(is_rebalanced_at_first_date), L.ptr_d(nav), L.ptr_d(units), L.ptr_d(eff), L.ptr_d(rc),
           L.ptr_d(pnl), L.ptr_i(isreb))
    idx, cols = prices.index, prices.columns
    _backtest_warnings(prices, w, isreb.astype(bool), units)
    portfolio_nav = pd.Series(nav, index=idx, copy=False)
    if ticker is not None:
        portfolio_nav = portfolio_nav.rename(ticker)
    fields = dict(nav=portfolio_nav,
                  units=pd.DataFrame(units, index=idx, columns=cols, copy=False),
                  weights=pd.DataFrame(eff, index=idx, columns=cols, copy=False),
                  input_weights=np.asarray(w),
                  is_rebalancing=pd.Series(isreb.astype(bool), index=idx),
                  prices=prices,
                  instrument_pnl=pd.DataFrame(pnl, index=idx, columns=cols, copy=False),
                  realized_costs=pd.DataFrame(rc, index=idx, columns=cols, copy=False),
                  ticker=ticker)
    pdm = _qis('qis.portfolio.portfolio_data')
    if pdm is not None:
        return pdm.PortfolioData(**fields)
    return FastPortfolioData(**fields)


# ------------------------------------------------------------------ rolling covariance

def estimate_rolling_ewma_covar(prices: pd.DataFrame,
                                time_period=None,
                                returns_freq: str = 'W-WED',
                                rebalancing_freq: str = 'QE',
                                span: int = 52,
                                is_apply_vol_normalised_returns: bool = False,
                                demean: bool = True,
                                apply_an_factor: bool = True,
                                warmup_period: Optional[int] = None) -> Dict[pd.Timestamp, pd.DataFrame]:
    """qis estimate_rolling_ewma_covar: annualised EWM covariance matrix per rebalancing date"""
    days = _day_index(prices.index)
    if days is None:
        return _fallback('qis.models.linear.corr_cov_matrix', 'estimate_rolling_ewma_covar',
                         'the index is not a whole-day DatetimeIndex', prices, time_period=time_period,
                         returns_freq=returns_freq, rebalancing_freq=rebalancing_freq, span=span,
                         is_apply_vol_normalised_returns=is_apply_vol_normalised_returns, demean=demean,
                         apply_an_factor=apply_an_factor, warmup_period=warmup_period)
    start = getattr(time_period, 'start', None) if time_period is not None else None
    end = getattr(time_period, 'end', None) if time_period is not None else None

    def day(ts):
        return int((pd.Timestamp(ts).tz_localize(None) if pd.Timestamp(ts).tz is not None
                    else pd.Timestamp(ts)).normalize().value // 86_400_000_000_000)

    x = L.f64(prices.to_numpy(dtype=float))
    nt, n = x.shape
    d = L.i32(days)
    rf, bf = L.cstr(returns_freq), L.cstr(rebalancing_freq)
    dims, cdates, vals = L.call('qf_estimate_rolling_ewma_covar', nt, n, L.ptr_i(d), L.ptr_d(x), rf,
                                len(rf), bf, len(bf), float(span), int(is_apply_vol_normalised_returns),
                                int(demean), int(apply_an_factor), int(warmup_period is not None),
                                int(warmup_period or 0), int(start is not None),
                                day(start) if start is not None else 0, int(end is not None),
                                day(end) if end is not None else 0, fetch_result=True)
    covars = vals.reshape(dims, order='F')  # (n, n, nk): each date's matrix is contiguous
    keys = _to_index(cdates, prices.index)
    cols = prices.columns
    return {key: pd.DataFrame(covars[:, :, k], index=cols, columns=cols, copy=False)
            for k, key in enumerate(keys)}


# ------------------------------------------------------------------ bootstrap

def bootstrap_price_data(prices: Union[pd.Series, pd.DataFrame],
                         bootstrap_type='STATIONARY',
                         bootstrap_output='DF_TO_LIST_ARRAYS',
                         num_samples: int = 10,
                         index_length: int = 1000,
                         block_size: int = 20,
                         min_block_size: int = 1,
                         is_log_returns: bool = False,
                         seed: int = 1,
                         bootstrapped_indices: np.ndarray = None,
                         init_to_end: bool = True) -> List[np.ndarray]:
    """qis bootstrap_price_data (DF_TO_LIST_ARRAYS): a list of (index_length, n) price paths.
    Without bootstrapped_indices the indices come from qis generate_bootstrapped_indices, so the
    draws are those of qis for the same seed"""
    if getattr(bootstrap_output, 'name', bootstrap_output) != 'DF_TO_LIST_ARRAYS':
        return _fallback('qis.models.bootstrap.bootstrap_numba', 'bootstrap_price_data',
                         f'bootstrap_output {bootstrap_output}', prices, bootstrap_type=bootstrap_type,
                         bootstrap_output=bootstrap_output, num_samples=num_samples,
                         index_length=index_length, block_size=block_size, min_block_size=min_block_size,
                         is_log_returns=is_log_returns, seed=seed,
                         bootstrapped_indices=bootstrapped_indices, init_to_end=init_to_end)
    df, _ = _as_frame(prices)
    x = L.f64(df.to_numpy(dtype=float))
    nt, n = x.shape
    if bootstrapped_indices is None:
        bn = _qis('qis.models.bootstrap.bootstrap_numba')
        if bn is None:
            raise NotImplementedError('qis_fast.bootstrap_price_data: pass bootstrapped_indices '
                                      '(qis is not importable to draw them)')
        bt = getattr(bn.BootstrapType, getattr(bootstrap_type, 'name', str(bootstrap_type)).upper())
        bootstrapped_indices = bn.generate_bootstrapped_indices(
            num_data_index=nt - 1, bootstrap_type=bt, num_samples=num_samples,
            index_length=index_length, block_size=block_size, min_block_size=min_block_size, seed=seed)
    idx = np.asarray(bootstrapped_indices)
    if idx.ndim == 1:
        idx = idx.reshape(-1, 1)
    if idx.size and (idx.min() < 0 or idx.max() >= nt - 1):
        raise ValueError(f'bootstrapped_indices must lie in [0, {nt - 1})')
    ind = L.i32(idx + 1)
    il, ns = ind.shape
    out = np.empty((il, n, ns), dtype=np.float64, order='F')
    L.call('qf_bootstrap_price_data', nt, n, L.ptr_d(x), il, ns, L.ptr_i(ind), int(is_log_returns),
           int(init_to_end), L.ptr_d(out))
    return [out[:, :, s] for s in range(ns)]
