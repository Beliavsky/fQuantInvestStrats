"""Reference values from qis for the Fortran unsmoothing tests (test/test_unsmoothing.f90).

Translates the checks of qis/models/unsmoothing/{ar_lag, factor_lag, joint_lag, price_panel}.py.
Inputs are derived from data/prices.csv: monthly log returns, smoothed with the appraisal filter
r_s[t] = 0.5 r[t] + 0.3 r[t-1] + 0.2 r[t-2] (SPY is left raw and serves as the liquid factor),
with an interior gap in TLT. They are written to data/ref/unsmooth_returns.csv; reference outputs
go to data/ref/unsmooth_ref.txt as lines 'key n v1 ... vn' (2-D panels flattened in Fortran
column order)."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
from qis.models.linear.ewm import MeanAdjType
from qis.models.unsmoothing.ar_lag import (adjust_returns_with_ar, unsmooth_returns_glm,
                                           compute_ar_unsmoothed_prices, InsufficientData,
                                           min_obs_for_ar_unsmoothing)
from qis.models.unsmoothing.factor_lag import adjust_returns_with_factor_lag
from qis.models.unsmoothing.joint_lag import adjust_returns_with_joint_unsmoothing
from qis.models.unsmoothing.price_panel import compute_unsmoothed_price_panel, UnsmoothingMethod
from qis.perfstats.returns import to_returns

root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
out = os.path.join(root, 'data', 'ref')
os.makedirs(out, exist_ok=True)

prices = pd.read_csv(os.path.join(root, 'data', 'prices.csv'), index_col=0, parse_dates=True)
rm = to_returns(prices, freq='ME', is_log_returns=True, drop_first=False)
rs = rm.copy()
for c in rm.columns[1:]:
    rs[c] = 0.5 * rm[c] + 0.3 * rm[c].shift(1) + 0.2 * rm[c].shift(2)
rs.iloc[50:53, 1] = np.nan                         # interior gap in TLT
rs.index.name = 'date'
rs.to_csv(os.path.join(out, 'unsmooth_returns.csv'), float_format='%.17g', date_format='%Y-%m-%d')

lines = []


def put(key, values):
    v = np.atleast_1d(np.asarray(values, dtype=float)).ravel(order='F')
    lines.append(f'{key} {len(v)} ' + ' '.join('%.17g' % x for x in v))


# ---------------------------------------------------------------- AR(q) engine
ar_cases = {
    'ar1_def': dict(ar_order=1),
    'ar1_b': dict(ar_order=1, span=24, warmup_period=None, mean_adj_type=MeanAdjType.EWMA,
                  apply_ewma_mean_smoother=True, min_value_for_beta=None, max_value_for_beta=0.9),
    'ar1_nn': dict(ar_order=1, span=30, warmup_period=3, non_negative=True),
    'ar2_a': dict(ar_order=2, span=36, warmup_period=6),
    'ar2_nn': dict(ar_order=2, span=36, warmup_period=6, non_negative=True, non_negative_tol=0.05),
    'ar3_a': dict(ar_order=3, span=48, warmup_period=None, min_value_for_beta=-0.5),
    'ar3_nn': dict(ar_order=3, span=48, warmup_period=None, non_negative=True,
                   mean_adj_type=MeanAdjType.INSAMPLE, apply_ewma_mean_smoother=True),
    'ar2_ins': dict(ar_order=2, span=24, warmup_period=2, mean_adj_type=MeanAdjType.INSAMPLE,
                    max_value_for_beta=None, min_value_for_beta=None, check_denominator=False),
}
for key, kw in ar_cases.items():
    u, b, r2 = adjust_returns_with_ar(rs, return_diagnostics=True, **kw)
    put(key + '_u', u)
    put(key + '_b', b)
    put(key + '_r2', r2)
# passthrough on a short frame and on an all-NaN column
short = rs.iloc[:5].copy()
u, b, r2 = adjust_returns_with_ar(short, return_diagnostics=True,
                                  insufficient_data=InsufficientData.PASSTHROUGH)
put('ar_pass_u', u); put('ar_pass_b', b); put('ar_pass_r2', r2)
for q, w, nn in ((1, 4, False), (1, None, False), (3, None, False), (3, None, True), (2, 5, False)):
    put(f'minobs_{q}_{w}_{int(nn)}', [min_obs_for_ar_unsmoothing(q, w, nn)])

# ---------------------------------------------------------------- GLM
for q in (2, 3):
    u, d = unsmooth_returns_glm(rs, ar_order=q, return_diagnostics=True)
    put(f'glm{q}_u', u)
    put(f'glm{q}_theta', np.column_stack([d[c].theta for c in rs.columns]))
    put(f'glm{q}_diag', [[d[c].theta_sum, d[c].vol_inflation_factor, float(d[c].is_severe)]
                         for c in rs.columns])
u = unsmooth_returns_glm(rs, theta=np.array([0.3, 0.2]))
put('glm_fixed_u', u)

# ---------------------------------------------------------------- AR on prices
navs, us, b, r2 = compute_ar_unsmoothed_prices(prices, ar_order=1, freq='QE', span=12,
                                               warmup_period=2)
put('arp_q_dates', (navs.index - pd.Timestamp('1970-01-01')).days)
put('arp_q_nav', navs); put('arp_q_u', us); put('arp_q_b', b); put('arp_q_r2', r2)
freq = pd.Series({'SPY': 'ME', 'TLT': 'QE', 'GLD': 'ME', 'HYG': 'QE', 'EEM': 'ME'})
navs, us, b, r2 = compute_ar_unsmoothed_prices(prices, ar_order=2, freq=freq, span=20,
                                               warmup_period=3, is_log_returns=False)
put('arp_m_dates', (navs.index - pd.Timestamp('1970-01-01')).days)
put('arp_m_nav', navs); put('arp_m_u', us); put('arp_m_b', b); put('arp_m_r2', r2)

# ---------------------------------------------------------------- factor lag
f = rs['SPY']
y = rs.iloc[:, 1:]
fl_cases = {
    'fl_def': dict(),
    'fl_b': dict(factor_lag_order=2, mean_adj_type=MeanAdjType.NONE, warmup_period=None,
                 max_value_for_beta=0.5, min_value_for_beta=-0.2,
                 sign_tie_to_contemporaneous=False, apply_ewma_mean_smoother=False, span=30),
    'fl_c': dict(factor_lag_order=2, span=30, warmup_period=8, max_value_for_beta=0.1,
                 sign_tie_tol=0.0),
}
for key, kw in fl_cases.items():
    c, bd, r2 = adjust_returns_with_factor_lag(y, f, return_diagnostics=True, **kw)
    put(key + '_u', c); put(key + '_b', bd); put(key + '_r2', r2)

# ---------------------------------------------------------------- joint
jl_cases = {
    'jl_def': dict(),
    'jl_b': dict(span=24, mean_adj_type=MeanAdjType.EWMA, apply_ewma_mean_smoother=True,
                 warmup_period=None, min_ar_coeff=None, max_factor_beta=None),
    'jl_c': dict(span=30, max_ar_coeff=0.3, min_factor_beta=0.1, max_factor_beta=0.2,
                 warmup_period=2),
    'jl_d': dict(span=30, max_ar_coeff=0.2, min_ar_coeff=0.1, min_factor_beta=-0.05,
                 max_factor_beta=0.05, mean_adj_type=MeanAdjType.EWMA),
}
for key, kw in jl_cases.items():
    c, phi, beta = adjust_returns_with_joint_unsmoothing(y, f, return_diagnostics=True, **kw)
    put(key + '_u', c); put(key + '_phi', phi); put(key + '_beta', beta)

# ---------------------------------------------------------------- price panel


def put_diag(key, d):
    put(key + '_n', [len(d)])
    if len(d) == 0:
        return
    cols = list(prices.columns)
    put(key + '_date', (pd.DatetimeIndex(d['date']) - pd.Timestamp('1970-01-01')).days)
    put(key + '_ticker', [cols.index(t) + 1 for t in d['ticker']])
    put(key + '_fitted_ar', d['fitted_ar']); put(key + '_fitted_beta', d['fitted_lagged_beta'])
    put(key + '_applied_ar', d['applied_ar']); put(key + '_applied_beta', d['applied_lagged_beta'])
    put(key + '_has', d['has_adjusted_return'].astype(float))


nav, d = compute_unsmoothed_price_panel(prices, frequency='ME', method=UnsmoothingMethod.AR,
                                        span={'ME': 24}, warmup_period={'ME': 4},
                                        is_log_returns=True, return_diagnostics=True)
put('pp_ar_nav', nav); put_diag('pp_ar', d)
fq = pd.Series({'SPY': 'ME', 'TLT': 'ME', 'GLD': 'QE', 'HYG': 'ME', 'EEM': 'QE'})
nav, d = compute_unsmoothed_price_panel(prices, frequency=fq, method=UnsmoothingMethod.JOINT,
                                        span={'ME': 24, 'QE': 12}, warmup_period={},
                                        is_log_returns=False, factor_prices=prices['SPY'],
                                        mean_adj_type=MeanAdjType.EWMA,
                                        return_diagnostics=True)
put('pp_jl_nav', nav); put_diag('pp_jl', d)
nav = compute_unsmoothed_price_panel(prices, frequency='QE', method=UnsmoothingMethod.AR,
                                     span={'QE': 12}, warmup_period={'QE': 2}, ar_order=2,
                                     ar_non_negative=True, is_log_returns=False)
put('pp_ar2_nav', nav)

with open(os.path.join(out, 'unsmooth_ref.txt'), 'w') as fh:
    fh.write('\n'.join(lines) + '\n')
print(f'wrote {len(lines)} reference lines')
