"""Reference values from qis.portfolio.risk.one_year_tail_risk for test_factor_risk.f90.
numpy's random streams are exported (Monte Carlo draws and bootstrap block starts) so that the
Fortran code can consume the same draws. Outputs go to data/ref/risk_oytr_<name>.txt."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis
import qis.portfolio.risk.one_year_tail_risk as oy
from qis.portfolio.risk.gaussian_var import GaussianVarSpec, GaussianMonteCarlo
from qis.models.bootstrap.bootstrap_numba import bootstrap_indices_fixed_block

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'ref')


def w(name, a):
    a = np.asarray(a, dtype=float)
    a = a.reshape(-1, 1) if a.ndim <= 1 else a
    with open(os.path.join(out, f'risk_oytr_{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else '%.16g' % v for v in row) + '\n')


def days(ts):
    return float((pd.Timestamp(ts) - pd.Timestamp('1970-01-01')).days) if not pd.isna(ts) else 0.0


prices = pd.read_csv(os.path.join(here, '..', 'data', 'prices.csv'), index_col=0, parse_dates=True)
prices.index = pd.DatetimeIndex(prices.index, freq='B')
cols = prices.columns
covs = qis.estimate_rolling_ewma_covar(prices)
monthly = qis.to_returns(prices, freq='ME', drop_first=True)
w('monthly', monthly.to_numpy())
w('monthly_dates', [days(d) for d in monthly.index])
pw = pd.Series([0.4, 0.2, 0.1, 0.1, 0.2], index=cols)
bw = pd.Series([0.6, 0.4, 0.0, 0.0, 0.0], index=cols)
cases = [('a', '2024-06-30', True, True, 3, 1000, 7),
         ('b', '2016-12-31', False, True, 4, 1000, 3),
         ('c', '2022-03-31', True, False, 6, 2000, 11)]
for tag, as_of, use_cov, use_ret, bm, sims, seed in cases:
    as_of = pd.Timestamp(as_of)
    cdates = [d for d in covs if d <= as_of]
    cdate = cdates[-1]
    cov = covs[cdate] if use_cov else None
    rets = monthly if use_ret else None
    tab = oy.compute_one_year_tail_risk(cov, pw, bw, as_of, 'usd', rets, covariance_date=cdate if use_cov else None,
                                        block_months=bm, simulations=sims, seed=seed)
    w(f'{tag}_table', tab[['strategy_var', 'strategy_es', 'benchmark_var', 'benchmark_es']].to_numpy())
    meta = [tab['matched_months'].iloc[2], days(tab['sample_start'].iloc[2]), days(tab['sample_end'].iloc[2]),
            days(cdate) if use_cov else 0.0]
    meta += [np.nan if pd.isna(v) else float(v) for v in tab['paths']]
    w(f'{tag}_meta', meta)
    if use_cov:
        draws = GaussianMonteCarlo(GaussianVarSpec(simulations=sims, random_seed=seed)).draws[:sims // 2]
        w(f'{tag}_draws', draws)
    if use_ret:
        weights = pd.concat([pw, bw], axis=1).fillna(0.0)
        weights.columns = ['strategy', 'benchmark']
        mm, reason = oy._matched_returns(monthly, weights, as_of)
        if reason is None:
            idx = bootstrap_indices_fixed_block(len(mm), num_samples=sims, num_bootstrap_index=12,
                                                block_size=bm, seed=seed)
            w(f'{tag}_starts', idx[::bm, :].T.reshape(-1) + 1)
    print(tag, tab['coverage'].to_list())
print('ok')
