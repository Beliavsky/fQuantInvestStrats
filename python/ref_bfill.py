"""Reference outputs for qis.perfstats.timeseries_bfill."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
from qis.perfstats.timeseries_bfill import interpolate_infrequent_returns, bfill_timeseries, append_time_series
import qis.perfstats.returns as ret
here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data'); out = os.path.join(data, 'ref')
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
def save(df, name):
    if isinstance(df, pd.Series): df = df.to_frame()
    df.index.name = 'date'
    df.to_csv(os.path.join(out, name), float_format='%.17g', date_format='%Y-%m-%d')
q = ret.to_returns(prices[['TLT', 'GLD']], freq='QE').dropna()
pivot = ret.to_returns(prices['SPY'])
save(q, 'bf_quarterly_in.csv')
save(interpolate_infrequent_returns(q, pivot, span=8, is_to_log_returns=False, vol_adjustment=1.2), 'bf_interp.csv')
save(interpolate_infrequent_returns(q, pivot, span=12, is_to_log_returns=True), 'bf_interp_log.csv')
newer = prices[['SPY', 'TLT', 'GLD']].loc['2019-01-01':].copy()
newer.loc[:'2019-06-30', 'TLT'] = np.nan
older = (prices[['SPY', 'TLT', 'GLD']].loc[:'2020-06-30'] * 0.97).copy()
older = older.iloc[::2]   # different calendar
save(newer, 'bf_newer.csv'); save(older, 'bf_older.csv')
save(bfill_timeseries(newer, older, freq='B', is_prices=True), 'bf_prices.csv')
save(bfill_timeseries(newer, older, freq='W-FRI', is_prices=True, fill_method='ffill'), 'bf_prices_w.csv')
rn = ret.to_returns(newer); ro = ret.to_returns(older)
save(rn, 'bf_rnewer.csv'); save(ro, 'bf_rolder.csv')
save(bfill_timeseries(rn, ro, freq='B', is_prices=False, fill_method='to_zero'), 'bf_returns.csv')
a, d = append_time_series(newer, older, numerical_check_columns=['SPY', 'GLD'])
save(a, 'bf_append.csv')
with open(os.path.join(out, 'bf_append_diff.txt'), 'w') as f:
    f.write(' '.join(f'{x:.17g}' for x in d.values) + '\n')
print('done')
