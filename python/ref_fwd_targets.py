"""Reference outputs for qis.perfstats.forward_return_targets."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
from qis.perfstats.forward_return_targets import compute_forward_return_targets, ForwardReturnAdjustment
import qis.perfstats.returns as ret
here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data'); out = os.path.join(data, 'ref')
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
inc = ret.to_returns(prices[['TLT', 'GLD', 'EEM']], freq='ME', is_log_returns=True).loc['2015-06-30':'2019-12-31']
inc.iloc[10, 1] = np.nan
fac = ret.to_returns(prices[['SPY', 'HYG']], freq='ME', is_log_returns=True).loc['2015-06-30':'2019-12-31']
dd = pd.date_range('2016-01-31', '2018-12-31', freq='ME')
snaps = {}
rng = np.random.default_rng(3)
for d in pd.date_range('2016-03-31', '2018-12-31', freq='QE'):
    m = pd.DataFrame(rng.normal(0.5, 0.3, (3, 2)), index=inc.columns, columns=['SPY', 'HYG'])
    if d.year == 2017 and d.month == 6:
        m.iloc[2, 0] = np.nan
    snaps[d] = m
t = compute_forward_return_targets(dd, {'ME': inc}, horizons=(1, 3, 4),
                                   adjustments={'res': ForwardReturnAdjustment({'ME': fac}, snaps)})
inc.index.name = 'date'; fac.index.name = 'date'
inc.to_csv(os.path.join(out, 'fwd_inc.csv'), float_format='%.17g', date_format='%Y-%m-%d')
fac.to_csv(os.path.join(out, 'fwd_fac.csv'), float_format='%.17g', date_format='%Y-%m-%d')
with open(os.path.join(out, 'fwd_snaps.txt'), 'w') as f:
    f.write(f'{len(snaps)}\n')
    for d, m in snaps.items():
        f.write(d.strftime('%Y-%m-%d') + ' ' + ' '.join(f'{x:.17g}' for x in m.to_numpy().ravel(order='F')) + '\n')
st = {'native_endpoints': 1, 'missing_return': 2, 'missing_snapshot': 3, 'missing_factor_return': 4, 'missing_loading': 5, 'ok': 6}
with open(os.path.join(out, 'fwd_targets.txt'), 'w') as f:
    f.write(f'{len(t)}\n')
    for _, r in t.iterrows():
        sd = r['res_snapshot_date'].strftime('%Y-%m-%d') if pd.notna(r['res_snapshot_date']) else 'NaT'
        f.write(f"{r['horizon']} {r['formation_date'].strftime('%Y-%m-%d')} {r['realisation_date'].strftime('%Y-%m-%d')} "
                f"{list(inc.columns).index(r['asset'])+1} {r['raw']:.17g} {st[r['raw_status']]} {r['res']:.17g} "
                f"{r['res_explained']:.17g} {sd} {st[r['res_status']]}\n")
print(len(t))
