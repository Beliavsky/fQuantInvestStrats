"""Reference outputs for qis.plots.derived.returns_heatmap compute functions."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
from qis.plots.derived.returns_heatmap import compute_periodic_returns, compute_periodic_returns_table
here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data'); out = os.path.join(data, 'ref')
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
with open(os.path.join(out, 'periodic.txt'), 'w') as f:
    for fq in ['ME', 'QE', 'YE']:
        d = compute_periodic_returns(prices.loc['2016-03-15':'2019-08-20'], freq=fq)
        f.write(f'{fq} {len(d) - 1}\n')
        for idx, row in d.iterrows():
            f.write(' '.join(f'{x:.17g}' for x in row.values) + '\n')
    for cp in ['ME', 'QE']:
        for col in ['SPY', 'EEM']:
            t = compute_periodic_returns_table(prices[col].dropna(), column_period=cp)
            f.write(f'{cp} {col} {t.shape[0]} {t.shape[1]}\n')
            for idx, row in t.iterrows():
                f.write(idx + ' ' + ' '.join(f'{x:.17g}' for x in row.values) + '\n')
print('done')
