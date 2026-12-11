"""Reference for compute_sharpe_difference_table (MultiPortfolioData replaced by a stub)."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
from qis.portfolio.reports.sharpe_difference import compute_sharpe_difference_table
here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data'); out = os.path.join(data, 'ref')
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True).iloc[:, :4]
class Stub:
    def __init__(self, navs): self.navs = navs; self.portfolio_datas = list(navs.columns)
    def get_navs(self): return self.navs
with open(os.path.join(out, 'sharpe_difference.txt'), 'w') as f:
    for base, fq, lags in [(0, 'ME', 3), (2, 'W-FRI', None), (1, 'QE', 1)]:
        t = compute_sharpe_difference_table(Stub(prices), base_portfolio_id=base, freq=fq, n_lags=lags)
        f.write(f'{base} {fq} {-1 if lags is None else lags} {len(t)}\n')
        for _, row in t.iterrows():
            f.write(' '.join(f'{float(x):.17g}' for x in row.values) + '\n')
print('done')
