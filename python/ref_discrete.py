"""Reference outputs for qis.discrete_portfolio replay with a deterministic rebalancing strategy."""
import os, sys, warnings, math
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
from qis.discrete_portfolio.backtester import replay_discrete_portfolio
from qis.discrete_portfolio.execution import FullFillExecution
from qis.discrete_portfolio.types import Order
here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data'); out = os.path.join(data, 'ref')
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True).iloc[250:650]
W = np.array([0.3, 0.2, 0.2, 0.2, 0.1])
class Strat:
    def __init__(self): self.i = 0
    def on_bar(self, timestamp, prices, state):
        orders = []
        if self.i % 10 == 0:
            for j, t in enumerate(prices.index):
                p = prices[t]
                if np.isfinite(p) and p > 0:
                    target = math.floor(state.nav * W[j] / p)
                    q = target - state.units[t]
                    if q != 0:
                        orders.append(Order(order_id=f'{self.i}-{j+1}', decision_time=timestamp, ticker=t, quantity=q))
        self.i += 1
        return orders
res = replay_discrete_portfolio(prices, Strat(), initial_cash=1e6, execution_model=FullFillExecution(0.001, 0.0005))
with open(os.path.join(out, 'discrete.txt'), 'w') as f:
    f.write(f'{len(res.states)} {len(res.trade_ledger)} {len(res.order_ledger)}\n')
    for s in res.states:
        f.write(f'{s.cash:.17g} {s.nav:.17g} ' + ' '.join(f'{u:.17g}' for u in s.units.values) + '\n')
    for _, t in res.trade_ledger.iterrows():
        f.write(f"{t['order_id']} {t['fill_time'].strftime('%Y-%m-%d')} {t['executed_price']:.17g} {t['notional']:.17g} {t['transaction_cost']:.17g} {t['slippage']:.17g}\n")
    st = {'pending': 1, 'filled': 2, 'unfilled_missing_price': 3, 'unfilled_end_of_data': 4}
    for _, o in res.order_ledger.iterrows():
        f.write(f"{o['order_id']} {st[o['status'].value if hasattr(o['status'], 'value') else o['status']]}\n")
print(len(res.trade_ledger), len(res.order_ledger))
