"""Reference outputs for qis.perfstats.turnover and drawdown_events."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
from qis.perfstats.turnover import compute_turnover, TurnoverComputationType as T
from qis.perfstats.drawdown_events import compute_benchmark_drawdown_events
from qis.utils.dates import TimePeriod
here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data'); out = os.path.join(data, 'ref')
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True).iloc[:300, :4].ffill()
rng = np.random.default_rng(1)
w = pd.DataFrame(rng.uniform(0, 0.5, prices.shape), index=prices.index, columns=prices.columns)
vols = pd.DataFrame(rng.uniform(0.05, 0.3, prices.shape), index=prices.index, columns=prices.columns)
units = pd.DataFrame(np.round(rng.uniform(0, 100, prices.shape)), index=prices.index, columns=prices.columns)
nav = (units * prices).sum(axis=1) * 1.2
for name, t in [('tw', compute_turnover(T.TARGET_WEIGHTS, input_weights=w)),
                ('vn', compute_turnover(T.VOLATILITY_NORMALIZED_WEIGHTS, input_weights=w, vols=vols)),
                ('nav', compute_turnover(T.EXECUTED_NOTIONAL_NAV, units=units, unit_notional=prices, nav=nav)),
                ('gross', compute_turnover(T.EXECUTED_NOTIONAL_GROSS, units=units, unit_notional=prices))]:
    t.to_csv(os.path.join(out, f'turnover_{name}.csv'), float_format='%.17g', date_format='%Y-%m-%d')
for d, df in [('w', w), ('vols', vols), ('units', units)]:
    df.to_csv(os.path.join(out, f'turnover_in_{d}.csv'), float_format='%.17g', date_format='%Y-%m-%d')
nav.to_frame('nav').to_csv(os.path.join(out, 'turnover_in_nav.csv'), float_format='%.17g', date_format='%Y-%m-%d')
allp = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
ev = compute_benchmark_drawdown_events(allp['GLD'], allp['SPY'], min_depth=0.05)
spy = allp['SPY']
pk = spy.loc['2016-01-01':'2017-01-01'].idxmax(); tr = spy.loc[pk:'2018-01-01'].idxmin()
ev2 = compute_benchmark_drawdown_events(allp['GLD'], allp['SPY'], min_depth=0.0, named_windows={'w1': TimePeriod(pk, tr)})
def dump(ev, f):
    with open(os.path.join(out, f), 'w') as fh:
        fh.write(f'{len(ev)}\n')
        for _, r in ev.iterrows():
            rec = r['recovery'].strftime('%Y-%m-%d') if pd.notna(r['recovery']) else 'NaT'
            vals = ' '.join(f'{r[c]:.17g}' for c in ['benchmark_trough_return', 'benchmark_recovery_return', 'strategy_trough_return', 'strategy_recovery_return'])
            fh.write(f"{r['peak'].strftime('%Y-%m-%d')} {r['trough'].strftime('%Y-%m-%d')} {r['end'].strftime('%Y-%m-%d')} {rec} {vals}\n")
dump(ev, 'dd_events.txt'); dump(ev2, 'dd_events_named.txt')
print(len(ev), len(ev2))
