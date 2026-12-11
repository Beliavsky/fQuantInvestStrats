"""Reference outputs of qis.perfstats.returns for test/test_returns.f90."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis.perfstats.returns as ret
from qis.perfstats.config import ReturnTypes, PerfParams
here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data')
out = os.path.join(data, 'ref')
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
rates = pd.read_csv(os.path.join(data, 'rates.csv'), index_col=0, parse_dates=True).iloc[:, 0]
def save(df, name):
    if isinstance(df, pd.Series):
        df = df.to_frame()
    df.index.name = 'date'
    df.to_csv(os.path.join(out, name), float_format='%.17g', date_format='%Y-%m-%d')
save(ret.to_returns(prices, return_type=ReturnTypes.RELATIVE), 'ret_rel.csv')
save(ret.to_returns(prices, is_log_returns=True), 'ret_log.csv')
save(ret.to_returns(prices, return_type=ReturnTypes.DIFFERENCE, ffill_nans=False), 'ret_diff_nofill.csv')
save(ret.to_returns(prices, freq='ME'), 'ret_me.csv')
save(ret.to_returns(prices, freq='W-FRI', is_log_returns=True, drop_first=True), 'ret_wfri_log.csv')
save(ret.to_returns(prices, freq='QE', include_end_date=True, is_first_zero=True), 'ret_qe_end.csv')
r = ret.to_returns(prices)
save(ret.returns_to_nav(r), 'nav0.csv')
save(ret.returns_to_nav(r, init_period=1, constant_trade_level=True), 'nav1_ctl.csv')
save(ret.returns_to_nav(np.log1p(r), is_log_returns=True, init_value=100.0), 'nav_log_init.csv')
save(ret.returns_to_nav(r, freq='ME'), 'nav_me.csv')
with open(os.path.join(out, 'returns_scalars.txt'), 'w') as f:
    f.write(' '.join(f'{x:.17g}' for x in ret.compute_total_return(prices)) + '\n')
    f.write(' '.join(f'{x:.17g}' for x in ret.compute_pa_return(prices)) + '\n')
    f.write(' '.join(f'{x:.17g}' for x in ret.compute_pa_return(prices.iloc[:200], annualize_less_1y=True)) + '\n')
    pp = PerfParams(rates_data=rates)
    for c in prices.columns:
        d = ret.compute_returns_dict(prices[c].dropna(), perf_params=pp)
        f.write(' '.join(f'{float(d[k]):.17g}' for k in ['Total', 'P.a. return', 'P.a. excess return', 'An. log return',
                                                     'An. log return ex', '1$ Invested', 'Num Years']) + '\n')
    f.write(' '.join(f'{x:.17g}' for x in ret.estimate_vol(r.iloc[:30].to_numpy())) + '\n')
    f.write(' '.join(f'{x:.17g}' for x in ret.estimate_vol(r.iloc[:15].to_numpy())) + '\n')
    f.write(f"{ret.implied_leverage(2*r['SPY'] - 0.0001, r['SPY']):.17g}\n")
# keys of the dict for documentation
print(list(ret.compute_returns_dict(prices['SPY'].dropna(), perf_params=PerfParams(rates_data=rates)).keys()))
save(ret.compute_excess_returns(r, rates), 'excess.csv')
save(ret.compute_sampled_vols(prices, freq_vol='ME'), 'svol_me.csv')
save(ret.compute_sampled_vols(prices, freq_vol='QE', freq_return='W-FRI'), 'svol_qe_wfri.csv')
navs = prices.iloc[:, :3]
save(ret.compute_net_navs_ex_perf_man_fees(prices, man_fee=0.02, perf_fee=0.2, perf_fee_frequency='QE'), 'net_navs.csv')
save(ret.lever_returns(r, leverage=1.5, financing_rate=rates, periods_per_year=252), 'lever.csv')
save(ret.delever_returns(r, leverage=0.5, financing_rate=0.03, periods_per_year=252), 'delever.csv')
w = pd.DataFrame(np.tile([0.3, 0.2, 0.2, 0.2, 0.1], (len(r), 1)), index=r.index, columns=r.columns)
w.iloc[::7] = w.iloc[::7] * 1.1
save(ret.to_portfolio_returns(w, r), 'port_ret.csv')
save(ret.portfolio_returns_to_nav(r.multiply(w.shift(1))), 'port_nav.csv')
save(ret.to_quarterly_returns(r), 'quarterly.csv')
pnav = ret.returns_to_nav(ret.to_portfolio_returns(w, r.fillna(0.0)))
cnav = prices[['SPY', 'TLT']]
save(ret.adjust_component_navs_to_portfolio(pnav, cnav), 'adj_components.csv')
save(ret.long_short_to_relative_nav(prices['SPY'], prices['TLT']), 'long_short.csv')
save(ret.get_excess_returns_nav(prices, rates, freq='B'), 'excess_nav.csv')
print('done')
