"""Reference outputs of qis.perfstats.perf_stats for test/test_perf_stats.f90."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis.perfstats.perf_stats as ps
import qis.perfstats.returns as ret
from qis.perfstats.config import PerfParams, PerfStat, ReturnTypes
here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data'); out = os.path.join(data, 'ref')
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
rates = pd.read_csv(os.path.join(data, 'rates.csv'), index_col=0, parse_dates=True).iloc[:, 0]
cols = ['Total', 'P.a. return', 'P.a. excess return', 'An. log return', 'An. log return ex', '1$ Invested',
        'Num Years', 'Start', 'End', 'Sharpe (rf=0)', 'Ex Sharpe', 'Log Sharpe', 'Log Ex Sharpe', 'Sortino',
        'Calmar', 'Vol', 'DownVol', 'AvgLogReturn', 'Avg Arith Return', 'An. arith return', 'Avg Arith Ex return',
        'An. arith excess return', 'Sharpe Arith', 'Ex Sharpe Arith', 'Num Obs', 'Max DD', 'Current DD',
        'Max DD/Vol', 'Worst', 'Best', 'Skewness', 'Kurtosis', 'Ex-post TRE', 'Alpha', 'An Alpha', 'Beta', 'R2', 'p-Alpha']
def save_table(t, name):
    t = t.reindex(columns=cols).astype(float)
    t.to_csv(os.path.join(out, name), float_format='%.17g', header=False)
save_table(ps.compute_ra_perf_table(prices), 'ra_default.csv')
save_table(ps.compute_ra_perf_table(prices, PerfParams(freq_vol='ME', freq_drawdown='W-FRI', rates_data=rates)), 'ra_me_rates.csv')
save_table(ps.compute_ra_perf_table(prices, PerfParams(freq='W-WED', return_type=ReturnTypes.RELATIVE)), 'ra_wwed_rel.csv')
save_table(ps.compute_ra_perf_table_with_benchmark(prices, benchmark='SPY', perf_params=PerfParams(freq_reg='ME')), 'ra_bench.csv')
save_table(ps.compute_ra_perf_table_with_benchmark(prices, benchmark='SPY', perf_params=PerfParams(freq='W-FRI', rates_data=rates), is_log_returns=True), 'ra_bench_w.csv')
# drawdowns
spy = prices['SPY']
dd, tuw = ps.compute_rolling_drawdown_time_under_water(spy, sampling_freq='D')
pd.DataFrame({'dd': dd, 'tuw': tuw}).to_csv(os.path.join(out, 'dd_tuw.csv'), float_format='%.17g', date_format='%Y-%m-%d')
gld = prices['GLD']
pd.DataFrame({'dd': ps.compute_rolling_drawdowns(gld)}).to_csv(os.path.join(out, 'rolling_dd_gld.csv'), float_format='%.17g', date_format='%Y-%m-%d')
with open(os.path.join(out, 'dd_scalars.txt'), 'w') as f:
    f.write(' '.join(f'{x:.17g}' for x in ps.compute_avg_max_dd(dd, is_max=False)) + '\n')
    f.write(' '.join(f'{x:.17g}' for x in ps.compute_avg_max_dd(tuw, is_max=True, q=0.2)) + '\n')
    r = ret.to_returns(prices, freq='ME').dropna()
    f.write(' '.join(f'{x:.17g}' for x in ps.compute_sharpe_arithmetic(r, af=12)) + '\n')
for fq, nm in [('D', 'dd_table_d.txt'), (None, 'dd_table_none.txt')]:
    t = ps.compute_drawdowns_stats_table(spy, max_num=15, freq=fq)
    with open(os.path.join(out, nm), 'w') as f:
        f.write(f'{len(t)}\n')
        for _, row in t.iterrows():
            f.write(f"{row['start'].strftime('%Y-%m-%d')} {row['trough'].strftime('%Y-%m-%d')} {row['end'].strftime('%Y-%m-%d')} "
                    f"{row['max_dd']:.17g} {row['days_dd']:.17g} {row['days_to_trough']:.17g} {row['days_recovery']:.17g} "
                    f"{row['peak']:.17g} {row['bottom']:.17g} {row['recovery']:.17g} {int(row['is_recovered'])}\n")
desc = ps.compute_desc_freq_table(ret.to_returns(prices), freq='YE')
desc.to_csv(os.path.join(out, 'desc_freq.csv'), float_format='%.17g', header=False)
print('done')
