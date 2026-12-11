"""Reference outputs for the factsheet report numerics: qis.portfolio.reports._performance_inference,
_holdings_alpha, alpha_coverage, _paired_performance_inference, _multi_performance_inference, the
ex-post / ex-ante benchmark helpers of strategy_benchmark_tre_factsheet and PortfolioData /
MultiPortfolioData analytics (qis_portfolio_analytics). Writes data/ref/reports_*.txt with one record
per line: ``key n v1 ... vn``; dates are serial days since 1970-01-01."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis
from qis.portfolio.backtester import backtest_model_portfolio
from qis.portfolio.multi_portfolio_data import MultiPortfolioData
from qis.perfstats.significance import InterceptInference
from qis.portfolio.reports._performance_inference import compute_performance_inference
from qis.portfolio.reports._paired_performance_inference import compute_paired_performance_inference
from qis.portfolio.reports._multi_performance_inference import compute_multi_performance_inference
from qis.portfolio.reports.alpha_coverage import HoldingsAlphaCoverage
from qis.portfolio.reports.strategy_benchmark_tre_factsheet import (
    _compute_ex_post_benchmark_series, _compute_ex_ante_benchmark_beta)
from qis.portfolio.risk.risk_model import RiskModel

here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data'); out = os.path.join(data, 'ref')
os.makedirs(out, exist_ok=True)
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
rates = pd.read_csv(os.path.join(data, 'rates.csv'), index_col=0, parse_dates=True).iloc[:, 0]
EPOCH = pd.Timestamp('1970-01-01')


def day(x):
    return np.nan if pd.isna(x) else float((pd.Timestamp(x) - EPOCH).days)


def days(index):
    return [day(x) for x in index]


class KV:
    def __init__(self, name):
        self.fh = open(os.path.join(out, f'reports_{name}.txt'), 'w')

    def put(self, key, values):
        v = np.atleast_1d(np.asarray(values, dtype=float)).ravel()
        self.fh.write(f'{key} {len(v)} ' + ' '.join('nan' if np.isnan(x) else f'{x:.17g}' for x in v) + '\n')

    def close(self):
        self.fh.close()


WFIELDS = ['start', 'end', 'n_obs', 'n_periods', 'years', 'hac_lower', 'hac_upper', 'hac_se', 'hac_lags',
           None, 'pvalue', 'iid_lower', 'iid_upper', 'rho', 'comparison_estimate', 'comparison_se',
           'comparison_lower', 'comparison_upper', 'comparison_pvalue', 'comparison_rho']


def put_windows(kv, key, table, est):
    for j, (_, row) in enumerate(table.iterrows()):
        vals = []
        for f in WFIELDS:
            name = est if f is None else f
            v = row.get(name, np.nan)
            vals.append(day(v) if f in ('start', 'end') else (np.nan if v is None else float(v)))
        kv.put(f'{key}_w{j + 1}', vals)


def put_path(kv, key, frame, alpha):
    if frame.empty:
        kv.put(f'{key}_n', [0])
        return
    kv.put(f'{key}_n', [len(frame)])
    kv.put(f'{key}_dates', days(frame.date))
    for c, k in (('estimate', 'est'), ('ci_lower', 'lo'), ('ci_upper', 'hi')):
        kv.put(f'{key}_{k}', frame[c].to_numpy(float))
    if alpha:
        for c, k in (('comparison_estimate', 'cest'), ('comparison_lower', 'clo'), ('comparison_upper', 'chi')):
            kv.put(f'{key}_{k}', frame[c].to_numpy(float))


def put_meta(kv, key, m):
    kv.put(f'{key}_meta', [m['af'], m['minimum_observations'], m['rolling_years'] or 0, m['expanding_warmup']])
    if 'sample_fallback' in m:
        kv.put(f'{key}_sample', [float(m['sample_fallback']), m['report_n_periods'], m['available_n_obs'],
                                 m['unavailable_n_obs'], m['discarded_valid_n_obs']])
        kv.put(f'{key}_excluded', [v for r in m['excluded_ranges'] for v in (day(r['start']), day(r['end']), r['n_periods'])] or [-1])
        kv.put(f'{key}_unavailable', [v for r in m['unavailable_ranges'] for v in (day(r['start']), day(r['end']), r['n_periods'])] or [-1])


DIAG = ['lagged_beta', 'complete_coverage', 'strict_beta', 'strict_complete_coverage', 'strict_alpha',
        'unknown_weights', 'total_gross', 'direct_gross', 'proxy_gross', 'omitted_gross', 'uncovered_gross']


def put_diag(kv, key, diag, prefix=''):
    for c in DIAG:
        kv.put(f'{key}_{c}', diag[prefix + c].astype(float).to_numpy())


def put_inference(kv, key, d, paired=False):
    put_windows(kv, f'{key}_sh', d.windows, 'sharpe')
    put_windows(kv, f'{key}_al', d.alpha_windows, 'alpha')
    put_path(kv, f'{key}_sh_exp', d.expanding, False)
    put_path(kv, f'{key}_sh_rol', d.rolling, False)
    put_path(kv, f'{key}_al_exp', d.alpha_expanding, True)
    put_path(kv, f'{key}_al_rol', d.alpha_rolling, True)
    put_meta(kv, f'{key}_sh', d.metadata)
    put_meta(kv, f'{key}_al', d.metadata['alpha'])
    ret = d.returns
    kv.put(f'{key}_ret_dates', days(ret.index))
    kv.put(f'{key}_returns', ret.to_numpy(float).ravel())  # row major
    kv.put(f'{key}_alpha_dates', days(d.alpha_returns.index))
    kv.put(f'{key}_alpha', d.alpha_returns.to_numpy(float))


# ---------------------------------------------------------------- portfolios
pdA = backtest_model_portfolio(prices=prices, weights=[0.3, 0.3, 0.2, 0.1, 0.1], rebalancing_freq='QE', ticker='A')
pdB = backtest_model_portfolio(prices=prices, weights=[0.5, 0.3, 0.2, 0.0, 0.0], rebalancing_freq='ME', ticker='B')
pdC = backtest_model_portfolio(prices=prices, weights=[0.2, 0.2, 0.2, 0.2, 0.2], rebalancing_freq='W-FRI', ticker='C')
tp = qis.TimePeriod('2016-01-01', '2024-12-31')
spy = prices[['SPY']]

kv = KV('inference')
# case 1: single strategy, monthly Sharpe with cash, weekly holdings alpha
d1 = compute_performance_inference(pdA.get_portfolio_nav(), spy, tp, 'ME', rates_data=rates,
                                   instrument_prices=pdA.prices, weights=pdA.get_weights(freq=None),
                                   freq_beta='W-WED', factor_beta_span=52)
put_inference(kv, 'c1', d1)
put_diag(kv, 'c1', d1.alpha_diagnostics)
kv.put('c1_est_start', [day(d1.metadata['alpha']['estimation_start'])])

# case 2: weekly Sharpe, daily alpha, prewhitened primary, explicit coverage (proxies + dust)
policy = HoldingsAlphaCoverage(weight_tolerance=0.15, total_weight_tolerance=0.25,
                               proxy_map={'HYG': 'TLT'}, proxy_prices=prices[['SPY', 'TLT']])
d2 = compute_performance_inference(pdA.get_portfolio_nav(), spy, qis.TimePeriod('2016-01-01', '2024-12-31'),
                                   'W-WED', instrument_prices=pdA.prices, weights=pdA.get_weights(freq=None),
                                   freq_beta='B', factor_beta_span=63,
                                   alpha_inference=InterceptInference.PREWHITENED_AR1, alpha_coverage=policy)
put_inference(kv, 'c2', d2)
put_diag(kv, 'c2', d2.alpha_diagnostics)
kv.put('c2_est_start', [day(d2.metadata['alpha']['estimation_start'])])

# case 3: quarterly Sharpe, monthly alpha, no instrument history -> alpha unavailable
d3 = compute_performance_inference(pdC.get_portfolio_nav(), spy, tp, 'QE', rates_data=rates,
                                   instrument_prices=pdC.prices, weights=pdC.get_weights(freq=None),
                                   freq_beta='ME', factor_beta_span=12)
put_inference(kv, 'c3', d3)
put_diag(kv, 'c3', d3.alpha_diagnostics)

# case 4: paired strategy vs comparison
d4 = compute_paired_performance_inference(pdA, pdB, spy, tp, 'ME', rates_data=rates, freq_beta='W-WED',
                                          factor_beta_span=52)
put_inference(kv, 'c4', d4, paired=True)
for k in ('Strategy', 'Comparison'):
    put_diag(kv, f'c4_{k}', d4.alpha_diagnostics, prefix=k + '_')
kv.put('c4_strict_alpha', d4.alpha_diagnostics['strict_alpha'].to_numpy(float))

# case 5: multi-strategy summary with Holm, base = second portfolio
mpd = MultiPortfolioData([pdA, pdB, pdC], benchmark_prices=spy)
d5 = compute_multi_performance_inference(mpd, base_portfolio_id=1, time_period=tp, freq='ME', rates_data=rates,
                                         freq_beta='W-WED', factor_beta_span=52, include_paths=False)
s = d5.summary
for c in ('estimate', 'ci_lower', 'ci_upper', 'se', 'pvalue', 'n_obs', 'hac_lags', 'comparison_lower',
          'comparison_upper', 'comparison_se', 'comparison_pvalue', 'pvalue_holm'):
    kv.put(f'c5_{c}', s[c].to_numpy(float))
kv.put('c5_start', days(s.start)); kv.put('c5_end', days(s.end))
kv.put('c5_status', [{'unavailable': 0, 'complete': 1, 'no comparisons': 2}[d5.metadata['adjustment_status']]])
kv.close()
print('reports_inference.txt written')

# case 6: multi-strategy summary on a gap-free period so the Holm family is complete
kv = KV('multi')
d6 = compute_multi_performance_inference(mpd, base_portfolio_id=0, time_period=qis.TimePeriod('2017-06-30', '2024-10-31'),
                                         freq='ME', freq_beta='W-WED', factor_beta_span=52, include_paths=True)
s = d6.summary
for c in ('estimate', 'ci_lower', 'ci_upper', 'se', 'pvalue', 'n_obs', 'hac_lags', 'comparison_lower',
          'comparison_upper', 'comparison_se', 'comparison_pvalue', 'pvalue_holm'):
    kv.put(f'c6_{c}', s[c].to_numpy(float))
kv.put('c6_start', days(s.start)); kv.put('c6_end', days(s.end))
kv.put('c6_status', [{'unavailable': 0, 'complete': 1, 'no comparisons': 2}[d6.metadata['adjustment_status']]])
put_inference(kv, 'c6p2', d6.pairs[2], paired=True)
kv.close()
print('reports_multi.txt written')

# ---------------------------------------------------------------- PortfolioData / MultiPortfolioData analytics
kv = KV('analytics')
tp2 = qis.TimePeriod('2016-01-01', '2024-06-30')
spy_s = prices['SPY']
for key, p in (('a', pdA), ('b', pdB)):
    betas = p.compute_portfolio_benchmark_betas(benchmark_prices=prices[['SPY', 'TLT']], time_period=tp2)
    kv.put(f'{key}_betas_dates', days(betas.index)); kv.put(f'{key}_betas', betas.to_numpy(float).ravel())
    att = p.compute_portfolio_benchmark_attribution(benchmark_prices=prices[['SPY', 'TLT']], time_period=tp2,
                                                    freq_beta='W-WED', factor_beta_span=26)
    kv.put(f'{key}_attrib_dates', days(att.index)); kv.put(f'{key}_attrib', att.to_numpy(float).ravel())
    r = p.get_instruments_returns(time_period=tp2)
    kv.put(f'{key}_inst_ret', r.to_numpy(float).ravel())
    pr = p.get_instruments_periodic_returns(time_period=tp2, freq='ME')
    kv.put(f'{key}_per_ret_dates', days(pr.index)); kv.put(f'{key}_per_ret', pr.to_numpy(float).ravel())
    kv.put(f'{key}_perf_attrib', p.get_instruments_performance_attribution(time_period=tp2).to_numpy(float))
    kv.put(f'{key}_risk_attrib', p.get_instruments_pnl_risk_attribution(time_period=tp2).to_numpy(float))
    kv.put(f'{key}_risk_attrib_sa', p.get_instruments_pnl_risk_attribution(time_period=tp2, is_standalone=True).to_numpy(float))
    kv.put(f'{key}_num_inv', p.get_num_investable_instruments(time_period=tp2).to_numpy(float).ravel())
    at = p.get_attribution_table_by_instrument(time_period=tp2, freq='ME')
    kv.put(f'{key}_attr_table_dates', days(at.index)); kv.put(f'{key}_attr_table', at.to_numpy(float).ravel())
    pv = p.compute_portfolio_vol(time_period=tp2)
    kv.put(f'{key}_vol_dates', days(pv.index)); kv.put(f'{key}_vol', pv.to_numpy(float).ravel())

mpd2 = MultiPortfolioData([pdA, pdB], benchmark_prices=spy)
ra = mpd2.compute_rolling_benchmark_alpha(benchmark_price=spy_s, freq_beta='B', factor_beta_span=130, time_period=tp2)
kv.put('rolling_alpha_dates', days(ra.index)); kv.put('rolling_alpha', ra.to_numpy(float).ravel())
ra = mpd2.compute_rolling_benchmark_alpha(benchmark_price=spy_s, freq_beta='W-WED', factor_beta_span=26)
kv.put('rolling_alpha_w_dates', days(ra.index)); kv.put('rolling_alpha_w', ra.to_numpy(float).ravel())
tet = mpd2.compute_tracking_error_table(time_period=tp2)
kv.put('te_table', tet.to_numpy(float).ravel())   # rows instruments (sorted!), columns as in Python
kv.put('te_table_index', [list(prices.columns).index(i) + 1 for i in tet.index])

# tre factsheet helpers
tre, beta, alpha = _compute_ex_post_benchmark_series(pdA.get_portfolio_nav(), pdB.get_portfolio_nav())
kv.put('xp_tre_dates', days(tre.index)); kv.put('xp_tre', tre.to_numpy(float))
kv.put('xp_beta_dates', days(beta.index)); kv.put('xp_beta', beta.to_numpy(float))
kv.put('xp_alpha', alpha.to_numpy(float))
# covariances: trailing 260-day sample covariance of daily returns at quarter ends
rets = prices.pct_change(fill_method=None)
cdates = pd.date_range('2016-03-31', '2024-12-31', freq='QE')
covar = {}
for d in cdates:
    c = rets.loc[:d].tail(260).cov() * 260
    covar[d] = c
kv.put('cov_dates', days(cdates))
kv.put('cov', np.stack([covar[d].to_numpy(float) for d in cdates]).ravel())  # (k, i, j) row major
rm = RiskModel(covar=covar)
wa = pdA.get_weights(freq=None, is_input_weights=False)
wb = pdB.get_weights(freq=None, is_input_weights=False)
xa = _compute_ex_ante_benchmark_beta(rm, benchmark_weights=wb, portfolio_weights=wa, time_period=tp2)
kv.put('xa_beta_dates', days(xa.index)); kv.put('xa_beta', xa.to_numpy(float))
te = rm.compute_tre_history(benchmark_weights=wb, portfolio_weights=wa, strict=False)
kv.put('xa_tre', te.to_numpy(float))
kv.close()
print('reports_analytics.txt written')
