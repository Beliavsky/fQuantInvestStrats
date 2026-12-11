"""Reference outputs for qis.portfolio.backtester, qis.utils.df_to_weights, PortfolioData numerics,
qis.portfolio.risk (contributions, risk_model, gaussian_var, stress_testing, factor_groups) and
qis.portfolio.attribution.group_exposures. Writes data/ref/portfolio_*.csv / *.txt.

Text files use one record per line: ``key n v1 ... vn`` (vectors and flattened matrices in row-major
order); the Fortran tests look records up by key."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis
from qis.portfolio.backtester import backtest_model_portfolio
from qis.portfolio.portfolio_data import compute_realized_pnl
from qis.utils import df_to_weights as dtw
from qis.portfolio.attribution.group_exposures import (resolve_group_partition, aggregate_grouped_data,
                                                       compute_lookthrough_exposures)
from qis.portfolio.risk import contributions as rc
from qis.portfolio.risk.risk_model import RiskModel
from qis.portfolio.risk.factor_groups import FactorGroupSpec
from qis.portfolio.risk import gaussian_var as gv
from qis.portfolio.risk import stress_testing as st

here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data'); out = os.path.join(data, 'ref')
os.makedirs(out, exist_ok=True)
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
rates = pd.read_csv(os.path.join(data, 'rates.csv'), index_col=0, parse_dates=True).iloc[:, 0]
tickers = list(prices.columns)


def save(df, name):
    if isinstance(df, pd.Series):
        df = df.to_frame()
    df.to_csv(os.path.join(out, f'portfolio_{name}.csv'), float_format='%.17g', date_format='%Y-%m-%d')


class KV:
    def __init__(self, name):
        self.fh = open(os.path.join(out, f'portfolio_{name}.txt'), 'w')

    def put(self, key, values):
        v = np.atleast_1d(np.asarray(values, dtype=float)).ravel()
        self.fh.write(f'{key} {len(v)} ' + ' '.join('nan' if np.isnan(x) else f'{x:.17g}' for x in v) + '\n')

    def close(self):
        self.fh.close()


# ---------------------------------------------------------------- backtests
rng = np.random.default_rng(7)
group_data = pd.Series(['Equity', 'Bonds', 'Commodities', 'Credit', 'Equity'], index=tickers)
lookthrough = pd.DataFrame({'Credit': [0.6], 'Bonds': [0.4]}, index=['HYG'])

# dated weights on calendar month ends (some fall on weekends), random long-only rows
wdates = pd.date_range('2015-01-31', '2024-11-30', freq='ME')
dated_weights = pd.DataFrame(rng.uniform(0.0, 0.4, (len(wdates), 5)), index=wdates, columns=tickers)
dated_weights.iloc[3, 2] = np.nan
save(dated_weights, 'in_dated_weights')
# per-period cost schedule from two era boundaries, carry panel
cost_schedule = pd.DataFrame([[0.0005, 0.0003, 0.0008, 0.001, 0.0015],
                              [0.0010, 0.0006, 0.0012, 0.002, 0.0025]],
                             index=pd.to_datetime(['2016-06-30', '2020-03-15']), columns=tickers)
save(cost_schedule, 'in_cost_schedule')
carry = pd.DataFrame([[0.01, 0.03, -0.005, 0.05, 0.02],
                      [0.015, 0.02, -0.01, 0.04, 0.03]],
                     index=pd.to_datetime(['2014-12-31', '2019-12-31']), columns=tickers)
save(carry, 'in_carry')
cost_vec = pd.Series([0.0002, 0.0004, 0.0006, 0.0008, 0.001], index=tickers)

cases = {
    'a': dict(weights=[0.3, 0.3, 0.2, 0.1, 0.1], rebalancing_freq='QE'),
    'b': dict(weights={'SPY': 0.5, 'TLT': 0.3, 'GLD': 0.2}, rebalancing_freq='ME', rebalancing_costs=0.001,
              management_fee=0.01, funding_rate=rates, is_rebalanced_at_first_date=True),
    'c': dict(weights=dated_weights, weight_implementation_lag=1, rebalancing_costs=cost_vec,
              instruments_carry=carry, constant_trade_level=100.0),
    'd': dict(weights=[0.4, 0.4, 0.3, 0.2, 0.2], rebalancing_freq='W-FRI', rebalancing_costs=cost_schedule,
              initial_nav=1000.0, funding_rate=rates, management_fee=0.02, is_rebalanced_at_first_date=True),
}
pds = {}
kvb = KV('bt')
for key, kw in cases.items():
    p = backtest_model_portfolio(prices=prices, ticker=f'port_{key}', **kw)
    pds[key] = p
    p.group_data = group_data
    p.group_order = list(group_data.unique())
    save(p.nav, f'bt_{key}_nav')
    save(p.units, f'bt_{key}_units')
    save(p.weights, f'bt_{key}_weights')
    save(p.instrument_pnl, f'bt_{key}_pnl')
    save(p.realized_costs, f'bt_{key}_costs')
    save(p.is_rebalancing.astype(float), f'bt_{key}_isreb')
    # PortfolioData numerics
    save(p.get_instruments_pnl(add_total=True, is_net=True), f'pd_{key}_net_pnl')
    save(p.get_instruments_pnl(add_total=False, is_net=True, is_unit_based_traded_volume=False,
                               is_compounded=True), f'pd_{key}_net_pnl_ccy')
    kvb.put(f'attrib_{key}', p.get_performance_attribution(add_total=True))
    save(p.get_instruments_navs(), f'pd_{key}_inst_navs')
    save(p.get_costs(add_total=True, roll_period=None), f'pd_{key}_costs')
    save(p.get_costs(is_agg=True, roll_period=260), f'pd_{key}_costs_agg_roll')
    save(p.get_costs(is_grouped=True, add_total=True, roll_period=None), f'pd_{key}_costs_grouped')
    save(p.get_turnover(add_total=True, roll_period=None), f'pd_{key}_turnover')
    save(p.get_turnover(is_agg=True, roll_period=260), f'pd_{key}_turnover_agg_roll')
    save(p.get_turnover(is_grouped=True, add_total=True, roll_period=None, lookthrough_matrix=lookthrough),
         f'pd_{key}_turnover_lt')
    save(p.get_weights(freq=None, is_grouped=True, add_total=True), f'pd_{key}_wgrouped')
    save(p.get_weights(freq=None, is_grouped=True, lookthrough_matrix=lookthrough), f'pd_{key}_wlt')
    save(p.compute_cumulative_attribution(), f'pd_{key}_cumattr')
    avg_costs, realized_pnl, mtm_pnl, total_pnl, trades = p.compute_realized_pnl()
    save(avg_costs, f'pd_{key}_rp_avg'); save(realized_pnl, f'pd_{key}_rp_real')
    save(mtm_pnl, f'pd_{key}_rp_mtm'); save(total_pnl, f'pd_{key}_rp_total'); save(trades, f'pd_{key}_rp_trades')

kvb.close()

# ---------------------------------------------------------------- df_to_weights
sdates = pd.bdate_range('2020-01-01', periods=40)
scores = pd.DataFrame(rng.normal(0.0, 1.0, (40, 5)), index=sdates, columns=tickers)
scores.iloc[2, 1] = np.nan; scores.iloc[5, :] = np.nan; scores.iloc[7, [0, 3]] = np.nan
scores.iloc[9, :] = -np.abs(scores.iloc[9, :])
save(scores, 'in_scores')
save(dtw.df_to_weight_allocation_sum1(scores.abs()), 'w_sum1_abs')
save(dtw.df_to_weight_allocation_sum1(scores + 0.3), 'w_sum1_signed')
save(dtw.df_to_long_only_allocation_sum1(scores), 'w_long_only')
save(dtw.df_nans_to_one_zero(scores), 'w_nans01')
save(dtw.df_to_equal_weight_allocation(scores), 'w_equal')
vec = pd.Series([1.0, 2.0, -0.5, 0.7, 1.5], index=tickers)
save(dtw.mult_df_columns_with_vector(scores, vec), 'w_mult')
save(dtw.mult_df_columns_with_vector(scores, vec, is_norm=True), 'w_mult_norm')
save(dtw.mult_df_columns_with_vector(scores, vec, is_norm=True, nan_fill_zero=True), 'w_mult_norm_fill')
save(dtw.mult_df_columns_with_vector_group(scores, vec, group_data=group_data, is_norm=True, return_df=True),
     'w_mult_group')
save(dtw.df_to_top_bottom_n_indicators(scores, num_top_assets=2), 'w_topbottom')
save(dtw.df_to_top_bottom_n_indicators(scores, num_top_assets=2, is_top_and_bottom=False), 'w_top')
save(dtw.generate_static_weights_schedule(prices, {'SPY': 0.3, 'TLT': 0.2, 'HYG': 0.2, 'EEM': 0.2},
                                          rebalancing_freq='QE'), 'w_static_sched')
save(dtw.generate_static_weights_schedule(prices, [0.3, 0.2, 0.1, 0.2, 0.2], rebalancing_freq='YE',
                                          is_preserve_total_exposure=False, include_start_date=False),
     'w_static_sched2')
save(dtw.generate_static_weights_schedule(prices, [0.3, 0.2, 0.1, 0.2, 0.2], rebalancing_freq='YE',
                                          is_rescale_to_live_universe=False), 'w_static_sched3')
save(compute_lookthrough_exposures(dated_weights, group_data=group_data, lookthrough_matrix=lookthrough),
     'lt_exposures')

# ---------------------------------------------------------------- risk inputs
kv = KV('risk')
wret = prices.ffill().resample('W-FRI').last().pct_change()
covar_dates = pd.to_datetime(['2015-12-31', '2017-06-30', '2019-12-31', '2022-06-30'])
covar_dict = {}
for d in covar_dates:
    window = wret.loc[:d].iloc[-52:]
    cov = 52.0 * window.cov(min_periods=20)
    covar_dict[d] = cov
for k, (d, cov) in enumerate(covar_dict.items()):
    kv.put(f'covar_{k}', cov.to_numpy())
kv.put('covar_dates', [(d - pd.Timestamp('1970-01-01')).days for d in covar_dates])
# factor model: consistent covariance B F B' + D
B = pd.DataFrame([[1.0, 0.1], [-0.2, 0.9], [0.3, 0.2], [0.6, 0.5], [1.2, -0.1]], index=tickers, columns=['F1', 'F2'])
fm_cov, fm_fcov, fm_res, fm_load = {}, {}, {}, {}
for k, d in enumerate(covar_dates):
    F = pd.DataFrame([[0.03 * (1 + 0.2 * k), 0.004], [0.004, 0.01 * (1 + 0.1 * k)]], index=B.columns, columns=B.columns)
    D = pd.Series([0.01, 0.005, 0.02, 0.008, 0.03 + 0.002 * k], index=tickers)
    Bk = B * (1.0 + 0.05 * k)
    fm_load[d] = Bk; fm_fcov[d] = F; fm_res[d] = D
    fm_cov[d] = Bk @ F @ Bk.T + pd.DataFrame(np.diag(D), index=tickers, columns=tickers)
    kv.put(f'fm_load_{k}', Bk.to_numpy()); kv.put(f'fm_fcov_{k}', F.to_numpy()); kv.put(f'fm_res_{k}', D.to_numpy())
    kv.put(f'fm_cov_{k}', fm_cov[d].to_numpy())

wp = pd.Series([0.3, 0.2, 0.1, 0.25, 0.15], index=tickers)
wb = pd.Series([0.25, 0.25, 0.1, 0.2, 0.2], index=tickers)
wp0 = pd.Series([0.4, 0.3, 0.1, 0.2, 0.0], index=tickers)  # unheld EEM, unavailable on first date
kv.put('wp', wp); kv.put('wb', wb); kv.put('wp0', wp0)
risk_groups = pd.Series(['Equity', 'Bonds', 'Credit', 'Equity'], index=['SPY', 'TLT', 'HYG', 'EEM'])  # GLD unassigned

# contributions
c0 = covar_dict[covar_dates[0]]; c1 = covar_dict[covar_dates[1]]
kv.put('fill_unavail', rc.fill_unavailable_unheld(c0, wp0).to_numpy())
kv.put('rc_0', rc.compute_portfolio_risk_contributions(wp0, c0))
kv.put('rc_0_held', rc.compute_portfolio_risk_contributions(wp, c0))
kv.put('rc_1', rc.compute_portfolio_risk_contributions(wp, c1))
kv.put('rcr_1', rc.compute_portfolio_risk_contribution_ratios(wp, c1))
kv.put('rcr_zero', rc.compute_portfolio_risk_contribution_ratios(wp * 0, c1))
full_groups = group_data
kv.put('rcg_1', rc.compute_group_portfolio_risk_contribution_ratios(wp, c1, full_groups))
kv.put('rcg_lt_1', rc.compute_group_portfolio_risk_contribution_ratios(wp, c1, group_data=full_groups,
                                                                       lookthrough_matrix=lookthrough))
kv.put('brc_1', rc.compute_benchmark_portfolio_risk_contributions(wp, wb, c1))
kv.put('brc_ind_1', rc.compute_benchmark_portfolio_risk_contributions(wp, wb, c1, is_independent_risk=True))
kv.put('brc_0', rc.compute_benchmark_portfolio_risk_contributions(wp0, wp0 * 0.5, c0))
d1 = covar_dates[1]
m, ms, mi = rc.calculate_marginal_active_risk(wp.to_numpy(), wb.to_numpy(), fm_load[d1].to_numpy().T,
                                              fm_fcov[d1].to_numpy(), fm_res[d1].to_numpy())
kv.put('mar', m); kv.put('mar_sys', ms); kv.put('mar_idio', mi)
kv.put('ars', rc.calculate_active_risk_squared(wp.to_numpy(), wb.to_numpy(), fm_load[d1].to_numpy().T,
                                               fm_fcov[d1].to_numpy(), fm_res[d1].to_numpy()))
# portfolio-data covariance-implied vol / contributions on the covariance dates (dated input weights)
pc = pds['c']
kv.put('pd_exante_vol', pc.compute_ex_anti_portfolio_vol_implied_by_covar(covar_dict=covar_dict))
kv.put('pd_rc', pc.compute_risk_contributions_implied_by_covar(covar_dict=covar_dict).to_numpy())
kv.put('pd_rc_grouped_norm', pc.compute_risk_contributions_implied_by_covar(
    covar_dict=covar_dict, group_data=group_data, normalise=True).to_numpy())

# group partition
part = resolve_group_partition(group_data, pd.Index(tickers), lookthrough)
kv.put('partition', part.to_numpy())
with open(os.path.join(out, 'portfolio_partition_cols.txt'), 'w') as fh:
    fh.write(' '.join(part.columns) + '\n')

# risk model on empirical covariances
rm = RiskModel(covar=covar_dict)
kv.put('tre_0', rm.compute_tre_at_date(wb * 0, wp0, covar_dates[0]))
kv.put('tre_1', rm.compute_tre_at_date(wb, wp, d1))
kv.put('tre_g_1', rm.compute_tre_at_date(wb, wp, d1, group_data=risk_groups))
kv.put('tre_lt_1', rm.compute_tre_at_date(wb, wp, d1, group_data=full_groups, lookthrough_matrix=lookthrough))
gl = pd.DataFrame({'G1': [1.0, 0.5, 0.0, -0.3, 0.2], 'G2': [0.0, 0.5, 1.0, 1.0, np.nan]}, index=tickers)
kv.put('in_group_loadings', gl.to_numpy())
kv.put('tre_gl_1', rm.compute_tre_by_group_loadings_at_date(wb, wp, d1, gl))
pw_hist = dated_weights.iloc[::7]
save(pw_hist, 'in_pw_hist')
kv.put('tre_hist', rm.compute_tre_history(wb, pw_hist))
kv.put('tre_hist_g', rm.compute_tre_history(wb, pw_hist, group_data=risk_groups).to_numpy())
kv.put('beta_1', rm.compute_benchmark_beta_at_date(wb, wp, d1))
kv.put('beta_hist', rm.compute_benchmark_beta_history(wb, pw_hist))
kv.put('beta_load_0', rm.compute_benchmark_beta_loadings_at_date(wp0, covar_dates[0]))
kv.put('mcte_1', rm.compute_marginal_tre_at_date(wb, wp, d1).to_numpy())
kv.put('mcte_g_1', rm.compute_marginal_tre_at_date(wb, wp, d1, group_data=risk_groups).to_numpy())
kv.put('mcte_lt_1', rm.compute_marginal_tre_at_date(wb, wp, d1, group_data=full_groups,
                                                    lookthrough_matrix=lookthrough).to_numpy())
kv.put('mcte_0_unknown', rm.compute_marginal_tre_at_date(wb * 0, wp, covar_dates[0]).to_numpy())
# factor risk model
fgroups = {'FAM': FactorGroupSpec('FAM', ('F1', 'F2'), (0.7, 0.3))}
rmf = RiskModel(covar=fm_cov, factor_loadings=fm_load, factor_covar=fm_fcov, residual_vars=fm_res,
                factor_groups=fgroups)
d2 = covar_dates[2]
kv.put('fm_expo_2', rmf.compute_exposures_at_date(wp, d2))
kv.put('fm_expo_hist', rmf.compute_exposures_history(pw_hist).to_numpy())
kv.put('fm_dec_2', rmf.compute_tre_decomposition_at_date(wb, wp, d2))
kv.put('fm_dec_hist', rmf.compute_tre_decomposition_history(wb, pw_hist).to_numpy())
kv.put('fm_mcte_2', rmf.compute_marginal_tre_at_date(wb, wp, d2).to_numpy())
kv.put('fm_mcte_g_2', rmf.compute_marginal_tre_at_date(wb, wp, d2, group_data=risk_groups).to_numpy())
kv.put('fm_fgexpo_2', rmf.compute_factor_group_exposures_at_date(wp, d2).to_numpy())
kv.put('fm_tre_2', rmf.compute_tre_at_date(wb, wp, d2))

# gaussian VaR: export the antithetic draws so the Fortran engine can reuse them
spec = gv.GaussianVarSpec(confidence=0.99, horizon_years=0.5, simulations=2000, random_seed=3)
mc = gv.GaussianMonteCarlo(spec)
kv.put('mc_draws', mc.draws[:spec.simulations // 2, :])
kv.put('mc_bq', mc.benchmark_quantile)
res = gv.compute_gaussian_portfolio_risk(c1, wp, wb, d1, mc)
kv.put('gvar', [res[k] for k in ['portfolio_var', 'benchmark_var', 'var_ratio', 'ex_ante_beta', 'tracking_error',
                                 'portfolio_volatility', 'benchmark_volatility', 'analytical_var',
                                 'mc_relative_error']])
res0 = gv.compute_gaussian_portfolio_risk(c0, wp0, wp0 * 0, covar_dates[0], mc)
kv.put('gvar_zero_bench', [res0[k] for k in ['portfolio_var', 'benchmark_var', 'var_ratio', 'ex_ante_beta',
                                             'tracking_error', 'portfolio_volatility', 'benchmark_volatility',
                                             'analytical_var', 'mc_relative_error']])

# stress testing
fl = ['F1', 'F2', 'F3']
fcov = pd.DataFrame([[0.04, 0.01, -0.005], [0.01, 0.02, 0.002], [-0.005, 0.002, 0.01]], index=fl, columns=fl)
betas = pd.DataFrame([[1.0, 0.2, 0.0], [-0.3, 0.1, 1.1], [0.2, 0.8, 0.1], [0.5, 0.3, 0.4], [1.3, -0.2, 0.0]],
                     index=tickers, columns=fl)
resv = pd.Series([0.01, 0.004, 0.02, 0.006, 0.03], index=tickers)
amounts = pd.Series([300.0, 200.0, -50.0, 150.0, 100.0], index=tickers)
kv.put('st_fcov', fcov.to_numpy()); kv.put('st_betas', betas.to_numpy()); kv.put('st_resv', resv)
kv.put('st_amounts', amounts)
kv.put('st_price_shock', st.price_target_log_shock(100.0, 85.0))
kv.put('st_return_shock', st.return_log_shock(-0.2, 0.8))
kv.put('st_duration_shock', st.duration_log_shock(0.005, 7.0))
kv.put('st_cond_shock', st.conditional_factor_shock(fcov, {'F1': -0.1, 'F3': 0.02}))
kv.put('st_cond_cov', st.conditional_factor_covariance(fcov, ['F1']).to_numpy())
shocks = pd.DataFrame([[-0.1, -0.02, 0.01], [0.05, 0.0, -0.03]], index=['s1', 's2'], columns=fl)
adj = pd.DataFrame(rng.normal(0, 0.01, (2, 5)), index=['s1', 's2'], columns=tickers)
kv.put('st_shocks', shocks.to_numpy()); kv.put('st_adj', adj.to_numpy())
proj = st.project_factor_scenarios(betas, amounts, shocks, adj)
kv.put('st_proj_pnl', proj.asset_pnl.to_numpy()); kv.put('st_proj_attr', proj.factor_attribution.to_numpy())
kv.put('st_proj_logs', proj.asset_log_returns.to_numpy())
band = st.compute_conditional_scenario_band(fcov, betas, resv, amounts / 1000.0, ['F1', 'F2'],
                                            pd.Series([-0.05, 0.0, 0.04], index=['a', 'b', 'c']), 0.25, 0.9)
kv.put('st_band_summary', band.summary.to_numpy())
kv.put('st_band_vols', [band.annual_idio_vol, band.annual_factor_vol, band.annual_total_vol])
kv.put('st_band_ccov', band.conditional_factor_covariance.to_numpy())
grid = pd.Index([-0.2, -0.1, 0.1], name='F1 return')
sens = st.compute_factor_sensitivity(fcov, betas, resv, amounts, 1000.0, ['F1'], grid, 1.0, 0.95)
kv.put('st_sens_shocks', sens.factor_log_shocks.to_numpy())
kv.put('st_sens_pnl', sens.projection.asset_pnl.to_numpy())
kv.put('st_sens_attr', sens.projection.factor_attribution.to_numpy())
kv.put('st_sens_summary', sens.band.summary.to_numpy())
kv.close()
print('ok')
