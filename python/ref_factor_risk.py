"""Reference values from qis.portfolio.risk.ex_post_tracking_error / ewm_covar_risk /
factor_model / ewm_factor_model / covariance_forecast for the Fortran test
test_factor_risk.f90. Outputs go to data/ref/risk_<name>.txt ('nrows ncols' then rows;
long series subsampled at every `step`-th row)."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis
import qis.models.linear.ewm as ewm
import qis.portfolio.risk.ex_post_tracking_error as ept
import qis.portfolio.risk.ewm_covar_risk as ecr
import qis.portfolio.risk.factor_model as fm
import qis.portfolio.risk.ewm_factor_model as efm
import qis.portfolio.risk.covariance_forecast as cf
from qis.portfolio.risk.risk_model import RiskModel
from qis.models.linear.ewm import NanBackfill as NB, InitType as IT, MeanAdjType as MA

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'ref')
os.makedirs(out, exist_ok=True)


def w(name, a, step=1):
    if isinstance(a, (pd.DataFrame, pd.Series)):
        a = a.to_numpy(dtype=float)
    a = np.asarray(a, dtype=float)
    if a.ndim == 0:
        a = a.reshape(1, 1)
    elif a.ndim == 1:
        a = a.reshape(-1, 1)
    elif a.ndim > 2:
        a = a.reshape(a.shape[0], -1)
    a = a[::step]
    with open(os.path.join(out, f'risk_{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else ('inf' if v > 0 else '-inf') if np.isinf(v)
                             else '%.16g' % v for v in row) + '\n')


def wdates(name, idx):
    w(name, (pd.DatetimeIndex(idx) - pd.Timestamp('1970-01-01')).days.to_numpy())


prices = pd.read_csv(os.path.join(here, '..', 'data', 'prices.csv'), index_col=0, parse_dates=True)
prices.index = pd.DatetimeIndex(prices.index, freq='B')
cols = prices.columns
r = np.log(prices).diff()
t, n = r.shape
k = np.arange(t)[:, None]
W = pd.DataFrame(0.2 + 0.1 * np.sin(k / 50.0 + np.arange(n)[None, :]), index=prices.index, columns=cols)
W3 = W.iloc[:, 2:]
W3b = pd.DataFrame(0.3 + 0.05 * np.cos(k / 30.0 + np.arange(3)[None, :]), index=prices.index, columns=W3.columns)

# ================================================================ ex_post_tracking_error
pnav = 0.6 * prices['SPY'] + 0.4 * prices['TLT']
bnav = prices['SPY']
te = ept.compute_ewma_realised_tracking_error(pnav, bnav)
wdates('te_me_dates', te.index); w('te_me', te)
te = ept.compute_ewma_realised_tracking_error(pnav, prices['GLD'], ewma_span=26, freq='W-FRI', is_log_returns=True)
wdates('te_w_dates', te.index); w('te_w', te)
te = ept.compute_ewma_realised_tracking_error(pnav, bnav, ewma_span=12, freq='QE')
wdates('te_q_dates', te.index); w('te_q', te)
diffs = r.sub(r['SPY'], axis=0)
te, ir = ept.compute_te_ir_errors(diffs)
w('teir_te', te); w('teir_ir', ir)
tt, it = ept.compute_info_ratio_table({'a': diffs[['TLT', 'GLD']], 'b': diffs[['TLT', 'GLD']].iloc[1000:]})
w('irtab_te', tt); w('irtab_ir', it)

# ================================================================ ewm_covar_risk
wv = np.array([0.5, -0.8, 0.02, -0.01, 0.0])
vv = np.array([0.2, 0.15, 0.3, 0.1, 0.25])
w('limit', ecr.limit_weights_to_max_var_limit(wv, vv))
w('limit2', ecr.limit_weights_to_max_var_limit(wv, vv, max_var_limit_bp=np.array([100.0, 300., 5., 5., 5.]), annualization_factor=52.0))
w('pvol_def', ecr.compute_portfolio_vol(r, W), step=7)
w('pvol_opt', ecr.compute_portfolio_vol(r, W, span=30, mean_adj_type=MA.EWMA, annualize=True, is_return_vol=False, weight_lag=0), step=7)
w('pvol_opt2', ecr.compute_portfolio_vol(r, W, ewm_lambda=0.97, mean_adj_type=MA.EXPANDING, init_type=IT.X0,
                                         nan_backfill=NB.DEFLATED_FFILL, annualize=True, annualization_factor=12.0, weight_lag=3), step=7)
w('pvar_np', ecr.compute_portfolio_var_np(r.to_numpy(), W.to_numpy(), span=20, covar0=np.eye(n) * 1e-4), step=7)
w('evar_np', ecr._compute_ewm_var_np(r.fillna(0.0).to_numpy(), 0.9), step=7)
gd = pd.Series(['Eq', 'Bd', 'Cm', 'Bd', 'Eq'], index=cols)
v = ecr.compute_portfolio_correlated_var_by_groups(prices, W, group_data=gd)
w('cvar_g', v, step=7)
v = ecr.compute_portfolio_correlated_var_by_groups(prices, W, group_data=gd, group_order=['Eq', 'Cm'], total_column=None,
                                                   freq='W-WED', vol_span=10, mean_adj_type=MA.EWMA,
                                                   time_period=qis.TimePeriod('2018-01-01', '2023-06-30'))
wdates('cvar_w_dates', v.index); w('cvar_w', v)
w('cvar_nog', ecr.compute_portfolio_correlated_var_by_groups(prices, W), step=7)
iv, av = ecr.compute_portfolio_independent_var_by_ac(prices, W, group_data=gd)
w('ivar_i', iv, step=7); w('ivar_a', av, step=7)
iv, av = ecr.compute_portfolio_independent_var_by_ac(prices, W, group_data=gd, group_order=['Cm'], total_column='All',
                                                     freq='W-WED', vol_span=8, mean_adj_type=MA.EWMA,
                                                     time_period=qis.TimePeriod('2018-01-01', '2023-06-30'))
wdates('ivar_w_dates', iv.index); w('ivar_w_i', iv); w('ivar_w_a', av)
iv, av = ecr.compute_portfolio_independent_var_by_ac(prices, W, vol_span=None)
w('ivar_n_i', iv, step=7); w('ivar_n_a', av, step=7)

# ================================================================ factor model
x = r[['SPY', 'TLT']]
y = r[['GLD', 'HYG', 'EEM']]
m = efm.EwmLinearModel(x=x, y=y)
m.fit()
w('fit_def', np.stack([m.loadings[f].to_numpy() for f in m.loadings], axis=1), step=7)
m2 = efm.EwmLinearModel(x=x, y=y)
m2.fit(span=None, ewm_lambda=0.97, is_x_correlated=False, mean_adj_type=MA.EWMA, init_type=IT.MEAN, warmup_period=10)
w('fit_opt', np.stack([m2.loadings[f].to_numpy() for f in m2.loadings], axis=1), step=7)
w('load_at', m.get_loadings_at_date(pd.Timestamp('2020-06-15')))
Wm = W3.iloc[::21]
w('agg_exp', m.compute_agg_factor_exposures(Wm), step=7)
w('asset_betas', m.get_asset_factor_betas(asset='HYG'), step=7)
w('asset_attr', m.get_asset_factor_attribution(asset='EEM'), step=7)
fa, er = m.get_factor_alpha()
w('alpha1', fa, step=7); w('explained1', er, step=7)
fa, er = m.get_factor_alpha(lag=0, span=20)
w('alpha0', fa, step=7); w('explained0', er, step=7)
w('ewm_r2', m.get_model_ewm_r2(), step=7)
w('ewm_r2_b', m.get_model_ewm_r2(span=26, lag=1), step=7)
c, a = m.get_model_residuals_corrs()
w('res_corr', c); w('res_avg', a)
xt = ewm.compute_ewm_covar_tensor(x.to_numpy(), span=63) * 252.0
rows = np.arange(100, t, 63)
m.x_covars = {x.index[i]: pd.DataFrame(xt[i], index=x.columns, columns=x.columns) for i in rows}
res0, _ = m.get_factor_alpha(lag=0)
m.residual_vars = ewm.compute_ewm_vol(res0, span=63, apply_sqrt=False)
fr, fri, frc, pv = m.compute_factor_risk_contribution(Wm)
w('frc_ratios', fr); w('frc_idio', fri); w('frc', frc); w('frc_pv', pv)
d = m.compute_active_factor_risk(Wm, W3b.iloc[::21])
wdates('afr_dates', d['portfolio_exposures'].index)
for key in ['portfolio_exposures', 'benchmark_exposures', 'active_exposures', 'factor_marginal_risks',
            'factor_risk_contributions', 'factor_risk_contributions_rc']:
    w(f'afr_{key}', d[key])
betas_gld = pd.DataFrame({f: m.loadings[f]['GLD'] for f in m.loadings})
w('bap', fm.compute_benchmarks_beta_attribution_from_prices(prices['GLD'], prices[['SPY', 'TLT']], betas_gld), step=7)
w('bar', fm.compute_benchmarks_beta_attribution_from_returns(r['GLD'], r[['SPY', 'TLT']], betas_gld, total_name='Total'), step=7)
w('bar_nt', fm.compute_benchmarks_beta_attribution_from_returns(r['GLD'], r[['SPY', 'TLT']], betas_gld), step=7)
ip = prices[['GLD', 'HYG', 'EEM']]
bp = prices[['SPY', 'TLT']]
w('pbb_def', efm.compute_portfolio_ewm_benchmark_betas(ip, Wm, bp), step=7)
b = efm.compute_portfolio_ewm_benchmark_betas(ip, Wm, bp, freq_beta='W-WED', factor_beta_span=26, mean_adj_type=MA.NONE,
                                              time_period=qis.TimePeriod('2017-01-01', '2023-12-31'))
wdates('pbb_w_dates', b.index); w('pbb_w', b)
w('pba', efm.compute_portfolio_benchmark_ewm_beta_alpha_attribution(ip, Wm, bp, prices['GLD']), step=7)
em = efm.estimate_ewm_factor_model(ip, bp)
wdates('eefm_dates', em.y.index)
w('eefm', np.stack([em.loadings[f].to_numpy() for f in em.loadings], axis=1))
em = efm.estimate_ewm_factor_model(ip, bp, freq='ME', span=12, mean_adj_type=MA.EWMA)
w('eefm_me', np.stack([em.loadings[f].to_numpy() for f in em.loadings], axis=1))

# ================================================================ covariance_forecast
covs = qis.estimate_rolling_ewma_covar(prices, rebalancing_freq='ME')
model = RiskModel(covar=covs)
H = W.iloc[::21]
H2 = W3b.reindex(columns=cols).fillna(0.0).iloc[::21]
ends = H.index[25:]
origins = pd.Series(H.index[24:-1], index=ends)
fv = cf.forecast_portfolio_variances(model, {'p1': H, 'p2': H2}, origins, variance_scale=1.0 / 12.0)
wdates('fpv_ends', ends); wdates('fpv_origins', origins.to_numpy()); w('fpv', fv)
f1 = fv.to_numpy()
ii = np.arange(f1.shape[0])[:, None]
pp = np.arange(2)[None, :]
real = np.sqrt(f1) * 1.3 * np.sin(1.7 * ii + pp)
real[3, 0] = np.nan
f2 = f1 * (1.0 + 0.3 * np.cos(ii + pp))
f3 = f1.copy()
f3[5, 1] = np.nan
real_df = pd.DataFrame(real, index=ends, columns=['p1', 'p2'])
fdict = {'m1': pd.DataFrame(f1, index=ends, columns=['p1', 'p2']),
         'm2': pd.DataFrame(f2, index=ends, columns=['p1', 'p2']),
         'm3': pd.DataFrame(f3, index=ends, columns=['p1', 'p2'])}
cmp_ = cf.compare_covariance_forecasts(real_df, fdict, reference_model='m1', hac_lags=2)
obs = cmp_.observations
for col in ['standardised_return', 'q', 'qlike', 'delta_qlike']:
    w(f'cmp_obs_{col}', obs[col].to_numpy())
w('cmp_by_portfolio', cmp_.by_portfolio[['n_available', 'n_matched', 'bias', 'mean_q', 'mean_qlike', 'delta_qlike']])
w('cmp_by_date', cmp_.by_date[['n_matched', 'mean_q', 'mean_qlike', 'delta_qlike']])
w('cmp_summary', cmp_.summary[['n_dates', 'n_matched', 'mean_q', 'mean_qlike', 'delta_qlike', 'n_available',
                               'mean_bias', 'hac_se', 'ci_lower', 'ci_upper']])
print('ok')
