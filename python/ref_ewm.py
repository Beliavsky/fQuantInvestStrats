"""Reference values from qis.models.linear.ewm / ewm_convolution / ewm_winsor_outliers for the
Fortran tests test_ewm.f90 and test_ewm_winsor.f90. Each output is written to
data/ref/ewm_<name>.txt as 'nrows ncols' followed by the rows; tensors (t, n, n) are sampled
at every 10th date and flattened to (t/10, n*n) in C order."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis.models.linear.ewm as ewm
import qis.models.linear.ewm_convolution as ec
import qis.models.linear.ewm_winsor_outliers as ew
from qis.models.linear.ewm import NanBackfill as NB, InitType as IT, MeanAdjType as MA, CrossXyType as CX

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'ref')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.asarray(a, dtype=float)
    if a.ndim == 0:
        a = a.reshape(1, 1)
    elif a.ndim == 1:
        a = a.reshape(-1, 1)
    elif a.ndim > 2:  # tensors: every 10th date only, to keep the files small
        a = a[::10].reshape(-1, a.shape[1] * a.shape[2])
    with open(os.path.join(out, f'ewm_{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if not np.isfinite(v) else '%.12g' % v for v in row) + '\n')


prices = pd.read_csv(os.path.join(here, '..', 'data', 'prices.csv'), index_col=0, parse_dates=True)
prices.index = pd.DatetimeIndex(prices.index, freq='B')
r = np.log(prices).diff()
rn = r.to_numpy()
n = rn.shape[1]
w('returns', rn)

# ---------------------------------------------------------------- ewm_recursion
z = np.zeros(n)
for nb in NB:
    w(f'rec_{nb.value}', ewm.ewm_recursion(a=rn, init_value=z, ewm_lambda=0.9, nan_backfill=nb))
w('rec_nostart', ewm.ewm_recursion(a=rn, init_value=z + 0.001, ewm_lambda=0.9, is_start_from_first_nonan=False))
w('rec_nostart_nan', ewm.ewm_recursion(a=rn, init_value=z + 0.001, ewm_lambda=0.9,
                                       is_start_from_first_nonan=False, nan_backfill=NB.NAN_FILL))
w('rec_unitvol', ewm.ewm_recursion(a=rn, init_value=z, span=20.0, is_unit_vol_scaling=True))
w('rec_1d', ewm.ewm_recursion(a=rn[:, 3].copy(), init_value=0.0, span=20.0, nan_backfill=NB.NAN_FILL))
w('rec_span_vec', ewm.ewm_recursion(a=rn, init_value=z, span=np.array([5.0, 10.0, 20.0, 40.0, 80.0])))

# ---------------------------------------------------------------- compute_ewm
for it in [IT.ZERO, IT.X0, IT.MEAN]:
    w(f'ewm_init_{it.value}', ewm.compute_ewm(r, span=30, init_type=it))
for nb in NB:
    w(f'ewm_nb_{nb.value}', ewm.compute_ewm(r, ewm_lambda=0.95, nan_backfill=nb))
w('ewm_lam_vec', ewm.compute_ewm(r, ewm_lambda=np.array([0.8, 0.85, 0.9, 0.95, 0.97])))
w('ewm_init_value', ewm.compute_ewm(r, ewm_lambda=0.9, init_value=0.01))
w('ewm_unitvol', ewm.compute_ewm(r, span=10, is_unit_vol_scaling=True, init_type=IT.ZERO))
w('ewm_1d', ewm.compute_ewm(r['EEM'], span=15))

# ---------------------------------------------------------------- compute_ewm_vol
w('vol_default', ewm.compute_ewm_vol(r))
for ma in MA:
    w(f'vol_ma_{ma.value}', ewm.compute_ewm_vol(r, span=40, mean_adj_type=ma))
for it in IT:
    w(f'vol_init_{it.value}', ewm.compute_ewm_vol(r, span=40, init_type=it))
w('vol_ma_ewma_var', ewm.compute_ewm_vol(r, span=40, mean_adj_type=MA.EWMA, init_type=IT.VAR))
for nb in NB:
    w(f'vol_nb_{nb.value}', ewm.compute_ewm_vol(r, ewm_lambda=0.97, nan_backfill=nb))
w('vol_var_ann', ewm.compute_ewm_vol(r, apply_sqrt=False, annualization_factor=252.0))
w('vol_ann_infer', ewm.compute_ewm_vol(r, annualize=True))
w('vol_floor', ewm.compute_ewm_vol(r, span=20, vol_floor_quantile=0.16, vol_floor_quantile_roll_period=260))
w('vol_floor_default', ewm.compute_ewm_vol(r, span=20, vol_floor_quantile=0.3))
w('vol_warmup', ewm.compute_ewm_vol(r, span=20, warmup_period=30))
w('vol_init_value', ewm.compute_ewm_vol(r, span=20, init_value=np.full(n, 1e-4)))
w('vol_1d', ewm.compute_ewm_vol(r['GLD'], span=20, mean_adj_type=MA.EXPANDING))

# ---------------------------------------------------------------- Newey-West vol
for nl in [0, 2, 5]:
    v, ratio = ewm.compute_ewm_newey_west_vol(r, num_lags=nl, span=30)
    w(f'nw_{nl}', v); w(f'nw_ratio_{nl}', ratio)
for nb in NB:
    v, ratio = ewm.compute_ewm_newey_west_vol(r, num_lags=3, ewm_lambda=0.95, nan_backfill=nb)
    w(f'nw_nb_{nb.value}', v); w(f'nw_ratio_nb_{nb.value}', ratio)
v, ratio = ewm.compute_ewm_newey_west_vol(r, num_lags=2, span=30, mean_adj_type=MA.EWMA,
                                          init_type=IT.ZERO, apply_sqrt=False, annualization_factor=252.0,
                                          warmup_period=10)
w('nw_misc', v); w('nw_ratio_misc', ratio)

# ---------------------------------------------------------------- roll mean
for ma in MA:
    w(f'roll_mean_{ma.value}', ewm.compute_roll_mean(r, mean_adj_type=ma, span=25))
for it in [IT.ZERO, IT.X0, IT.MEAN]:
    w(f'mean_adj_{it.value}', ewm.compute_rolling_mean_adj(r, mean_adj_type=MA.EWMA, span=25, init_type=it))
w('mean_adj_exp', ewm.compute_rolling_mean_adj(r, mean_adj_type=MA.EXPANDING))

# ---------------------------------------------------------------- cross xy
x_s = r['SPY']
for cx in CX:
    w(f'cross_{cx.value}', ewm.compute_ewm_cross_xy(x_s, r, span=40, cross_xy_type=cx))
w('cross_corr_ma', ewm.compute_ewm_cross_xy(x_s, r, span=40, cross_xy_type=CX.CORR, mean_adj_type=MA.EWMA,
                                            init_type=IT.X0, var_init_type=IT.ZERO, warmup_period=20))
w('cross_beta_var', ewm.compute_ewm_cross_xy(x_s, r, span=40, cross_xy_type=CX.BETA, init_type=IT.VAR,
                                             var_init_type=IT.VAR, nan_backfill=NB.DEFLATED_FFILL))
w('cross_beta_mean', ewm.compute_ewm_cross_xy(x_s, r, span=40, cross_xy_type=CX.BETA, init_type=IT.MEAN,
                                              var_init_type=IT.MEAN, mean_adj_type=MA.INSAMPLE,
                                              nan_backfill=NB.NAN_FILL))
x_df = r.iloc[:, [1, 0, 0, 2, 1]]
x_df.columns = r.columns
w('cross_df', ewm.compute_ewm_cross_xy(x_df, r, ewm_lambda=0.9, cross_xy_type=CX.CORR,
                                       mean_adj_type=MA.EXPANDING))
w('cross_np', ewm.compute_ewm_cross_xy(x_df.to_numpy(), rn, ewm_lambda=0.9, cross_xy_type=CX.BETA,
                                       nan_backfill=NB.ZERO_FILL))

# ---------------------------------------------------------------- long/short
w('ls_default', ewm.compute_ewm_long_short_filter(r))
w('ls_long_only', ewm.compute_ewm_long_short_filter(r, long_span=30, short_span=None, warmup_period=None))
w('ls_vec', ewm.compute_ewm_long_short_filter(r, long_span=np.array([20., 30., 40., 50., 60.]),
                                              short_span=np.array([2., 3., 4., 5., 6.]), warmup_period=5))

# ---------------------------------------------------------------- covariance
for nb in NB:
    w(f'covar_nb_{nb.value}', ewm.compute_ewm_covar(rn, ewm_lambda=0.97, nan_backfill=nb))
covar0 = 1e-4 * np.eye(n)
w('covar_corr', ewm.compute_ewm_covar(rn, span=60, is_corr=True, covar0=covar0))
w('covar_cross', ewm.compute_ewm_covar(rn, b=x_df.to_numpy(), span=60))
w('covar_1d', ewm.compute_ewm_covar(rn[100], span=60, covar0=covar0))
for nl in [0, 2, 3]:
    w(f'covar_nw_{nl}', ewm.compute_ewm_covar_newey_west(rn, num_lags=nl, span=60))
w('covar_nw_corr', ewm.compute_ewm_covar_newey_west(rn, num_lags=2, ewm_lambda=0.97, is_corr=True,
                                                    nan_backfill=NB.FFILL))
for nb in NB:
    w(f'tensor_nb_{nb.value}', ewm.compute_ewm_covar_tensor(rn, ewm_lambda=0.95, nan_backfill=nb))
w('tensor_corr', ewm.compute_ewm_covar_tensor(rn, span=30, is_corr=True, covar0=covar0))
w('corr_top_row', ewm._compute_ewm_corr_top_row(rn, span=30))
w('corr_pairs', ewm._compute_ewm_corr_pairs(rn, ewm_lambda=0.95))
for tag, kw in [('def', {}), ('corr', dict(is_corr=True)), ('nanfill', dict(nan_backfill=NB.NAN_FILL)),
                ('ffill', dict(nan_backfill=NB.FFILL, covar0=covar0))]:
    c, cn, vol = ewm.compute_ewm_covar_tensor_vol_norm_returns(rn, span=40, **kw)
    w(f'vn_covar_{tag}', c); w(f'vn_norm_{tag}', cn); w(f'vn_vol_{tag}', vol)

# ---------------------------------------------------------------- betas
xf = rn[:, :2].copy()
for tag, kw in [('def', {}), ('uncorr', dict(is_x_correlated=False)),
                ('nanfill', dict(nan_backfill=NB.NAN_FILL)), ('defl', dict(nan_backfill=NB.DEFLATED_FFILL, warmup_period=5))]:
    w(f'beta_tensor_{tag}', ewm.compute_ewm_xy_beta_tensor(x=xf, y=rn, span=60, **kw))
w('beta_tensor_1d', ewm.compute_ewm_xy_beta_tensor(x=rn[:, 0].copy(), y=rn, ewm_lambda=0.97))
w('one_factor_betas', ewm.compute_one_factor_ewm_betas(x=r['SPY'], y=r, span=60))
w('one_factor_betas_zf', ewm.compute_one_factor_ewm_betas(x=r['EEM'], y=r, span=60,
                                                         nan_backfill=NB.ZERO_FILL, warmup_period=3))

# ---------------------------------------------------------------- beta alpha forecast
y4 = r[['TLT', 'GLD', 'HYG', 'EEM']]
cases = {'def': {}, 'ma': dict(mean_adj_type=MA.EWMA), 'zero': dict(init_type=IT.ZERO),
         'prior': dict(beta_init_value=np.array([0.5, -0.2, 1.0, 2.0])), 'ann': dict(annualize=True),
         'var': dict(init_type=IT.VAR, nan_backfill=NB.DEFLATED_FFILL, mean_adj_type=MA.EXPANDING),
         'prior_s': dict(beta_init_value=1.0, nan_backfill=NB.NAN_FILL)}
for tag, kw in cases.items():
    res = ewm.compute_ewm_beta_alpha_forecast(x_data=r['SPY'], y_data=y4, span=40, **kw)
    for name, df in zip(['beta', 'alpha', 'pred', 'xvar', 'rvar', 'r2'], res):
        w(f'ba_{tag}_{name}', df)
xdf = r[['SPY', 'SPY', 'TLT', 'SPY']]
xdf.columns = y4.columns
res = ewm.compute_ewm_beta_alpha_forecast(x_data=xdf, y_data=y4, ewm_lambda=0.95)
for name, df in zip(['beta', 'alpha', 'pred', 'xvar', 'rvar', 'r2'], res):
    w(f'ba_df_{name}', df)

pred = 0.5 * r.shift(1)
for tag, kw in [('def', {}), ('nb', dict(span=30, nan_backfill=NB.DEFLATED_FFILL))]:
    a, r2 = ewm.compute_ewm_alpha_r2_given_prediction(r, pred, **kw)
    w(f'ar2_{tag}_alpha', a); w(f'ar2_{tag}_r2', r2)

# ---------------------------------------------------------------- sharpe
for nt in [0, 1, 2]:
    w(f'sharpe_{nt}', ewm.compute_ewm_sharpe(r, span=130, norm_type=nt))
w('sharpe_prior', ewm.compute_ewm_sharpe(r, norm_type=2, initial_sharpes=np.array([0.5, 0.2, 0.3, 0.4, 0.1])))
w('sharpe_px_qe', ewm.compute_ewm_sharpe_from_prices(prices))
w('sharpe_px_me', ewm.compute_ewm_sharpe_from_prices(prices, freq='ME', span=24, norm_type=1))

# ---------------------------------------------------------------- std1 norm, asymmetric vol, trend slope
w('std1_def', ewm.compute_ewm_std1_norm(r, span=60))
w('std1_nodemean', ewm.compute_ewm_std1_norm(r, span=60, is_demean=False, is_nans_to_zero=False))
w('std1_exp', ewm.compute_ewm_std1_norm(r, span=60, mean_adj_type=MA.EXPANDING, is_nans_to_zero=False))
m, p = ewm.ewm_vol_assymetric(r, ewm_lambda=0.94, annualization_factor=252.0)
w('asym_m', m); w('asym_p', p)
m, p = ewm.ewm_vol_assymetric(r['SPY'], ewm_lambda=0.9)
w('asym_m_1d', m); w('asym_p_1d', p)
lp = np.log(prices)
w('slope_def', ewm.compute_ewm_trend_slope(lp))
w('slope_13', ewm.compute_ewm_trend_slope(lp, span=12, min_periods=13))
w('slope_1d', ewm.compute_ewm_trend_slope(lp['GLD'].to_numpy(), span=30.5, min_periods=3))

# ---------------------------------------------------------------- ewm_convolution
signals = r.rolling(20).mean()
conv = {'auto_me': dict(freq='ME'),
        'auto_qe_ra': dict(freq='QE', is_ra_returns=True),
        'sig_corr': dict(freq='ME', signals=signals, convolution_type=ec.ConvolutionType.SIGNAL_CORR),
        'sig_beta_mean': dict(freq='ME', signals=signals, convolution_type=ec.ConvolutionType.SIGNAL_BETA,
                              signal_agg_type=ec.SignalAggType.MEAN),
        'auto_smooth': dict(freq='QE', estimates_smoothing_lambda=0.9, mean_adj_type=MA.EWMA,
                            var_init_type=IT.X0),
        'auto_ye': dict(freq='YE')}
for tag, kw in conv.items():
    w(f'conv_{tag}', ec.ewm_xy_convolution(returns=r, **kw))

# ---------------------------------------------------------------- winsor / outliers
P = ew.OutlierPolicyTypes
for tag, pol in [('hard', P.HARD_CEIL_POLICY.value), ('soft', P.SOFT_RANGE_CEIL_POLICY.value),
                 ('softlog', P.SOFT_POSITIVE_LOG_POLICY.value)]:
    w(f'filt_{tag}', ew.filter_outliers(prices, pol))
pol = ew.OutlierPolicy(abs_ceil=0.03, std_abs_ceil=3.0, std_abs_floor=-3.0, std_ewm_ceil=1.5,
                       std_ewm_floor=-1.5, ewm_lambda=0.9, nan_replacement_type=ew.ReplacementType.EWMA_MEAN)
w('filt_ret_ewma', ew.filter_outliers(r, pol))
pol = ew.OutlierPolicy(abs_floor=-0.02, std_ewm_ceil=2.0, ewm_lambda=0.97)
w('filt_ret_nan', ew.filter_outliers(r, pol))
w('score_of_move', np.array([ew.score_of_move(10.0), ew.score_of_move(3.0, 0.9)]))
for rt in ew.ReplacementType:
    w(f'wins_{rt.value}', ew.ewm_insample_winsorising(r, ewm_lambda=0.9, quantile_cut=0.05, nan_replacement_type=rt))
w('wins_default', ew.ewm_insample_winsorising(r))
em, sc = ew.compute_ewm_score(rn)
w('score_mean', em); w('score', sc)
em, sc = ew.compute_ewm_score(rn, ewm_lambda=0.9, is_clip=False)
w('score_noclip', sc)
for tag, kw in [('def', dict(init_value=np.zeros(n), score_threshold=3.0)),
                ('lam', dict(init_value=np.full(n, 0.001), init_var=np.full(n, 1e-4), span=None, ewm_lambda=0.9,
                             score_threshold=2.5)),
                ('nostart', dict(init_value=np.zeros(n), init_var=np.full(n, 1e-4), is_start_from_first_nonan=False))]:
    ca, e1, e2, sc = ew.ewm_winsdor_markovian_score(rn, **kw)
    w(f'mk_{tag}_clean', ca); w(f'mk_{tag}_ewm', e1); w(f'mk_{tag}_ewm2', e2); w(f'mk_{tag}_score', sc)
print('done')
