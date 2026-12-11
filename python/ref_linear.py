"""Reference values from qis.models.linear.corr_cov_matrix / auto_corr / pca / ra_returns and
qis.models.stats.rolling_stats for the Fortran test test_linear.f90. Each output is written to
data/ref/linear_<name>.txt as 'nrows ncols' followed by the rows; long time series are
subsampled at every `step`-th row (the step is part of the test), tensors are flattened."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis
import qis.models.linear.corr_cov_matrix as ccm
import qis.models.linear.auto_corr as ac
import qis.models.linear.pca as pca
import qis.models.linear.ra_returns as rar
import qis.models.stats.rolling_stats as rs
from qis.models.linear.ewm import NanBackfill as NB, InitType as IT, MeanAdjType as MA

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'ref')
os.makedirs(out, exist_ok=True)


def w(name, a, step=1):
    if isinstance(a, (pd.DataFrame, pd.Series)):
        a = a.to_numpy()
    a = np.asarray(a, dtype=float)
    if a.ndim == 0:
        a = a.reshape(1, 1)
    elif a.ndim == 1:
        a = a.reshape(-1, 1)
    elif a.ndim > 2:
        a = a.reshape(a.shape[0], -1)
    a = a[::step]
    with open(os.path.join(out, f'linear_{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else ('inf' if v > 0 else '-inf') if np.isinf(v)
                             else '%.16g' % v for v in row) + '\n')


def wdates(name, idx):
    d = (pd.DatetimeIndex(idx) - pd.Timestamp('1970-01-01')).days.to_numpy()
    w(name, d)


prices = pd.read_csv(os.path.join(here, '..', 'data', 'prices.csv'), index_col=0, parse_dates=True)
prices.index = pd.DatetimeIndex(prices.index, freq='B')
r = np.log(prices).diff()
rn = r.to_numpy()
n = rn.shape[1]

# ================================================================ corr_cov_matrix
def covars(name, d):
    wdates(f'{name}_dates', list(d.keys()))
    w(name, np.stack([v.to_numpy() for v in d.values()]))


covars('rcov_def', ccm.estimate_rolling_ewma_covar(prices))
covars('rcov_vn', ccm.estimate_rolling_ewma_covar(prices, is_apply_vol_normalised_returns=True))
covars('rcov_nodm', ccm.estimate_rolling_ewma_covar(prices, demean=False, apply_an_factor=False,
                                                    warmup_period=10, returns_freq='W-FRI',
                                                    rebalancing_freq='ME', span=26))
covars('rcov_tp', ccm.estimate_rolling_ewma_covar(
    prices, time_period=qis.TimePeriod('2017-03-01', '2022-06-30'), returns_freq='B',
    rebalancing_freq='QE', span=60, is_apply_vol_normalised_returns=True, warmup_period=40))

r1 = r.iloc[1:]
w('path_corr', ccm.compute_path_corr(r1.iloc[:, [0, 1, 2]].to_numpy(), r1.iloc[:, [1, 3, 0]].to_numpy()))
w('masked_cov', ccm.compute_masked_covar_corr(rn))
w('masked_cov_bias', ccm.compute_masked_covar_corr(rn, bias=True))
w('masked_corr', ccm.compute_masked_covar_corr(rn, is_covar=False))
rd = r.dropna().to_numpy()
w('full_cov', ccm.compute_masked_covar_corr(rd))
w('full_cov_bias', ccm.compute_masked_covar_corr(rd, bias=True))
w('full_corr', ccm.compute_masked_covar_corr(rd, is_covar=False))
piv = r1['SPY'].to_numpy()
w('pivot_norm', ccm.corr_to_pivot_row(piv, r1.to_numpy()))
w('pivot_raw', ccm.corr_to_pivot_row(piv, r1.to_numpy(), is_normalized=False))
vs = [(0.01, 0.01 * (k + 1)) for k in range(n)]
w('pivot_vs', ccm.corr_to_pivot_row(piv, r1.to_numpy(), vol_scalers=vs))
w('ecorr_full', ccm.compute_ewm_corr_df(r), step=7)
w('ecorr_top', ccm.compute_ewm_corr_df(r, corr_matrix_output=ccm.CorrMatrixOutput.TOP_ROW, span=20), step=7)
w('ecorr_sub', ccm.compute_ewm_corr_df(r, corr_matrix_output=ccm.CorrMatrixOutput.SUB_TOP, ewm_lambda=0.97), step=7)
iv = 1e-4 * (0.5 * np.eye(n) + 0.5)
w('ecorr_full_iv', ccm.compute_ewm_corr_df(r, init_value=iv), step=7)
w('ecorr_top_iv', ccm.compute_ewm_corr_df(r, corr_matrix_output=ccm.CorrMatrixOutput.TOP_ROW,
                                           init_value=iv, span=10), step=7)
w('ecorr_single', ccm.compute_ewm_corr_single(r[['SPY', 'TLT']], span=30), step=7)
w('regul_cov', ccm.matrix_regularization(ccm.compute_masked_covar_corr(rd) * 252.0))
w('regul_corr', ccm.matrix_regularization(ccm.compute_masked_covar_corr(rd, is_covar=False), cut=0.9))

# ================================================================ auto_corr
a, p = ac.estimate_acf_from_path(r['SPY'], nlags=10)
w('acf_spy', a); w('pacf_spy', p)
a, p = ac.estimate_acf_from_path(r['GLD'].to_numpy(), nlags=5)
w('acf_gld', a); w('pacf_gld', p)
t_, m_, s_ = ac.estimate_acf_from_paths(r, nlags=8)
w('pacfs', t_); w('pacfs_m', m_); w('pacfs_s', s_)
t_, m_, s_ = ac.estimate_acf_from_paths(rn, nlags=6, is_pacf=False)
w('acfs', t_); w('acfs_m', m_); w('acfs_s', s_)
w('lagged_corr', ac.compute_path_lagged_corr(r1['SPY'].to_numpy(), r1['TLT'].to_numpy(), num_lags=10))
w('lagged_corr_lags', ac.compute_path_lagged_corr_given_lags(r1['SPY'].to_numpy(), r1['HYG'].iloc[:-40].reindex(r1.index).fillna(0.0).to_numpy(), lags=(0, 1, 5, 10)))
w('path_autocorr', ac.compute_path_autocorr(r1.to_numpy(), num_lags=15))
w('autocorr_df', ac.compute_autocorr_df(r1[['SPY', 'TLT']], num_lags=5))
w('path_autocorr_lags', ac.compute_path_autocorr_given_lags(r1.to_numpy(), lags=(0, 2, 7)))
x = r.dropna()
x = (x - x.mean()).to_numpy()
for tag, kw in [('mean', {}), ('median', dict(aggregation_type='median')),
                ('lag2', dict(lag=2, is_normalize=False, ewm_lambda=0.9)),
                ('c0', dict(covar0=np.cov(x, rowvar=False)))]:
    tc, to = ac.compute_ewm_matrix_autocorr(x, **kw)
    w(f'mac_{tag}_d', tc, step=5); w(f'mac_{tag}_o', to, step=5)
d = ac.compute_ewm_matrix_autocorr_df(r)
w('macdf', d, step=5)
d = ac.compute_ewm_matrix_autocorr_df(r, aggregation_type='median', lag=3, mean_adj_type=MA.EXPANDING)
w('macdf_med', d, step=5)
for nb in [NB.FFILL, NB.DEFLATED_FFILL, NB.ZERO_FILL]:
    w(f'vac_{nb.value}', ac.compute_ewm_vector_autocorr(rn, span=20, nan_backfill=nb), step=5)
w('vac_var', ac.compute_ewm_vector_autocorr(rn, ewm_lambda=0.9, var_init_type=IT.VAR, lag=2), step=5)
w('vac_raw', ac.compute_ewm_vector_autocorr(rn, span=20, is_normalize=False), step=5)
w('vac_1d', ac.compute_ewm_vector_autocorr(r['GLD'].to_numpy(), span=20, nan_backfill=NB.DEFLATED_FFILL), step=5)
w('vacdf', ac.compute_ewm_vector_autocorr_df(r), step=5)
w('vacdf_var', ac.compute_ewm_vector_autocorr_df(r, span=15, lag=3, var_init_type=IT.VAR), step=5)
w('int_ac', ac.compute_autocorrelation_at_int_periods(r, span=30))
w('int_ac_lvl', ac.compute_autocorrelation_at_int_periods(prices, span=20, is_returns=False, demean=False))

# ================================================================ pca
corr = ccm.compute_masked_covar_corr(rd, is_covar=False)
cov = ccm.compute_masked_covar_corr(rd)
ev, evec = pca.apply_pca(corr)
w('pca_val', ev); w('pca_vec', evec)
ev, evec = pca.apply_pca(cov, eigen_signs=np.array([1.0, -1.0, 1.0, -1.0, 1.0]))
w('pca_val_s', ev); w('pca_vec_s', evec)
w('pca_r2', pca.compute_pca_r2(cov))
w('pca_r2_cum', pca.compute_pca_r2(corr, is_cumulative=True))
d4 = r.iloc[1:, :4]
pr = pca.compute_data_pca_r2(d4)
wdates('dpca_dates', pr.index); w('dpca', pr)
pr = pca.compute_data_pca_r2(d4, freq='QE', ewm_lambda=0.97, is_corr=False,
                             time_period=qis.TimePeriod('2016-01-01', '2023-12-31'))
wdates('dpca_q_dates', pr.index); w('dpca_q', pr)
w('eigen_pf', pca.compute_eigen_portfolio_weights(cov))

# ================================================================ ra_returns
ra, wt, vol = rar.compute_ra_returns(r, span=30)
w('ra_def', ra, step=7); w('ra_def_w', wt, step=7); w('ra_def_v', vol, step=7)
ra, wt, vol = rar.compute_ra_returns(r, ewm_lambda=np.array([0.9, 0.92, 0.94, 0.96, 0.98]), vol_target=0.01,
                                     mean_adj_type=MA.EWMA, weight_lag=2,
                                     is_log_returns_to_arithmetic=True, warmup_period=20)
w('ra_opt', ra, step=7); w('ra_opt_w', wt, step=7); w('ra_opt_v', vol, step=7)
w('lsf_def', rar.compute_ewm_long_short_filtered_ra_returns(r), step=7)
w('lsf_none', rar.compute_ewm_long_short_filtered_ra_returns(r, vol_span=None, short_span=None,
                                                             long_span=40, warmup_period=None), step=7)
sig = r / r.std()
w('map_norm', rar.map_signal_to_weight(sig, scale=0.5), step=7)
w('map_lap', rar.map_signal_to_weight(sig, signal_map_type=rar.SignalMapType.LaplaceCDF,
                                      scale=np.array([0.5, 1.0, 1.5, 2.0, 2.5]), loc=0.1), step=7)
w('map_exp', rar.map_signal_to_weight(sig, signal_map_type=rar.SignalMapType.ExpCDF), step=7)
w('map_exp_tail', rar.map_signal_to_weight(sig, signal_map_type=rar.SignalMapType.ExpCDF, loc=0.2,
                                           scale=np.array([0.5, 1.0, 1.5, 2.0, 2.5]), tail_level=1.5,
                                           slope_right=0.7, slope_left=0.4,
                                           tail_decay_right=0.5, tail_decay_left=1.0), step=7)
locdf = sig.rolling(20, min_periods=1).mean()
w('map_exp_locdf', rar.map_signal_to_weight(sig, signal_map_type=rar.SignalMapType.ExpCDF, loc=locdf,
                                            tail_decay_left=0.3), step=7)
w('roll_ra5', rar.compute_rolling_ra_returns(r, span=5), step=7)
w('roll_ra1', rar.compute_rolling_ra_returns(r, span=1, vol_target=0.02, weight_shift=0), step=7)
w('sum_roll10', rar.compute_sum_rolling_ra_returns(r, span=10), step=7)
w('sum_roll10_nn', rar.compute_sum_rolling_ra_returns(r, span=10, is_norm=False, is_log_returns_to_arithmetic=False), step=7)
s = rar.compute_sum_freq_ra_returns(r, freq='ME')
wdates('sum_me_dates', s.index); w('sum_me', s)
s = rar.compute_sum_freq_ra_returns(r, freq='QE', is_norm=False, span=20, warmup_period=10)
wdates('sum_qe_dates', s.index); w('sum_qe', s)
w('sum_b', rar.compute_sum_freq_ra_returns(r, freq='B'), step=7)
mom = rar.compute_ewm_ra_returns_momentum(r)
w('mom', mom, step=7)
w('mom_opt', rar.compute_ewm_ra_returns_momentum(r, momentum_lambda=0.95, vol_span=20, weight_shift=2), step=7)
rr, ind = rar.get_paired_rareturns_signals(r, mom)
wdates('paired_dates', rr.index); w('paired_r', rr); w('paired_s', ind)
rr, ind = rar.get_paired_rareturns_signals(r, mom, is_nonoverlapping=False, span=21, is_mean_adjust_returns=True)
w('paired2_r', rr, step=7); w('paired2_s', ind, step=7)
w('rt_roll', rar.compute_returns_transform(r), step=7)
w('rt_mom', rar.compute_returns_transform(r, returns_transform=rar.ReturnsTransform.EWMA_RETURNS_MOMENTUM), step=7)

# ================================================================ rolling_stats
w('rs_ret', rs.compute_rolling_returns(prices), step=7)
x_ = rs.compute_rolling_returns(prices, roll_freq='W-FRI', roll_periods=52)
wdates('rs_ret_w_dates', x_.index); w('rs_ret_w', x_)
w('rs_pa', rs.compute_rolling_pa_returns(prices), step=7)
w('rs_pa_fast', rs.compute_rolling_pa_returns(prices.iloc[:, :2], roll_periods=100), step=7)
w('rs_vol', rs.compute_rolling_vols(prices, roll_periods=60), step=7)
x_ = rs.compute_rolling_vols(prices, roll_freq='W-WED', roll_periods=26)
wdates('rs_vol_w_dates', x_.index); w('rs_vol_w', x_)
w('rs_ewma', rs.compute_ewma_vols(prices, roll_periods=60), step=7)
w('rs_sharpe', rs.compute_rolling_sharpes(prices, roll_periods=120), step=7)
lr = qis.to_returns(prices.iloc[:, :2], is_log_returns=True, drop_first=False)
w('rs_sharpe_all', rs.compute_sharpe(lr))
w('rs_skew', rs.compute_rolling_skew(prices, roll_periods=60), step=7)
w('rs_skew_cols', rs.compute_skew(qis.to_returns(prices, is_log_returns=True, drop_first=False)))
for st in rs.RollingPerfStat:
    ps, _ = rs.compute_rolling_perf_stat(prices, rolling_perf_stat=st, roll_periods=130)
    w(f'rps_{st.name}', ps, step=7)
print('ok')
