! compares qis_corr_cov_matrix, qis_auto_corr, qis_pca, qis_ra_returns and qis_rolling_stats with
! reference output of the Python qis package written by python/ref_linear.py
! (data/ref/linear_*.txt)
program test_linear
use qis_kinds, only: dp, nan, is_nan
use qis_dates, only: ymd_to_date
use qis_timeseries, only: tseries, read_csv, ts_new
use qis_ewm, only: NAN_FFILL, NAN_DEFLATED_FFILL, NAN_ZERO_FILL, INIT_VAR, MEAN_ADJ_EWMA, &
   MEAN_ADJ_EXPANDING
use qis_returns, only: to_returns
use qis_corr_cov_matrix
use qis_auto_corr
use qis_pca
use qis_ra_returns
use qis_rolling_stats
use test_utils
implicit none
type(tseries) :: px, ts
real(dp), allocatable :: r(:, :), r1(:, :), rd(:, :), x(:, :), cv(:, :, :), a1(:), a2(:), &
   tc(:), to(:), m(:, :), iv(:, :), cov(:, :), corr(:, :), ev(:), evec(:, :), ra(:, :), &
   wt(:, :), vol(:, :), sig(:, :), locdf(:, :), mom(:, :), rr(:, :), ind(:, :), sm(:), sd(:), &
   vsc(:, :)
integer, allocatable :: dts(:), rows(:)
integer :: nt, n, i, j, k
logical, allocatable :: keep(:)
character(len=16), parameter :: rps_names(6) = [character(len=16) :: 'TOTAL_RETURNS', &
   'PA_RETURNS', 'VOL', 'SHARPE', 'SKEW', 'EWMA_VOL']

px = read_csv('data/prices.csv')
nt = size(px%x, 1)
n = size(px%x, 2)
allocate (r(nt, n))
r(1, :) = nan()
r(2:, :) = log(px%x(2:, :)) - log(px%x(1:nt - 1, :))
r1 = r(2:, :)
keep = [(.not. any(is_nan(r(i, :))), i=1, nt)]
allocate (rd(count(keep), n))
do j = 1, n
   rd(:, j) = pack(r(:, j), keep)
end do

! ================================================================ corr_cov_matrix
call estimate_rolling_ewma_covar(px, dts, cv)
call cmp_dates('rcov_def_dates', dts)
call cmp3('rcov_def', cv)
call estimate_rolling_ewma_covar(px, dts, cv, is_apply_vol_normalised_returns=.true.)
call cmp_dates('rcov_vn_dates', dts)
call cmp3('rcov_vn', cv)
call estimate_rolling_ewma_covar(px, dts, cv, demean=.false., apply_an_factor=.false., &
   warmup_period=10, returns_freq='W-FRI', rebalancing_freq='ME', span=26.0_dp)
call cmp_dates('rcov_nodm_dates', dts)
call cmp3('rcov_nodm', cv)
call estimate_rolling_ewma_covar(px, dts, cv, start_date=ymd_to_date(2017, 3, 1), &
   end_date=ymd_to_date(2022, 6, 30), returns_freq='B', rebalancing_freq='QE', span=60.0_dp, &
   is_apply_vol_normalised_returns=.true., warmup_period=40)
call cmp_dates('rcov_tp_dates', dts)
call cmp3('rcov_tp', cv)

call cmp1('path_corr', compute_path_corr(r1(:, [1, 2, 3]), r1(:, [2, 4, 1])))
call cmp('masked_cov', compute_masked_covar_corr(r))
call cmp('masked_cov_bias', compute_masked_covar_corr(r, bias=.true.))
call cmp('masked_corr', compute_masked_covar_corr(r, is_covar=.false.))
call cmp('full_cov', compute_masked_covar_corr(rd))
call cmp('full_cov_bias', compute_masked_covar_corr(rd, bias=.true.))
call cmp('full_corr', compute_masked_covar_corr(rd, is_covar=.false.))
call cmp1('pivot_norm', corr_to_pivot_row(r1(:, 1), r1))
call cmp1('pivot_raw', corr_to_pivot_row(r1(:, 1), r1, is_normalized=.false.))
allocate (vsc(n, 2))
vsc(:, 1) = 0.01_dp
vsc(:, 2) = [(0.01_dp*k, k=1, n)]
call cmp1('pivot_vs', corr_to_pivot_row(r1(:, 1), r1, vol_scalers=vsc))
call cmp('ecorr_full', compute_ewm_corr_df(r), 7)
call cmp('ecorr_top', compute_ewm_corr_df(r, CORR_TOP_ROW, span=20.0_dp), 7)
call cmp('ecorr_sub', compute_ewm_corr_df(r, CORR_SUB_TOP, ewm_lambda=0.97_dp), 7)
allocate (iv(n, n))
iv = 0.5e-4_dp
do k = 1, n
   iv(k, k) = 1.0e-4_dp
end do
call cmp('ecorr_full_iv', compute_ewm_corr_df(r, init_value=iv), 7)
call cmp('ecorr_top_iv', compute_ewm_corr_df(r, CORR_TOP_ROW, init_value=iv, span=10.0_dp), 7)
call cmp1('ecorr_single', compute_ewm_corr_single(r(:, 1:2), span=30.0_dp), 7)
call cmp('regul_cov', matrix_regularization(252.0_dp*compute_masked_covar_corr(rd)))
call cmp('regul_corr', matrix_regularization(compute_masked_covar_corr(rd, is_covar=.false.), &
   cut=0.9_dp))

! ================================================================ auto_corr
call estimate_acf_from_path(r(:, 1), a1, a2, nlags=10)
call cmp1('acf_spy', a1)
call cmp1('pacf_spy', a2)
call estimate_acf_from_path(r(:, 3), a1, a2, nlags=5)
call cmp1('acf_gld', a1)
call cmp1('pacf_gld', a2)
call estimate_acf_from_paths(r, m, sm, sd, nlags=8)
call cmp('pacfs', m)
call cmp1('pacfs_m', sm)
call cmp1('pacfs_s', sd)
call estimate_acf_from_paths(r, m, sm, sd, nlags=6, is_pacf=.false.)
call cmp('acfs', m)
call cmp1('acfs_m', sm)
call cmp1('acfs_s', sd)
call cmp1('lagged_corr', compute_path_lagged_corr(r1(:, 1), r1(:, 2), num_lags=10))
a2 = r1(:, 4)
a2(nt - 40:) = 0.0_dp
call cmp1('lagged_corr_lags', compute_path_lagged_corr_given_lags(r1(:, 1), a2, lags=[0, 1, 5, 10]))
call cmp('path_autocorr', compute_path_autocorr(r1, num_lags=15))
call cmp('autocorr_df', compute_autocorr_df(r1(:, 1:2), num_lags=5))
call cmp('path_autocorr_lags', compute_path_autocorr_given_lags(r1, lags=[0, 2, 7]))
x = rd
do j = 1, n
   x(:, j) = x(:, j) - sum(x(:, j))/size(x, 1)
end do
allocate (tc(size(x, 1)), to(size(x, 1)))
call compute_ewm_matrix_autocorr(x, tc, to)
call cmp1('mac_mean_d', tc, 5)
call cmp1('mac_mean_o', to, 5)
call compute_ewm_matrix_autocorr(x, tc, to, aggregation_type=AGG_MEDIAN)
call cmp1('mac_median_d', tc, 5)
call cmp1('mac_median_o', to, 5)
call compute_ewm_matrix_autocorr(x, tc, to, lag=2, is_normalize=.false., ewm_lambda=0.9_dp)
call cmp1('mac_lag2_d', tc, 5)
call cmp1('mac_lag2_o', to, 5)
call compute_ewm_matrix_autocorr(x, tc, to, covar0=compute_masked_covar_corr(x))
call cmp1('mac_c0_d', tc, 5)
call cmp1('mac_c0_o', to, 5)
call compute_ewm_matrix_autocorr_df(r, rows, tc, to)
call cmp('macdf', reshape([tc, to], [size(tc), 2]), 5)
call compute_ewm_matrix_autocorr_df(r, rows, tc, to, aggregation_type=AGG_MEDIAN, lag=3, &
   mean_adj_type=MEAN_ADJ_EXPANDING)
call cmp('macdf_med', reshape([tc, to], [size(tc), 2]), 5)
call cmp('vac_1', compute_ewm_vector_autocorr(r, span=20.0_dp, nan_backfill=NAN_FFILL), 5)
call cmp('vac_2', compute_ewm_vector_autocorr(r, span=20.0_dp, nan_backfill=NAN_DEFLATED_FFILL), 5)
call cmp('vac_3', compute_ewm_vector_autocorr(r, span=20.0_dp, nan_backfill=NAN_ZERO_FILL), 5)
call cmp('vac_var', compute_ewm_vector_autocorr(r, ewm_lambda=0.9_dp, var_init_type=INIT_VAR, lag=2), 5)
call cmp('vac_raw', compute_ewm_vector_autocorr(r, span=20.0_dp, is_normalize=.false.), 5)
call cmp('vac_1d', compute_ewm_vector_autocorr(r(:, 3), span=20.0_dp, &
   nan_backfill=NAN_DEFLATED_FFILL), 5)
call cmp('vacdf', compute_ewm_vector_autocorr_df(r), 5)
call cmp('vacdf_var', compute_ewm_vector_autocorr_df(r, span=15.0_dp, lag=3, var_init_type=INIT_VAR), 5)
call cmp1('int_ac', compute_autocorrelation_at_int_periods(r, span=30))
call cmp1('int_ac_lvl', compute_autocorrelation_at_int_periods(px%x, span=20, is_returns=.false., &
   demean=.false.))

! ================================================================ pca
corr = compute_masked_covar_corr(rd, is_covar=.false.)
cov = compute_masked_covar_corr(rd)
allocate (ev(n), evec(n, n))
call apply_pca(corr, ev, evec)
call cmp1('pca_val', ev)
call cmp('pca_vec', evec)
call apply_pca(cov, ev, evec, eigen_signs=[1.0_dp, -1.0_dp, 1.0_dp, -1.0_dp, 1.0_dp])
call cmp1('pca_val_s', ev)
call cmp('pca_vec_s', evec)
call cmp1('pca_r2', compute_pca_r2(cov))
call cmp1('pca_r2_cum', compute_pca_r2(corr, is_cumulative=.true.))
call compute_data_pca_r2(px%dates(2:), r1(:, 1:4), dts, m)
call cmp_dates('dpca_dates', dts)
call cmp('dpca', m)
call compute_data_pca_r2(px%dates(2:), r1(:, 1:4), dts, m, freq='QE', ewm_lambda=0.97_dp, &
   is_corr=.false., start_date=ymd_to_date(2016, 1, 1), end_date=ymd_to_date(2023, 12, 31))
call cmp_dates('dpca_q_dates', dts)
call cmp('dpca_q', m)
call cmp('eigen_pf', compute_eigen_portfolio_weights(cov))

! ================================================================ ra_returns
allocate (ra(nt, n), wt(nt, n), vol(nt, n))
call compute_ra_returns(r, ra, wt, vol, span=30.0_dp)
call cmp('ra_def', ra, 7)
call cmp('ra_def_w', wt, 7)
call cmp('ra_def_v', vol, 7)
call compute_ra_returns(r, ra, wt, vol, ewm_lambdas=[0.9_dp, 0.92_dp, 0.94_dp, 0.96_dp, 0.98_dp], &
   vol_target=0.01_dp, mean_adj_type=MEAN_ADJ_EWMA, weight_lag=2, &
   is_log_returns_to_arithmetic=.true., warmup_period=20)
call cmp('ra_opt', ra, 7)
call cmp('ra_opt_w', wt, 7)
call cmp('ra_opt_v', vol, 7)
call cmp('lsf_def', compute_ewm_long_short_filtered_ra_returns(r), 7)
call cmp('lsf_none', compute_ewm_long_short_filtered_ra_returns(r, vol_span=0.0_dp, &
   short_span=0.0_dp, long_span=40.0_dp, warmup_period=0), 7)
allocate (sig(nt, n))
do j = 1, n
   sig(:, j) = r(:, j)/nanstd1(r(:, j))
end do
call cmp('map_norm', map_signal_to_weight(sig, scale=[0.5_dp]), 7)
call cmp('map_lap', map_signal_to_weight(sig, SIGNAL_LAPLACE_CDF, &
   scale=[0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp, 2.5_dp], loc=0.1_dp), 7)
call cmp('map_exp', map_signal_to_weight(sig, SIGNAL_EXP_CDF), 7)
call cmp('map_exp_tail', map_signal_to_weight(sig, SIGNAL_EXP_CDF, loc=0.2_dp, &
   scale=[0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp, 2.5_dp], tail_level=[1.5_dp], slope_right=[0.7_dp], &
   slope_left=[0.4_dp], tail_decay_right=[0.5_dp], tail_decay_left=[1.0_dp]), 7)
allocate (locdf(nt, n))
do j = 1, n
   do i = 1, nt
      locdf(i, j) = nanmean1(sig(max(1, i - 19):i, j))
   end do
end do
call cmp('map_exp_locdf', map_signal_to_weight(sig, SIGNAL_EXP_CDF, loc_df=locdf, &
   tail_decay_left=[0.3_dp]), 7)
call cmp('roll_ra5', compute_rolling_ra_returns(r, span=5), 7)
call cmp('roll_ra1', compute_rolling_ra_returns(r, span=1, vol_target=0.02_dp, weight_shift=0), 7)
call cmp('sum_roll10', compute_sum_rolling_ra_returns(r, span=10), 7)
call cmp('sum_roll10_nn', compute_sum_rolling_ra_returns(r, span=10, is_norm=.false., &
   is_log_returns_to_arithmetic=.false.), 7)
call compute_sum_freq_ra_returns(px%dates, r, dts, m, freq='ME')
call cmp_dates('sum_me_dates', dts)
call cmp('sum_me', m)
call compute_sum_freq_ra_returns(px%dates, r, dts, m, freq='QE', is_norm=.false., span=20.0_dp, &
   warmup_period=10)
call cmp_dates('sum_qe_dates', dts)
call cmp('sum_qe', m)
call compute_sum_freq_ra_returns(px%dates, r, dts, m, freq='B')
call cmp('sum_b', m, 7)
mom = compute_ewm_ra_returns_momentum(r)
call cmp('mom', mom, 7)
call cmp('mom_opt', compute_ewm_ra_returns_momentum(r, momentum_lambda=0.95_dp, vol_span=20.0_dp, &
   weight_shift=2), 7)
call get_paired_rareturns_signals(px%dates, r, mom, dts, rr, ind)
call cmp_dates('paired_dates', dts)
call cmp('paired_r', rr)
call cmp('paired_s', ind)
call get_paired_rareturns_signals(px%dates, r, mom, dts, rr, ind, is_nonoverlapping=.false., &
   span=21, is_mean_adjust_returns=.true.)
call cmp('paired2_r', rr, 7)
call cmp('paired2_s', ind, 7)
call cmp('rt_roll', compute_returns_transform(r), 7)
call cmp('rt_mom', compute_returns_transform(r, returns_transform=EWMA_RETURNS_MOMENTUM), 7)

! ================================================================ rolling_stats
ts = compute_rolling_returns(px)
call cmp('rs_ret', ts%x, 7)
ts = compute_rolling_returns(px, roll_freq='W-FRI', roll_periods=52)
call cmp_dates('rs_ret_w_dates', ts%dates)
call cmp('rs_ret_w', ts%x)
ts = compute_rolling_pa_returns(px)
call cmp('rs_pa', ts%x, 7)
ts = compute_rolling_pa_returns(ts_new(px%dates, px%x(:, 1:2)), roll_periods=100)
call cmp('rs_pa_fast', ts%x, 7)
ts = compute_rolling_vols(px, roll_periods=60)
call cmp('rs_vol', ts%x, 7)
ts = compute_rolling_vols(px, roll_freq='W-WED', roll_periods=26)
call cmp_dates('rs_vol_w_dates', ts%dates)
call cmp('rs_vol_w', ts%x)
ts = compute_ewma_vols(px, roll_periods=60)
call cmp('rs_ewma', ts%x, 7)
ts = compute_rolling_sharpes(px, roll_periods=120)
call cmp('rs_sharpe', ts%x, 7)
ts = to_returns(ts_new(px%dates, px%x(:, 1:2)), is_log_returns=.true.)
call cmp1('rs_sharpe_all', [compute_sharpe(ts%x, dates=ts%dates)])
ts = compute_rolling_skew(px, roll_periods=60)
call cmp('rs_skew', ts%x, 7)
ts = to_returns(px, is_log_returns=.true.)
call cmp1('rs_skew_cols', compute_skew(ts%x))
do k = 1, 6
   ts = compute_rolling_perf_stat(px, rolling_perf_stat=k, roll_periods=130)
   call cmp('rps_'//trim(rps_names(k)), ts%x, 7)
end do

call report('test_linear')

contains

real(dp) function nanstd1(v)
! pandas std (ddof=1) of the non-missing values
real(dp), intent(in) :: v(:)
real(dp) :: mu
integer :: c
c = count(.not. is_nan(v))
mu = sum(v, mask=.not. is_nan(v))/c
nanstd1 = sqrt(sum((v - mu)**2, mask=.not. is_nan(v))/(c - 1))
end function nanstd1

real(dp) function nanmean1(v)
real(dp), intent(in) :: v(:)
integer :: c
c = count(.not. is_nan(v))
if (c == 0) then
   nanmean1 = nan()
else
   nanmean1 = sum(v, mask=.not. is_nan(v))/c
end if
end function nanmean1

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=16) :: buf
write (buf, "(i0)") i
s = trim(buf)
end function itoa

function load(name) result(a)
! read data/ref/linear_<name>.txt: 'nrows ncols' then the rows
character(len=*), intent(in) :: name
real(dp), allocatable :: a(:, :)
integer :: iu, nr, nc, i, ios
open (newunit=iu, file='data/ref/linear_'//name//'.txt', status='old', action='read', iostat=ios)
if (ios /= 0) then
   print *, 'missing reference ', name
   error stop 1
end if
read (iu, *) nr, nc
allocate (a(nr, nc))
do i = 1, nr
   read (iu, *) a(i, :)
end do
close (iu)
end function load

subroutine cmp(name, got, step)
! compare got(1::step, :) with the reference
character(len=*), intent(in) :: name
real(dp), intent(in) :: got(:, :)
integer, intent(in), optional :: step
real(dp), allocatable :: e(:, :), g(:, :)
integer :: j, st
st = 1
if (present(step)) st = step
g = got(1::st, :)
e = load(name)
if (size(e, 1) /= size(g, 1) .or. size(e, 2) /= size(g, 2)) then
   call check_true(name//' shape', .false.)
   print *, name, ' got ', shape(g), ' expected ', shape(e)
   return
end if
do j = 1, size(g, 2)
   call check_close_arr(name//'[:,'//itoa(j)//']', g(:, j), e(:, j))
end do
end subroutine cmp

subroutine cmp1(name, got, step)
character(len=*), intent(in) :: name
real(dp), intent(in) :: got(:)
integer, intent(in), optional :: step
call cmp(name, reshape(got, [size(got), 1]), step)
end subroutine cmp1

subroutine cmp3(name, got)
! tensors (k, n, n) flattened in C order per row
character(len=*), intent(in) :: name
real(dp), intent(in) :: got(:, :, :)
real(dp), allocatable :: g(:, :)
integer :: t, i, j
allocate (g(size(got, 1), size(got, 2)*size(got, 3)))
do t = 1, size(got, 1)
   do i = 1, size(got, 2)
      do j = 1, size(got, 3)
         g(t, (i - 1)*size(got, 3) + j) = got(t, i, j)
      end do
   end do
end do
call cmp(name, g)
end subroutine cmp3

subroutine cmp_dates(name, d)
character(len=*), intent(in) :: name
integer, intent(in) :: d(:)
call cmp1(name, real(d, dp))
end subroutine cmp_dates

end program test_linear
