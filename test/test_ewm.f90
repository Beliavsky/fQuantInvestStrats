! compares qis_ewm, qis_ewm_convolution and qis_ewm_winsor with reference output of the Python
! qis package written by python/ref_ewm.py (data/ref/ewm_*.txt)
program test_ewm
use qis_kinds, only: dp, nan, is_finite
use qis_timeseries, only: tseries, read_csv
use qis_dates, only: infer_annualisation_factor
use qis_ewm
use qis_ewm_convolution
use qis_ewm_winsor
use test_utils
implicit none
type(tseries) :: px
real(dp), allocatable :: r(:, :), z(:), covar0(:, :), x_df(:, :), y4(:, :), lp(:, :), sig(:, :)
real(dp), allocatable :: v(:, :), ratio(:, :), c3(:, :, :), cn3(:, :, :), vol(:, :)
real(dp), allocatable :: b(:, :), al(:, :), pr(:, :), xv(:, :), rv(:, :), r2(:, :), sh(:, :)
real(dp), allocatable :: e1(:, :), e2(:, :), e3(:, :), e4(:, :)
integer, allocatable :: od(:)
integer :: nt, n, i, k
character(len=8) :: tag
character(len=8), parameter :: ba_names(6) = [character(len=8) :: 'beta', 'alpha', 'pred', &
   'xvar', 'rvar', 'r2']
type(outlier_policy) :: pol

px = read_csv('data/prices.csv')
nt = size(px%x, 1)
n = size(px%x, 2)
allocate (r(nt, n))
r(1, :) = nan()
r(2:, :) = log(px%x(2:, :)) - log(px%x(1:nt - 1, :))
call cmp('returns', r)
call check_close('annualisation factor B', infer_annualisation_factor(px%dates), 252.0_dp)
allocate (z(n))
z = 0.0_dp

! ---------------------------------------------------------------- ewm_recursion
do k = 1, 4
   call cmp('rec_'//itoa(k), ewm_recursion(r, z, ewm_lambda=0.9_dp, nan_backfill=k))
end do
call cmp('rec_nostart', ewm_recursion(r, z + 0.001_dp, ewm_lambda=0.9_dp, &
   is_start_from_first_nonan=.false.))
call cmp('rec_nostart_nan', ewm_recursion(r, z + 0.001_dp, ewm_lambda=0.9_dp, &
   is_start_from_first_nonan=.false., nan_backfill=NAN_NAN_FILL))
call cmp('rec_unitvol', ewm_recursion(r, z, span=20.0_dp, is_unit_vol_scaling=.true.))
call cmp1('rec_1d', ewm_recursion(r(:, 4), 0.0_dp, span=20.0_dp, nan_backfill=NAN_NAN_FILL))
call cmp('rec_span_vec', ewm_recursion(r, z, spans=[5.0_dp, 10.0_dp, 20.0_dp, 40.0_dp, 80.0_dp]))

! ---------------------------------------------------------------- compute_ewm
do k = INIT_ZERO, INIT_MEAN
   call cmp('ewm_init_'//itoa(k), compute_ewm(r, span=30.0_dp, init_type=k))
end do
do k = 1, 4
   call cmp('ewm_nb_'//itoa(k), compute_ewm(r, ewm_lambda=0.95_dp, nan_backfill=k))
end do
call cmp('ewm_lam_vec', compute_ewm(r, ewm_lambdas=[0.8_dp, 0.85_dp, 0.9_dp, 0.95_dp, 0.97_dp]))
call cmp('ewm_init_value', compute_ewm(r, ewm_lambda=0.9_dp, init_value=[0.01_dp]))
call cmp('ewm_unitvol', compute_ewm(r, span=10.0_dp, is_unit_vol_scaling=.true., init_type=INIT_ZERO))
call cmp1('ewm_1d', compute_ewm(r(:, 5), span=15.0_dp))

! ---------------------------------------------------------------- compute_ewm_vol
call cmp('vol_default', compute_ewm_vol(r))
do k = 1, 4
   call cmp('vol_ma_'//itoa(k), compute_ewm_vol(r, span=40.0_dp, mean_adj_type=k))
   call cmp('vol_init_'//itoa(k), compute_ewm_vol(r, span=40.0_dp, init_type=k))
   call cmp('vol_nb_'//itoa(k), compute_ewm_vol(r, ewm_lambda=0.97_dp, nan_backfill=k))
end do
call cmp('vol_ma_ewma_var', compute_ewm_vol(r, span=40.0_dp, mean_adj_type=MEAN_ADJ_EWMA, &
   init_type=INIT_VAR))
call cmp('vol_var_ann', compute_ewm_vol(r, apply_sqrt=.false., annualization_factor=252.0_dp))
call cmp('vol_ann_infer', compute_ewm_vol(r, annualize=.true., dates=px%dates))
call cmp('vol_floor', compute_ewm_vol(r, span=20.0_dp, vol_floor_quantile=0.16_dp, &
   vol_floor_quantile_roll_period=260))
call cmp('vol_floor_default', compute_ewm_vol(r, span=20.0_dp, vol_floor_quantile=0.3_dp))
call cmp('vol_warmup', compute_ewm_vol(r, span=20.0_dp, warmup_period=30))
call cmp('vol_init_value', compute_ewm_vol(r, span=20.0_dp, init_value=[(1.0e-4_dp, i=1, 5)]))
call cmp1('vol_1d', compute_ewm_vol(r(:, 3), span=20.0_dp, mean_adj_type=MEAN_ADJ_EXPANDING))

! ---------------------------------------------------------------- Newey-West vol
allocate (v(nt, n), ratio(nt, n))
do k = 0, 5
   if (k /= 0 .and. k /= 2 .and. k /= 5) cycle
   call compute_ewm_newey_west_vol(r, v, ratio, num_lags=k, span=30.0_dp)
   call cmp('nw_'//itoa(k), v)
   call cmp('nw_ratio_'//itoa(k), ratio)
end do
do k = 1, 4
   call compute_ewm_newey_west_vol(r, v, ratio, num_lags=3, ewm_lambda=0.95_dp, nan_backfill=k)
   call cmp('nw_nb_'//itoa(k), v)
   call cmp('nw_ratio_nb_'//itoa(k), ratio)
end do
call compute_ewm_newey_west_vol(r, v, ratio, num_lags=2, span=30.0_dp, &
   mean_adj_type=MEAN_ADJ_EWMA, init_type=INIT_ZERO, apply_sqrt=.false., &
   annualization_factor=252.0_dp, warmup_period=10)
call cmp('nw_misc', v)
call cmp('nw_ratio_misc', ratio)

! ---------------------------------------------------------------- roll mean
do k = 1, 4
   call cmp('roll_mean_'//itoa(k), compute_roll_mean(r, mean_adj_type=k, span=25.0_dp))
end do
do k = INIT_ZERO, INIT_MEAN
   call cmp('mean_adj_'//itoa(k), compute_rolling_mean_adj(r, mean_adj_type=MEAN_ADJ_EWMA, &
      span=25.0_dp, init_type=k))
end do
call cmp('mean_adj_exp', compute_rolling_mean_adj(r, mean_adj_type=MEAN_ADJ_EXPANDING))

! ---------------------------------------------------------------- cross xy
do k = 1, 3
   call cmp('cross_'//itoa(k), compute_ewm_cross_xy(r(:, 1), r, span=40.0_dp, cross_xy_type=k))
end do
call cmp('cross_corr_ma', compute_ewm_cross_xy(r(:, 1), r, span=40.0_dp, &
   cross_xy_type=CROSS_XY_CORR, mean_adj_type=MEAN_ADJ_EWMA, init_type=INIT_X0, &
   var_init_type=INIT_ZERO, warmup_period=20))
call cmp('cross_beta_var', compute_ewm_cross_xy(r(:, 1), r, span=40.0_dp, &
   cross_xy_type=CROSS_XY_BETA, init_type=INIT_VAR, var_init_type=INIT_VAR, &
   nan_backfill=NAN_DEFLATED_FFILL))
call cmp('cross_beta_mean', compute_ewm_cross_xy(r(:, 1), r, span=40.0_dp, &
   cross_xy_type=CROSS_XY_BETA, init_type=INIT_MEAN, var_init_type=INIT_MEAN, &
   mean_adj_type=MEAN_ADJ_INSAMPLE, nan_backfill=NAN_NAN_FILL))
x_df = r(:, [2, 1, 1, 3, 2])
call cmp('cross_df', compute_ewm_cross_xy(x_df, r, ewm_lambda=0.9_dp, &
   cross_xy_type=CROSS_XY_CORR, mean_adj_type=MEAN_ADJ_EXPANDING))
call cmp('cross_np', compute_ewm_cross_xy(x_df, r, ewm_lambda=0.9_dp, &
   cross_xy_type=CROSS_XY_BETA, nan_backfill=NAN_ZERO_FILL))
call check_close_arr('cross_11', compute_ewm_cross_xy(r(:, 1), r(:, 3), span=40.0_dp, &
   cross_xy_type=CROSS_XY_CORR), ref_col('cross_3', 3))

! ---------------------------------------------------------------- long/short
call cmp('ls_default', compute_ewm_long_short_filter(r))
call cmp('ls_long_only', compute_ewm_long_short_filter(r, long_span=30.0_dp, short_span=0.0_dp, &
   warmup_period=0))
call cmp('ls_vec', compute_ewm_long_short_filter(r, long_spans=[20.0_dp, 30.0_dp, 40.0_dp, &
   50.0_dp, 60.0_dp], short_spans=[2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp], warmup_period=5))

! ---------------------------------------------------------------- covariance
do k = 1, 4
   call cmp('covar_nb_'//itoa(k), compute_ewm_covar(r, ewm_lambda=0.97_dp, nan_backfill=k))
end do
allocate (covar0(n, n))
covar0 = 0.0_dp
do i = 1, n
   covar0(i, i) = 1.0e-4_dp
end do
call cmp('covar_corr', compute_ewm_covar(r, span=60.0_dp, is_corr=.true., covar0=covar0))
call cmp('covar_cross', compute_ewm_covar(r, b=x_df, span=60.0_dp))
call cmp('covar_1d', compute_ewm_covar(r(101, :), span=60.0_dp, covar0=covar0))
do k = 0, 3
   if (k == 1) cycle
   call cmp('covar_nw_'//itoa(k), compute_ewm_covar_newey_west(r, num_lags=k, span=60.0_dp))
end do
call cmp('covar_nw_corr', compute_ewm_covar_newey_west(r, num_lags=2, ewm_lambda=0.97_dp, &
   is_corr=.true., nan_backfill=NAN_FFILL))
do k = 1, 4
   call cmp3('tensor_nb_'//itoa(k), compute_ewm_covar_tensor(r, ewm_lambda=0.95_dp, nan_backfill=k))
end do
call cmp3('tensor_corr', compute_ewm_covar_tensor(r, span=30.0_dp, is_corr=.true., covar0=covar0))
call cmp3('corr_top_row', reshape(compute_ewm_corr_top_row(r, span=30.0_dp), [nt, 1, n]))
call cmp('corr_pairs', compute_ewm_corr_pairs(r, ewm_lambda=0.95_dp))
allocate (c3(nt, n, n), cn3(nt, n, n), vol(nt, n))
do k = 1, 4
   select case (k)
   case (1)
      tag = 'def'
      call compute_ewm_covar_tensor_vol_norm_returns(r, c3, cn3, vol, span=40.0_dp)
   case (2)
      tag = 'corr'
      call compute_ewm_covar_tensor_vol_norm_returns(r, c3, cn3, vol, span=40.0_dp, is_corr=.true.)
   case (3)
      tag = 'nanfill'
      call compute_ewm_covar_tensor_vol_norm_returns(r, c3, cn3, vol, span=40.0_dp, &
         nan_backfill=NAN_NAN_FILL)
   case (4)
      tag = 'ffill'
      call compute_ewm_covar_tensor_vol_norm_returns(r, c3, cn3, vol, span=40.0_dp, &
         nan_backfill=NAN_FFILL, covar0=covar0)
   end select
   call cmp3('vn_covar_'//trim(tag), c3)
   call cmp3('vn_norm_'//trim(tag), cn3)
   call cmp('vn_vol_'//trim(tag), vol)
end do

! ---------------------------------------------------------------- betas
call cmp3('beta_tensor_def', compute_ewm_xy_beta_tensor(r(:, 1:2), r, span=60.0_dp))
call cmp3('beta_tensor_uncorr', compute_ewm_xy_beta_tensor(r(:, 1:2), r, span=60.0_dp, &
   is_x_correlated=.false.))
call cmp3('beta_tensor_nanfill', compute_ewm_xy_beta_tensor(r(:, 1:2), r, span=60.0_dp, &
   nan_backfill=NAN_NAN_FILL))
call cmp3('beta_tensor_defl', compute_ewm_xy_beta_tensor(r(:, 1:2), r, span=60.0_dp, &
   nan_backfill=NAN_DEFLATED_FFILL, warmup_period=5))
call cmp3('beta_tensor_1d', compute_ewm_xy_beta_tensor(r(:, 1), r, ewm_lambda=0.97_dp))
call cmp('one_factor_betas', compute_one_factor_ewm_betas(r(:, 1), r, span=60.0_dp))
call cmp('one_factor_betas_zf', compute_one_factor_ewm_betas(r(:, 5), r, span=60.0_dp, &
   nan_backfill=NAN_ZERO_FILL, warmup_period=3))

! ---------------------------------------------------------------- beta alpha forecast
y4 = r(:, 2:5)
allocate (b(nt, 4), al(nt, 4), pr(nt, 4), xv(nt, 4), rv(nt, 4), r2(nt, 4))
call compute_ewm_beta_alpha_forecast(r(:, 1), y4, b, al, pr, xv, rv, r2, span=40.0_dp)
call cmp_ba('def')
call compute_ewm_beta_alpha_forecast(r(:, 1), y4, b, al, pr, xv, rv, r2, span=40.0_dp, &
   mean_adj_type=MEAN_ADJ_EWMA)
call cmp_ba('ma')
call compute_ewm_beta_alpha_forecast(r(:, 1), y4, b, al, pr, xv, rv, r2, span=40.0_dp, &
   init_type=INIT_ZERO)
call cmp_ba('zero')
call compute_ewm_beta_alpha_forecast(r(:, 1), y4, b, al, pr, xv, rv, r2, span=40.0_dp, &
   beta_init_value=[0.5_dp, -0.2_dp, 1.0_dp, 2.0_dp])
call cmp_ba('prior')
call compute_ewm_beta_alpha_forecast(r(:, 1), y4, b, al, pr, xv, rv, r2, span=40.0_dp, &
   annualize=.true., dates=px%dates)
call cmp_ba('ann')
call compute_ewm_beta_alpha_forecast(r(:, 1), y4, b, al, pr, xv, rv, r2, span=40.0_dp, &
   init_type=INIT_VAR, nan_backfill=NAN_DEFLATED_FFILL, mean_adj_type=MEAN_ADJ_EXPANDING)
call cmp_ba('var')
call compute_ewm_beta_alpha_forecast(r(:, 1), y4, b, al, pr, xv, rv, r2, span=40.0_dp, &
   beta_init_value=[1.0_dp], nan_backfill=NAN_NAN_FILL)
call cmp_ba('prior_s')
call compute_ewm_beta_alpha_forecast(r(:, [1, 1, 2, 1]), y4, b, al, pr, xv, rv, r2, &
   ewm_lambda=0.95_dp)
call cmp_ba('df')

deallocate (al, r2, pr)
allocate (al(nt, n), r2(nt, n), pr(nt, n))
pr(1, :) = nan()
pr(2:, :) = 0.5_dp*r(1:nt - 1, :)
call compute_ewm_alpha_r2_given_prediction(r, pr, al, r2)
call cmp('ar2_def_alpha', al)
call cmp('ar2_def_r2', r2)
call compute_ewm_alpha_r2_given_prediction(r, pr, al, r2, span=30.0_dp, &
   nan_backfill=NAN_DEFLATED_FFILL)
call cmp('ar2_nb_alpha', al)
call cmp('ar2_nb_r2', r2)

! ---------------------------------------------------------------- sharpe
do k = 0, 2
   call cmp('sharpe_'//itoa(k), compute_ewm_sharpe(r, span=130.0_dp, norm_type=k, dates=px%dates))
end do
call cmp('sharpe_prior', compute_ewm_sharpe(r, norm_type=2, &
   initial_sharpes=[0.5_dp, 0.2_dp, 0.3_dp, 0.4_dp, 0.1_dp], annualization_factor=252.0_dp))
call compute_ewm_sharpe_from_prices(px%dates, px%x, sh, od)
call cmp('sharpe_px_qe', sh)
call compute_ewm_sharpe_from_prices(px%dates, px%x, sh, od, freq='ME', span=24.0_dp, norm_type=1)
call cmp('sharpe_px_me', sh)

! ---------------------------------------------------------------- std1 norm, asymmetric vol, slope
call cmp('std1_def', compute_ewm_std1_norm(r, span=60.0_dp))
call cmp('std1_nodemean', compute_ewm_std1_norm(r, span=60.0_dp, is_demean=.false., &
   is_nans_to_zero=.false.))
call cmp('std1_exp', compute_ewm_std1_norm(r, span=60.0_dp, mean_adj_type=MEAN_ADJ_EXPANDING, &
   is_nans_to_zero=.false.))
allocate (e1(nt, n), e2(nt, n), e3(nt, n), e4(nt, n))
call ewm_vol_assymetric(r, e1, e2, ewm_lambda=0.94_dp, annualization_factor=252.0_dp)
call cmp('asym_m', e1)
call cmp('asym_p', e2)
call ewm_vol_assymetric(r(:, 1:1), e1(:, 1:1), e2(:, 1:1), ewm_lambda=0.9_dp)
call cmp1('asym_m_1d', e1(:, 1))
call cmp1('asym_p_1d', e2(:, 1))
lp = log(px%x)
call cmp('slope_def', compute_ewm_trend_slope(lp))
call cmp('slope_13', compute_ewm_trend_slope(lp, span=12.0_dp, min_periods=13))
call cmp1('slope_1d', compute_ewm_trend_slope(lp(:, 3), span=30.5_dp, min_periods=3))

! ---------------------------------------------------------------- ewm_convolution
allocate (sig(nt, n))
sig = rolling_mean(r, 20)
call cmp('conv_auto_me', ewm_xy_convolution(r, 'ME'))
call cmp('conv_auto_qe_ra', ewm_xy_convolution(r, 'QE', is_ra_returns=.true.))
call cmp('conv_sig_corr', ewm_xy_convolution(r, 'ME', signals=sig, &
   convolution_type=CONV_SIGNAL_CORR))
call cmp('conv_sig_beta_mean', ewm_xy_convolution(r, 'ME', signals=sig, &
   convolution_type=CONV_SIGNAL_BETA, signal_agg_type=SIGNAL_AGG_MEAN))
call cmp('conv_auto_smooth', ewm_xy_convolution(r, 'QE', estimates_smoothing_lambda=0.9_dp, &
   mean_adj_type=MEAN_ADJ_EWMA, var_init_type=INIT_X0))
call cmp('conv_auto_ye', ewm_xy_convolution(r, 'YE'))

! ---------------------------------------------------------------- winsor / outliers
call cmp('filt_hard', filter_outliers(px%x, outlier_policy_preset(OUTLIER_HARD_CEIL_POLICY)))
call cmp('filt_soft', filter_outliers(px%x, outlier_policy_preset(OUTLIER_SOFT_RANGE_CEIL_POLICY)))
call cmp('filt_softlog', filter_outliers(px%x, &
   outlier_policy_preset(OUTLIER_SOFT_POSITIVE_LOG_POLICY)))
pol = make_outlier_policy(abs_ceil=0.03_dp, std_abs_ceil=3.0_dp, std_abs_floor=-3.0_dp, &
   std_ewm_ceil=1.5_dp, std_ewm_floor=-1.5_dp, ewm_lambda=0.9_dp, &
   nan_replacement_type=REPLACE_EWMA_MEAN)
call cmp('filt_ret_ewma', filter_outliers(r, pol))
pol = make_outlier_policy(abs_floor=-0.02_dp, std_ewm_ceil=2.0_dp, ewm_lambda=0.97_dp)
call cmp('filt_ret_nan', filter_outliers(r, pol))
call cmp1('score_of_move', [score_of_move(10.0_dp), score_of_move(3.0_dp, 0.9_dp)])
do k = 1, 3
   call cmp('wins_'//itoa(k), ewm_insample_winsorising(r, ewm_lambda=0.9_dp, quantile_cut=0.05_dp, &
      nan_replacement_type=k))
end do
call cmp('wins_default', ewm_insample_winsorising(r))
call compute_ewm_score(r, e1, e2)
call cmp('score_mean', e1)
call cmp('score', e2)
call compute_ewm_score(r, e1, e2, ewm_lambda=0.9_dp, is_clip=.false.)
call cmp('score_noclip', e2)
call ewm_winsdor_markovian_score(r, z, e1, e2, e3, e4, score_threshold=3.0_dp)
call cmp_mk('def')
call ewm_winsdor_markovian_score(r, z + 0.001_dp, e1, e2, e3, e4, init_var=[1.0e-4_dp], &
   ewm_lambda=0.9_dp, score_threshold=2.5_dp)
call cmp_mk('lam')
call ewm_winsdor_markovian_score(r, z, e1, e2, e3, e4, init_var=[1.0e-4_dp], &
   is_start_from_first_nonan=.false.)
call cmp_mk('nostart')

call report('test_ewm')

contains

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=16) :: buf
write (buf, "(i0)") i
s = trim(buf)
end function itoa

function load(name) result(a)
! read data/ref/ewm_<name>.txt: 'nrows ncols' then the rows
character(len=*), intent(in) :: name
real(dp), allocatable :: a(:, :)
integer :: iu, nr, nc, i, ios
open (newunit=iu, file='data/ref/ewm_'//name//'.txt', status='old', action='read', iostat=ios)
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

function ref_col(name, j) result(c)
character(len=*), intent(in) :: name
integer, intent(in) :: j
real(dp), allocatable :: c(:), a(:, :)
a = load(name)
c = a(:, j)
end function ref_col

subroutine cmp(name, got)
character(len=*), intent(in) :: name
real(dp), intent(in) :: got(:, :)
real(dp), allocatable :: e(:, :)
integer :: j
e = load(name)
if (size(e, 1) /= size(got, 1) .or. size(e, 2) /= size(got, 2)) then
   call check_true(name//' shape', .false.)
   print *, name, ' got ', shape(got), ' expected ', shape(e)
   return
end if
do j = 1, size(got, 2)
   call check_close_arr(name//'[:,'//itoa(j)//']', got(:, j), e(:, j))
end do
end subroutine cmp

subroutine cmp1(name, got)
character(len=*), intent(in) :: name
real(dp), intent(in) :: got(:)
call cmp(name, reshape(got, [size(got), 1]))
end subroutine cmp1

subroutine cmp3(name, got)
! tensors are referenced at every 10th date, flattened in C order
character(len=*), intent(in) :: name
real(dp), intent(in) :: got(:, :, :)
real(dp), allocatable :: g(:, :)
integer :: t, i, j, nr, m1, m2
m1 = size(got, 2)
m2 = size(got, 3)
nr = (size(got, 1) + 9)/10
allocate (g(nr, m1*m2))
do t = 1, nr
   do i = 1, m1
      do j = 1, m2
         g(t, (i - 1)*m2 + j) = got(1 + 10*(t - 1), i, j)
      end do
   end do
end do
call cmp(name, g)
end subroutine cmp3

subroutine cmp_ba(tg)
character(len=*), intent(in) :: tg
call cmp('ba_'//tg//'_'//trim(ba_names(1)), b)
call cmp('ba_'//tg//'_'//trim(ba_names(2)), al)
call cmp('ba_'//tg//'_'//trim(ba_names(3)), pr)
call cmp('ba_'//tg//'_'//trim(ba_names(4)), xv)
call cmp('ba_'//tg//'_'//trim(ba_names(5)), rv)
call cmp('ba_'//tg//'_'//trim(ba_names(6)), r2)
end subroutine cmp_ba

subroutine cmp_mk(tg)
character(len=*), intent(in) :: tg
call cmp('mk_'//tg//'_clean', e1)
call cmp('mk_'//tg//'_ewm', e2)
call cmp('mk_'//tg//'_ewm2', e3)
call cmp('mk_'//tg//'_score', e4)
end subroutine cmp_mk

end program test_ewm
