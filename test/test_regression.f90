! compares qis_regression, qis_hac, qis_rolling_regression and qis_dimson_beta with the
! reference output of python/ref_inference.py (data/ref/inference_regression.txt)
program test_regression
use qis_kinds, only: dp, is_finite, nan
use qis_timeseries, only: tseries, read_csv
use qis_regression
use qis_hac, only: prewhitened_intercept_result, estimate_prewhitened_intercepts
use qis_rolling_regression, only: rolling_hac_regression_result, estimate_rolling_hac_regression
use qis_dimson_beta, only: dimson_beta_result, estimate_dimson_beta
use test_utils
implicit none
character(len=*), parameter :: reffile = 'data/ref/inference_regression.txt'
character(len=3), parameter :: names(5) = ['SPY', 'TLT', 'GLD', 'HYG', 'EEM']
real(dp), parameter :: tol = 1.0e-9_dp, tol_t = 1.0e-8_dp
type(tseries) :: rd, rm
type(ols_result) :: m
type(ols_alpha_beta_hac_result) :: abh
type(hac_regression_result) :: hr
type(hac_mean_result) :: hm
type(ewma_alpha_beta_hac_result) :: ew
type(prewhitened_intercept_result) :: pw
type(rolling_hac_regression_result) :: rr
type(dimson_beta_result) :: db
real(dp), allocatable :: mc(:, :), ci(:, :), cov(:, :)
real(dp) :: a, b, r2, pv, x50(50), y50(50)
logical, allocatable :: full(:)
integer :: o, fi, j, i, nlags(3)
character(len=64) :: key


rd = read_csv('data/ref/inference_returns_d.csv')
rm = read_csv('data/ref/inference_returns_m.csv')
full = [(all(is_finite(rm%x(i, :))), i=1, size(rm%dates))]
allocate (mc(count(full), 5))
do j = 1, 5
   mc(:, j) = pack(rm%x(:, j), full)
end do

! ---------------------------------------------------------------- statsmodels OLS
do o = 1, 3
   do fi = 1, 0, -1
      write (key, "('ols_o',i0,'_fi',i0)") o, fi
      m = fit_ols(rd%x(:, 1), rd%x(:, 2), o, fi == 1)
      call check_close_arr(trim(key)//'_params', m%params, ref(trim(key)//'_params'), tol)
      call check_close_arr(trim(key)//'_bse', m%bse, ref(trim(key)//'_bse'), tol)
      call check_close_arr(trim(key)//'_tvalues', m%tvalues, ref(trim(key)//'_tvalues'), tol)
      call check_close_arr(trim(key)//'_pvalues', m%pvalues, ref(trim(key)//'_pvalues'), tol_t)
      call check_close_arr(trim(key)//'_stats', [real(m%nobs, dp), m%df_resid, m%df_model, m%ssr, &
         m%rsquared, m%rsquared_adj, m%fvalue, m%f_pvalue, m%centered_tss, m%ess], &
         ref(trim(key)//'_stats'), tol_t)
      ci = ols_conf_int(m, 0.1_dp)
      call check_close_arr(trim(key)//'_ci_lower', ci(:, 1), ref(trim(key)//'_ci_lower'), tol_t)
      call check_close_arr(trim(key)//'_ci_upper', ci(:, 2), ref(trim(key)//'_ci_upper'), tol_t)
      cov = ols_hac_cov(m, 5, .true.)
      call check_close_arr(trim(key)//'_hac5', sqrt([(cov(j, j), j=1, m%k)]), &
         ref(trim(key)//'_hac5_bse'), tol)
      cov = ols_hac_cov(m, 0, .false.)
      call check_close_arr(trim(key)//'_hac0', sqrt([(cov(j, j), j=1, m%k)]), &
         ref(trim(key)//'_hac0_bse'), tol)
   end do
end do

do j = 2, 5
   do o = 0, 4
      do fi = 1, 0, -1
         write (key, "('ab_',a,'_o',i0,'_fi',i0)") names(j), o, fi
         call estimate_ols_alpha_beta(rd%x(:, 1), rd%x(:, j), a, b, r2, pv, o, fi == 1)
         call check_close_arr(trim(key), [a, b, r2, pv], ref(trim(key)), tol_t)
      end do
   end do
end do
x50 = 1.0_dp
y50 = [((-1.0_dp + 2.0_dp*i/49.0_dp)**3, i=0, 49)]
call estimate_ols_alpha_beta(x50, y50, a, b, r2, pv)
call check_close_arr('ab_const_x', [a, b, r2, pv], ref('ab_const_x'))
x50 = 0.0_dp
call estimate_ols_alpha_beta(x50, y50, a, b, r2, pv)
call check_close_arr('ab_zero_x', [a, b, r2, pv], ref('ab_zero_x'))
call estimate_ols_alpha_beta([1.0_dp, nan()], [2.0_dp, 1.0_dp], a, b, r2, pv)
call check_close_arr('ab_one_obs', [a, b, r2, pv], ref('ab_one_obs'))

nlags = [0, 3, 12]
do j = 2, 5
   do i = 1, 3
      write (key, "('abhac_',a,'_l',i0)") names(j), nlags(i)
      abh = estimate_ols_alpha_beta_hac(rm%x(:, 1), rm%x(:, j), nlags(i), 0.9_dp)
      call check_close_arr(trim(key), [abh%alpha, abh%beta, abh%r_squared, abh%alpha_pvalue, &
         abh%alpha_hac_se, abh%alpha_confidence_interval], ref(trim(key)), tol_t)
   end do
end do

! ---------------------------------------------------------------- joint HAC regression
hr = estimate_hac_regression(rm%x(:, 2:4), rm%x(:, [1, 5]), hac_lags=3)
call check_hr('hr1', hr)
hr = estimate_hac_regression(rm%x(:, 2:4), rm%x(:, [1, 5]), 24.0_dp, 3, 0.9_dp)
call check_hr('hr2', hr)
hr = estimate_hac_regression(rm%x(:, 2:3), span=12.0_dp, hac_lags=200)
call check_hr('hr3', hr)
hr = estimate_hac_regression(rd%x(:, [1, 3]), hac_lags=5)
call check_hr('hr4', hr)

hm = estimate_hac_mean(rd%x(:, 1), 5)
call check_close_arr('hm1', [hm%mean, hm%hac_se, hm%pvalue, hm%confidence_interval, real(hm%nobs, dp)], ref('hm1'), tol_t)
hm = estimate_hac_mean(rm%x(:, 3), 3, 0.9_dp)
call check_close_arr('hm2', [hm%mean, hm%hac_se, hm%pvalue, hm%confidence_interval, real(hm%nobs, dp)], ref('hm2'), tol_t)
hm = estimate_hac_mean(rm%x(:, 5), 500)
call check_close_arr('hm3', [hm%mean, hm%hac_se, hm%pvalue, hm%confidence_interval, real(hm%nobs, dp)], ref('hm3'), tol_t)

ew = estimate_ewma_alpha_beta_hac(rm%x(:, 1), rm%x(:, 2:3), 36.0_dp, 3)
call check_close_arr('ewab', [ew%alpha, ew%beta, ew%r_squared, ew%alpha_pvalue, ew%alpha_hac_se, &
   ew%alpha_ci_lower, ew%alpha_ci_upper], ref('ewab'), tol_t)
call check_close_arr('ewab_cov', reshape(ew%parameter_covariance, [16]), ref('ewab_cov'), tol)
call check_close_arr('ewab_meta', [real(ew%nobs, dp), ew%effective_nobs, real(ew%hac_lags, dp), &
   ew%ewm_lambda], ref('ewab_meta'), tol)

call check_close_arr('nw_lags', real([newey_west_lag_rule(1), newey_west_lag_rule(24), &
   newey_west_lag_rule(99), newey_west_lag_rule(100), newey_west_lag_rule(500), &
   newey_west_lag_rule(2608), newey_west_lag_rule(10000)], dp), ref('nw_lags'))

block
   real(dp) :: act(size(mc, 1)), pred(size(mc, 1)), bench(size(mc, 1)), wts(size(mc, 1))
   integer :: n
   n = size(mc, 1)
   act = mc(:, 2)
   pred = 0.5_dp*mc(:, 2) + 0.3_dp*mc(:, 1) + 0.001_dp
   bench = 0.2_dp*mc(:, 3)
   wts = [(0.5_dp + (1.5_dp - 0.5_dp)*i/real(n - 1, dp), i=0, n - 1)]
   call check_close_arr('pr2', [prediction_r_squared(act, pred), &
      prediction_r_squared(act, pred, benchmark=0.002_dp), &
      prediction_r_squared(act, pred, benchmark_series=bench), &
      prediction_r_squared(act, pred, weights=wts), &
      prediction_r_squared(act, pred, benchmark_series=bench, weights=wts)], ref('pr2'), tol)
end block

! ---------------------------------------------------------------- prewhitened intercepts
pw = estimate_prewhitened_intercepts(mc(:, 2:3), mc(:, 1:1), 3)
call check_pw('pw1', pw)
pw = estimate_prewhitened_intercepts(mc(:, [2, 3, 5]), hac_lags=2, confidence_level=0.9_dp)
call check_pw('pw2', pw)
pw = estimate_prewhitened_intercepts(mc(:, 4:4), mc(:, [1, 5]), 0)
call check_pw('pw3', pw)

! ---------------------------------------------------------------- rolling HAC regression
rr = estimate_rolling_hac_regression(mc(:, 2:3), mc(:, 1:1), window=36, hac_lags=3)
call check_rr('rr1', rr)
rr = estimate_rolling_hac_regression(mc(:, 2:3), mc(:, [1, 5]), span=24.0_dp, min_periods=30, &
   hac_lags=2, confidence_level=0.9_dp, include_covariance=.true.)
call check_rr('rr2', rr)
call check_close_arr('rr2_cov_last', reshape(rr%parameter_covariance(:, :, size(rr%fit_rows)), [36]), &
   ref('rr2_cov_last'), tol)
rr = estimate_rolling_hac_regression(mc(:, 4:4), window=40, span=12.0_dp, min_periods=20, hac_lags=4, &
   fit_rows=[(i, i=1, size(mc, 1), 7)])
call check_rr('rr3', rr)

! ---------------------------------------------------------------- Dimson beta
db = estimate_dimson_beta(rm%x(:, 2:5), rm%x(:, 1), 3, 36)
call check_db('dim1', db)
db = estimate_dimson_beta(rm%x(:, 2:5), rm%x(:, 1), 0, 36)
call check_db('dim2', db)
db = estimate_dimson_beta(rd%x(:, [2, 5]), rd%x(:, 1), 2, 36)
call check_db('dim3', db)
db = estimate_dimson_beta(rm%x(:, 2:2), rm%x(:, 1), 1, 1000)
call check_db('dim4', db)

call report('test_regression')

contains

subroutine check_hr(k, h)
character(len=*), intent(in) :: k
type(hac_regression_result), intent(in) :: h
call check_close_arr(k//'_coef', reshape(h%coefficients, [size(h%coefficients)]), ref(k//'_coef'), tol)
call check_close_arr(k//'_se', reshape(h%hac_se, [size(h%hac_se)]), ref(k//'_se'), tol)
call check_close_arr(k//'_pv', reshape(h%pvalues, [size(h%pvalues)]), ref(k//'_pv'), tol)
call check_close_arr(k//'_lo', reshape(h%confidence_lower, [size(h%hac_se)]), ref(k//'_lo'), tol)
call check_close_arr(k//'_hi', reshape(h%confidence_upper, [size(h%hac_se)]), ref(k//'_hi'), tol)
call check_close_arr(k//'_cov', reshape(h%parameter_covariance, [size(h%parameter_covariance)]), &
   ref(k//'_cov'), tol)
call check_close_arr(k//'_r2', h%r_squared, ref(k//'_r2'), tol)
call check_close_arr(k//'_w', h%weights, ref(k//'_w'), tol)
call check_close_arr(k//'_meta', [real(h%nobs, dp), h%effective_nobs, real(h%hac_lags, dp), &
   h%ewm_lambda], ref(k//'_meta'), tol)
end subroutine check_hr

subroutine check_pw(k, p)
character(len=*), intent(in) :: k
type(prewhitened_intercept_result), intent(in) :: p
call check_close_arr(k//'_estimate', p%estimate, ref(k//'_estimate'), tol)
call check_close_arr(k//'_standard_error', p%standard_error, ref(k//'_standard_error'), tol)
call check_close_arr(k//'_statistic', p%statistic, ref(k//'_statistic'), tol)
call check_close_arr(k//'_pvalue_normal', p%pvalue_normal, ref(k//'_pvalue_normal'), tol)
call check_close_arr(k//'_ci_lower', p%ci_lower_pointwise, ref(k//'_ci_lower_pointwise'), tol)
call check_close_arr(k//'_ci_upper', p%ci_upper_pointwise, ref(k//'_ci_upper_pointwise'), tol)
call check_close_arr(k//'_rho', p%rho, ref(k//'_rho'), tol)
call check_close_arr(k//'_influence', reshape(p%influence, [size(p%influence)]), ref(k//'_influence'), tol)
call check_close_arr(k//'_innovations', reshape(p%innovations, [size(p%innovations)]), &
   ref(k//'_innovations'), tol)
call check_close_arr(k//'_meta', real([p%nobs, p%n_parameters, p%hac_lags], dp), ref(k//'_meta'))
end subroutine check_pw

subroutine check_rr(k, r)
character(len=*), intent(in) :: k
type(rolling_hac_regression_result), intent(in) :: r
call check_close_arr(k//'_coefficients', reshape(r%coefficients, [size(r%coefficients)]), &
   ref(k//'_coefficients'), tol)
call check_close_arr(k//'_hac_se', reshape(r%hac_se, [size(r%hac_se)]), ref(k//'_hac_se'), tol)
call check_close_arr(k//'_pvalues', reshape(r%pvalues, [size(r%pvalues)]), ref(k//'_pvalues'), tol)
call check_close_arr(k//'_confidence_lower', reshape(r%confidence_lower, [size(r%hac_se)]), &
   ref(k//'_confidence_lower'), tol)
call check_close_arr(k//'_confidence_upper', reshape(r%confidence_upper, [size(r%hac_se)]), &
   ref(k//'_confidence_upper'), tol)
call check_close_arr(k//'_nobs', real(r%nobs, dp), ref(k//'_nobs'))
call check_close_arr(k//'_effective_nobs', r%effective_nobs, ref(k//'_effective_nobs'), tol)
call check_close_arr(k//'_hac_lags', r%hac_lags, ref(k//'_hac_lags'))
call check_close_arr(k//'_status', real(r%status, dp), ref(k//'_status'))
call check_close_arr(k//'_fit_rows', real(r%fit_rows, dp), ref(k//'_fit_rows'))
call check_close_arr(k//'_requested_start', real(r%requested_start, dp), ref(k//'_requested_start'))
call check_close_arr(k//'_actual_start', real(r%actual_start, dp), ref(k//'_actual_start'))
end subroutine check_rr

subroutine check_db(k, d)
character(len=*), intent(in) :: k
type(dimson_beta_result), intent(in) :: d
call check_close_arr(k//'_beta_0', d%beta_0, ref(k//'_beta_0'), tol)
call check_close_arr(k//'_beta_dimson', d%beta_dimson, ref(k//'_beta_dimson'), tol)
call check_close_arr(k//'_smoothing_ratio', d%smoothing_ratio, ref(k//'_smoothing_ratio'), tol)
call check_close_arr(k//'_t_beta_0', d%t_beta_0, ref(k//'_t_beta_0'), tol)
call check_close_arr(k//'_sum_lag_beta', d%sum_lag_beta, ref(k//'_sum_lag_beta'), tol)
call check_close_arr(k//'_t_sum_lag', d%t_sum_lag, ref(k//'_t_sum_lag'), tol)
call check_close_arr(k//'_ar1', d%ar1, ref(k//'_ar1'), tol)
call check_close_arr(k//'_r2', d%r2, ref(k//'_r2'), tol)
call check_close_arr(k//'_n_obs', real(d%n_obs, dp), ref(k//'_n_obs'))
call check_close_arr(k//'_se_beta_dimson', d%se_beta_dimson, ref(k//'_se_beta_dimson'), tol)
call check_close_arr(k//'_t_beta_dimson', d%t_beta_dimson, ref(k//'_t_beta_dimson'), tol)
end subroutine check_db

function ref(k) result(v)
! values of the line 'k n v1 ... vn' of the reference file
character(len=*), intent(in) :: k
real(dp), allocatable :: v(:)
character(len=:), allocatable :: line
integer :: iu, ios, n
open (newunit=iu, file=reffile, status='old', action='read')
do
   call read_long_line(iu, line, ios)
   if (ios /= 0) exit
   if (len(line) > len(k)) then
      if (line(1:len(k) + 1) == k//' ') then
         read (line(len(k) + 2:), *) n
         allocate (v(n))
         read (line(len(k) + 2:), *) n, v
         close (iu)
         return
      end if
   end if
end do
close (iu)
print *, 'missing reference key ', k
allocate (v(0))
end function ref

subroutine read_long_line(iu, line, ios)
integer, intent(in) :: iu
character(len=:), allocatable, intent(out) :: line
integer, intent(out) :: ios
character(len=4096) :: buf
integer :: sz
line = ''
do
   read (iu, "(a)", advance='no', iostat=ios, size=sz) buf
   line = line//buf(1:sz)
   if (ios /= 0) exit
end do
if (is_iostat_eor(ios)) ios = 0
end subroutine read_long_line

end program test_regression
