! compares qis_significance, qis_bootstrap_significance and qis_significance_dgp with the
! reference output of python/ref_significance.py
program test_significance
use qis_kinds, only: dp
use qis_timeseries, only: tseries, read_csv
use qis_multiple_testing, only: multiple_testing_bhy
use qis_significance
use qis_bootstrap_significance
use qis_significance_dgp
use test_utils
implicit none
real(dp), parameter :: tol = 1.0e-9_dp
character(len=*), parameter :: f = 'data/ref/significance_ref.txt'
type(tseries) :: rm
type(significance_result) :: r
type(bootstrap_significance_result) :: br
type(significance_dgp) :: dgp1, dgp2
type(significance_sample) :: s1, s2
real(dp), allocatable :: y4(:, :), f1(:, :), y3(:, :), f2(:, :), stats(:, :), rho(:, :), cp(:)
integer, allocatable :: idx(:, :)
integer :: i, nt

rm = read_csv('data/ref/significance_returns.csv')
nt = size(rm%x, 1)
y4 = rm%x(:, 2:5)
f1 = rm%x(:, 1:1)
y3 = rm%x(:, [2, 4, 5])
f2 = rm%x(:, [1, 3])

! ---------------------------------------------------------------- mean / alpha / Sharpe
call cmp('mean_def', compute_mean_significance(rm%x))
call cmp('mean_b', compute_mean_significance(rm%x, hac_lags=-1, method=multiple_testing_bhy, &
   af=12.0_dp, confidence_level=0.9_dp))
r = compute_mean_significance(rm%x, inference=INTERCEPT_INFERENCE_PREWHITENED_AR1, hac_lags=4)
call cmp('mean_pw', r)
call check_close_arr('mean_pw_rho', r%rho, ref(f, 'mean_pw_rho'), tol)
call cmp('alpha_def', compute_alpha_significance(y4, f1))
call cmp('alpha_b', compute_alpha_significance(y3, f2, hac_lags=0, method=multiple_testing_bhy, &
   af=12.0_dp, significance_level=0.1_dp))
r = compute_alpha_significance(y3, f2, inference=INTERCEPT_INFERENCE_PREWHITENED_AR1)
call cmp('alpha_pw', r)
call check_close_arr('alpha_pw_rho', r%rho, ref(f, 'alpha_pw_rho'), tol)
r = compute_sharpe_significance(y4, rm%x(:, 1))
call cmp('sharpe_def', r)
call cmp_sharpe('sharpe_def', r)
r = compute_sharpe_significance(rm%x, rm%x(:, 1), hac_lags=-1, method=multiple_testing_bhy, &
   af=12.0_dp, confidence_level=0.9_dp)
call cmp('sharpe_b', r)
call cmp_sharpe('sharpe_b', r)

! ---------------------------------------------------------------- calibration samples
dgp1 = significance_dgp(nobs=60, num_series=4, correlation=0.3_dp, ar_coefficient=0.4_dp, &
   factor_count=2)
dgp2 = significance_dgp(nobs=36, num_series=3, correlation=0.1_dp, ar_coefficient=-0.2_dp, &
   innovation_std=0.03_dp, factor_count=1, tail_df=6.0_dp)
s1 = sample('dgp1', dgp1, 7)
s2 = sample('dgp2', dgp2, 11)
call cmp('dgp1_mean', compute_mean_significance(s1%mean_returns))
r = compute_alpha_significance(s1%alpha_returns, s1%factors, &
   inference=INTERCEPT_INFERENCE_PREWHITENED_AR1, method=multiple_testing_bhy)
call cmp('dgp1_alpha', r)
call check_close_arr('dgp1_alpha_rho', r%rho, ref(f, 'dgp1_alpha_rho'), tol)
! internal generator path: a valid zero-intercept sample of the requested shape
block
   type(significance_sample) :: s3
   s3 = generate_significance_sample(dgp2, 3)
   call check_true('dgp internal shape', size(s3%mean_returns, 1) == 36 .and. &
      size(s3%alpha_returns, 2) == 3 .and. size(s3%factors, 2) == 1)
   call check_true('dgp internal finite', all(abs(s3%alpha_returns) < 1.0_dp))
end block

! ---------------------------------------------------------------- Clopper-Pearson
block
   integer :: c(5) = [0, 1, 17, 99, 500], n(5) = [99, 99, 199, 99, 9999]
   real(dp) :: lo, hi
   cp = ref(f, 'clopper_pearson')
   do i = 1, 5
      call proportion_confint_beta(c(i), n(i), lo, hi, 0.05_dp)
      call check_close('clopper_pearson_lo', lo, cp(2*i - 1), tol)
      call check_close('clopper_pearson_hi', hi, cp(2*i), tol)
   end do
end block

! ---------------------------------------------------------------- bootstrap
idx = nint(reshape(ref(f, 'boot_mean_indices'), [nt, 199])) + 1
br = compute_bootstrap_mean_significance(rm%x, bootstrapped_indices=idx, &
   bootstrap_statistics=stats)
call cmp_boot('boot_mean', br)
call check_close_arr('boot_mean_stats', reshape(stats, [size(stats)]), ref(f, 'boot_mean_stats'), tol)
call check_close_arr('boot_mean_res', [br%minimum_pvalue, br%first_rank_threshold, &
   merge(1.0_dp, 0.0_dp, br%first_rank_reachable)], ref(f, 'boot_mean_res'), tol)
idx = nint(reshape(ref(f, 'boot_alpha_indices'), [nt, 99])) + 1
br = compute_bootstrap_alpha_significance(y3, f2, bootstrapped_indices=idx, &
   inference=INTERCEPT_INFERENCE_PREWHITENED_AR1, method=multiple_testing_bhy, af=12.0_dp, &
   hac_lags=2, bootstrap_statistics=stats, bootstrap_rho=rho)
call cmp_boot('boot_alpha', br)
call check_close_arr('boot_alpha_rho', br%table%rho, ref(f, 'boot_alpha_rho'), tol)
call check_close_arr('boot_alpha_stats', reshape(stats, [size(stats)]), ref(f, 'boot_alpha_stats'), tol)
call check_close_arr('boot_alpha_draw_rho', reshape(rho, [size(rho)]), ref(f, 'boot_alpha_draw_rho'), tol)
call check_close_arr('boot_alpha_res', [br%minimum_pvalue, br%first_rank_threshold, &
   merge(1.0_dp, 0.0_dp, br%first_rank_reachable)], ref(f, 'boot_alpha_res'), tol)
idx = nint(reshape(ref(f, 'boot_dgp_indices'), [60, 149])) + 1
br = compute_bootstrap_alpha_significance(s1%alpha_returns, s1%factors, bootstrapped_indices=idx)
call cmp_boot('boot_dgp', br)
! generated indices (qis_bootstrap stream): valid p-values on the resolution grid
br = compute_bootstrap_mean_significance(rm%x, num_samples=99, block_size=4, seed=5)
call check_true('boot generated p-values in (0, 1]', all(br%table%pvalue_raw > 0.0_dp .and. &
   br%table%pvalue_raw <= 1.0_dp) .and. br%num_samples == 99)
call check_true('boot generated p-values on grid', all(abs(br%table%pvalue_raw*100.0_dp - &
   nint(br%table%pvalue_raw*100.0_dp)) < 1.0e-9_dp))

call report('test_significance')

contains

function sample(k, dgp, seed) result(s)
character(len=*), intent(in) :: k
type(significance_dgp), intent(in) :: dgp
integer, intent(in) :: seed
type(significance_sample) :: s
real(dp), allocatable :: cov(:)
integer :: ns
ns = dgp%num_series
s = generate_significance_sample(dgp, seed, &
   reshape(ref(f, k//'_independent'), [dgp%nobs + 1000, ns + 1]), &
   reshape(ref(f, k//'_factor_draws'), [dgp%nobs, dgp%factor_count]))
call check_close_arr(k//'_mean_returns', flat(s%mean_returns), ref(f, k//'_mean_returns'), tol)
call check_close_arr(k//'_alpha_returns', flat(s%alpha_returns), ref(f, k//'_alpha_returns'), tol)
call check_close_arr(k//'_factors', flat(s%factors), ref(f, k//'_factors'), tol)
call check_close_arr(k//'_loadings', flat(s%loadings), ref(f, k//'_loadings'), tol)
call check_close_arr(k//'_innovations', flat(s%innovations), ref(f, k//'_innovations'), tol)
call check_close_arr(k//'_dates', real(s%dates, dp), ref(f, k//'_dates'))
cov = [flat(innovation_covariance(dgp)), flat(stationary_covariance(dgp)), &
   flat(long_run_covariance(dgp))]
! python stacks the three matrices as (3, n, n) and flattens in Fortran order
call check_close_arr(k//'_cov', flat(transpose(reshape(cov, [ns*ns, 3]))), ref(f, k//'_cov'), tol)
end function sample

subroutine cmp(k, res)
character(len=*), intent(in) :: k
type(significance_result), intent(in) :: res
call check_close_arr(k//'_estimate', res%estimate, ref(f, k//'_estimate'), tol)
call check_close_arr(k//'_hac_se', res%hac_se, ref(f, k//'_hac_se'), tol)
call check_close_arr(k//'_statistic', res%statistic, ref(f, k//'_statistic'), tol)
call check_close_arr(k//'_pvalue_raw', res%pvalue_raw, ref(f, k//'_pvalue_raw'), tol)
call check_close_arr(k//'_pvalue_adjusted', res%pvalue_adjusted, ref(f, k//'_pvalue_adjusted'), tol)
call check_close_arr(k//'_reject', merge(1.0_dp, 0.0_dp, res%reject), ref(f, k//'_reject'))
call check_close_arr(k//'_ci_lower', res%ci_lower_pointwise, ref(f, k//'_ci_lower_pointwise'), tol)
call check_close_arr(k//'_ci_upper', res%ci_upper_pointwise, ref(f, k//'_ci_upper_pointwise'), tol)
call check_close_arr(k//'_meta', [real(res%nobs, dp), real(res%hac_lags, dp)], ref(f, k//'_meta'))
end subroutine cmp

subroutine cmp_sharpe(k, res)
character(len=*), intent(in) :: k
type(significance_result), intent(in) :: res
call check_close_arr(k//'_sharpe_candidate', res%sharpe_candidate, ref(f, k//'_sharpe_candidate'), tol)
call check_close_arr(k//'_sharpe_benchmark', res%sharpe_benchmark, ref(f, k//'_sharpe_benchmark'), tol)
end subroutine cmp_sharpe

subroutine cmp_boot(k, res)
character(len=*), intent(in) :: k
type(bootstrap_significance_result), intent(in) :: res
call cmp(k, res%table)
call check_close_arr(k//'_pvalue_hac', res%pvalue_hac, ref(f, k//'_pvalue_hac'), tol)
call check_close_arr(k//'_exceedances', real(res%bootstrap_exceedances, dp), &
   ref(f, k//'_bootstrap_exceedances'))
call check_close_arr(k//'_tail_lower', res%bootstrap_tail_mc_lower, &
   ref(f, k//'_bootstrap_tail_mc_lower'), tol)
call check_close_arr(k//'_tail_upper', res%bootstrap_tail_mc_upper, &
   ref(f, k//'_bootstrap_tail_mc_upper'), tol)
end subroutine cmp_boot

function flat(a) result(v)
real(dp), intent(in) :: a(:, :)
real(dp), allocatable :: v(:)
v = reshape(a, [size(a)])
end function flat

function ref(file, k) result(v)
! values of the line 'k n v1 ... vn' of a reference file
character(len=*), intent(in) :: file, k
real(dp), allocatable :: v(:)
character(len=:), allocatable :: line
integer :: iu, ios, nv
open (newunit=iu, file=file, status='old', action='read')
do
   call read_long_line(iu, line, ios)
   if (ios /= 0) exit
   if (len(line) > len(k)) then
      if (line(1:len(k) + 1) == k//' ') then
         read (line(len(k) + 2:), *) nv
         allocate (v(nv))
         read (line(len(k) + 2:), *) nv, v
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

end program test_significance
