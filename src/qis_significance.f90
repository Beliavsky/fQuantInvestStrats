! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/significance.py: explicit-family HAC tests of return means,
! multi-factor regression alphas and paired candidate-minus-benchmark Sharpe differences,
! with Holm / BHY multiplicity adjustment of the family p-values.
!
! Conventions of this translation:
! - returns(t, m): rows = the common complete sample (no NaN), columns = hypotheses.
! - The pandas calendar validation (sampling_frequency / expected_index, _validate_calendar)
!   and the descriptive metadata strings (family_id, return_basis, cost_basis, units) are not
!   translated: the caller passes the complete rows of the declared calendar.
! - hac_lags: absent = 3 (Python default), negative = None (newey_west_lag_rule(T)).
! - af absent = None (per-period display).
! - method: multiple_testing_holm / multiple_testing_bhy of qis_multiple_testing.
module qis_significance
use qis_kinds, only: dp, nan, is_finite, qis_error, str
use qis_stats, only: norm_ppf
use qis_regression, only: hac_regression_result, estimate_hac_regression, newey_west_lag_rule
use qis_hac, only: prewhitened_intercept_result, estimate_prewhitened_intercepts, degeneracy_rtol
use qis_multiple_testing, only: adjust_pvalues, multiple_testing_holm
use qis_sharpe_inference, only: sharpe_diff_test_result, sharpe_difference_test
implicit none
private
public :: INTERCEPT_INFERENCE_BARTLETT_HAC, INTERCEPT_INFERENCE_PREWHITENED_AR1, &
   TEST_MEAN, TEST_ALPHA, TEST_SHARPE_DIFFERENCE, significance_result, &
   compute_mean_significance, compute_alpha_significance, compute_sharpe_significance, &
   compute_intercept_significance

! InterceptInference
integer, parameter :: INTERCEPT_INFERENCE_BARTLETT_HAC = 1    ! 'bartlett_hac'
integer, parameter :: INTERCEPT_INFERENCE_PREWHITENED_AR1 = 2  ! 'prewhitened_ar1'
! metadata 'test'
integer, parameter :: TEST_MEAN = 1, TEST_ALPHA = 2, TEST_SHARPE_DIFFERENCE = 3

! SignificanceResult: the table columns are per-hypothesis arrays; rho is allocated for
! prewhitened inference, sharpe_candidate / sharpe_benchmark for the Sharpe family
type :: significance_result
   real(dp), allocatable :: estimate(:), hac_se(:), statistic(:), pvalue_raw(:), &
      pvalue_adjusted(:), ci_lower_pointwise(:), ci_upper_pointwise(:)
   logical, allocatable :: reject(:)
   real(dp), allocatable :: rho(:), sharpe_candidate(:), sharpe_benchmark(:)
   ! metadata
   integer :: test = 0, nobs = 0, n_parameters = 0, hac_lags = 0, method = 0, inference = 0
   integer :: hac_lags_requested = 3        ! negative = None
   real(dp) :: confidence_level = 0.95_dp, significance_level = 0.05_dp
   real(dp) :: af = 1.0_dp                  ! display factor (1 when Python af is None)
   logical :: annualised = .false.
   character(len=4) :: error_control = ''   ! 'FWER' or 'FDR'
end type significance_result

contains

real(dp) function check_level(cl)
real(dp), intent(in) :: cl
if (.not. is_finite(cl) .or. .not. (cl > 0.0_dp .and. cl < 1.0_dp)) &
   call qis_error('confidence_level must be between zero and one')
check_level = cl
end function check_level

integer function resolve_lags(hac_lags, nobs) result(lags)
! hac_lags absent = 3, negative = None -> newey_west_lag_rule(T); must lie in [0, T-1]
integer, intent(in), optional :: hac_lags
integer, intent(in) :: nobs
lags = 3
if (present(hac_lags)) then
   if (hac_lags < 0) then
      lags = newey_west_lag_rule(nobs)
   else
      lags = hac_lags
   end if
end if
if (lags < 0 .or. lags >= nobs) &
   call qis_error('hac_lags must be an integer in [0, '//str(nobs - 1)//'], got '//str(lags))
end function resolve_lags

function compute_intercept_significance(returns, factors, hac_lags, confidence_level, method, &
   significance_level, af, inference) result(r)
! _compute_intercept_significance: one common-sample equal-weight Bartlett-HAC fit of every
! column (rescaled by its maximum absolute value) on an intercept and the optional factors;
! the intercept family is tested against zero with a normal reference and adjusted jointly
real(dp), intent(in) :: returns(:, :)
real(dp), intent(in), optional :: factors(:, :)
integer, intent(in), optional :: hac_lags, method, inference
real(dp), intent(in), optional :: confidence_level, significance_level, af
type(significance_result) :: r
type(hac_regression_result) :: fit
type(prewhitened_intercept_result) :: pw
real(dp), allocatable :: y_scale(:), ny(:, :), x_scale(:), nx(:, :), design(:, :), resid(:, :), &
   rms(:), coef(:), se(:), prob(:), lo(:), hi(:)
logical, allocatable :: invalid(:)
real(dp) :: cl, disp
integer :: nobs, m, j, lags, inf
cl = 0.95_dp; if (present(confidence_level)) cl = confidence_level
cl = check_level(cl)
inf = INTERCEPT_INFERENCE_BARTLETT_HAC; if (present(inference)) inf = inference
if (inf /= INTERCEPT_INFERENCE_BARTLETT_HAC .and. inf /= INTERCEPT_INFERENCE_PREWHITENED_AR1) &
   call qis_error('inference must be an InterceptInference member')
disp = 1.0_dp
r%annualised = present(af)
if (present(af)) then
   if (.not. is_finite(af)) call qis_error('af must be finite')
   disp = af
end if
if (disp <= 0.0_dp) call qis_error('af must be positive')
nobs = size(returns, 1); m = size(returns, 2)
if (nobs == 0 .or. m == 0) call qis_error('returns must be a nonempty DataFrame')
if (.not. all(is_finite(returns))) call qis_error('returns must be complete and finite')
if (present(factors)) then
   if (size(factors, 1) == 0 .or. size(factors, 2) == 0) &
      call qis_error('factors must be a nonempty DataFrame')
   if (size(factors, 1) /= nobs) &
      call qis_error('returns and factors must have identical indexes in the same order')
   if (.not. all(is_finite(factors))) call qis_error('factors must be complete and finite')
   r%n_parameters = 1 + size(factors, 2)
   r%test = TEST_ALPHA
else
   r%n_parameters = 1
   r%test = TEST_MEAN
end if
if (nobs < 24 .or. nobs <= r%n_parameters) call qis_error('require at least 24 observations '// &
   'and T > k; got T='//str(nobs)//', k='//str(r%n_parameters))
lags = resolve_lags(hac_lags, nobs)

allocate (y_scale(m))
do j = 1, m
   y_scale(j) = maxval(abs(returns(:, j)))
end do
if (any(y_scale == 0.0_dp)) call qis_error('degenerate zero responses')
ny = returns/spread(y_scale, 1, nobs)
allocate (design(nobs, r%n_parameters))
design(:, 1) = 1.0_dp
if (present(factors)) then
   allocate (x_scale(size(factors, 2)))
   do j = 1, size(factors, 2)
      x_scale(j) = maxval(abs(factors(:, j)))
   end do
   if (any(x_scale == 0.0_dp)) call qis_error('constant zero factors')
   nx = factors/spread(x_scale, 1, nobs)
   design(:, 2:) = nx
   fit = estimate_hac_regression(ny, nx, hac_lags=lags, confidence_level=cl)
else
   fit = estimate_hac_regression(ny, hac_lags=lags, confidence_level=cl)
end if
resid = ny - matmul(design, fit%coefficients)
allocate (rms(m))
do j = 1, m
   rms(j) = sqrt(sum(resid(:, j)**2)/nobs)
end do
coef = fit%coefficients(1, :)
se = fit%hac_se(1, :)
prob = fit%pvalues(1, :)
lo = fit%confidence_lower(1, :)
hi = fit%confidence_upper(1, :)
if (inf == INTERCEPT_INFERENCE_PREWHITENED_AR1) then
   if (present(factors)) then
      pw = estimate_prewhitened_intercepts(ny, nx, hac_lags=lags, confidence_level=cl)
   else
      pw = estimate_prewhitened_intercepts(ny, hac_lags=lags, confidence_level=cl)
   end if
   se = pw%standard_error
   prob = pw%pvalue_normal
   lo = pw%ci_lower_pointwise
   hi = pw%ci_upper_pointwise
   r%rho = pw%rho
end if
invalid = rms <= degeneracy_rtol .or. se <= degeneracy_rtol .or. .not. is_finite(rms) .or. &
   .not. is_finite(se)
if (any(invalid)) call qis_error('degenerate residuals or HAC standard errors relative to '// &
   'response scale')

r%method = multiple_testing_holm; if (present(method)) r%method = method
r%significance_level = 0.05_dp; if (present(significance_level)) r%significance_level = significance_level
allocate (r%pvalue_adjusted(m), r%reject(m))
call adjust_pvalues(prob, r%pvalue_adjusted, r%reject, r%method, r%significance_level, &
   r%error_control)
r%estimate = coef*y_scale*disp
r%hac_se = se*y_scale*disp
r%ci_lower_pointwise = lo*y_scale*disp
r%ci_upper_pointwise = hi*y_scale*disp
if (.not. all(is_finite(r%estimate)) .or. .not. all(is_finite(r%hac_se)) .or. &
   .not. all(is_finite(r%ci_lower_pointwise)) .or. .not. all(is_finite(r%ci_upper_pointwise)) &
   .or. any(r%hac_se <= 0.0_dp)) &
   call qis_error('display units produce non-finite values or zero standard errors')
r%statistic = coef/se
r%pvalue_raw = prob
r%nobs = fit%nobs
r%hac_lags = fit%hac_lags
r%hac_lags_requested = 3; if (present(hac_lags)) r%hac_lags_requested = hac_lags
r%confidence_level = cl
r%af = disp
r%inference = inf
end function compute_intercept_significance

function compute_mean_significance(returns, hac_lags, confidence_level, method, &
   significance_level, af, inference) result(r)
! compute_mean_significance: test each return mean against zero on one common sample
real(dp), intent(in) :: returns(:, :)
integer, intent(in), optional :: hac_lags, method, inference
real(dp), intent(in), optional :: confidence_level, significance_level, af
type(significance_result) :: r
r = compute_intercept_significance(returns, hac_lags=hac_lags, &
   confidence_level=confidence_level, method=method, significance_level=significance_level, &
   af=af, inference=inference)
end function compute_mean_significance

function compute_alpha_significance(returns, factors, hac_lags, confidence_level, method, &
   significance_level, af, inference) result(r)
! compute_alpha_significance: test the intercepts of returns on all supplied factors
real(dp), intent(in) :: returns(:, :), factors(:, :)
integer, intent(in), optional :: hac_lags, method, inference
real(dp), intent(in), optional :: confidence_level, significance_level, af
type(significance_result) :: r
r = compute_intercept_significance(returns, factors, hac_lags, confidence_level, method, &
   significance_level, af, inference)
end function compute_alpha_significance

function compute_sharpe_significance(returns, benchmark, hac_lags, confidence_level, method, &
   significance_level, af) result(r)
! compute_sharpe_significance: paired candidate-minus-benchmark arithmetic Sharpe differences
! (sharpe_difference_test per column against one fixed benchmark), adjusted as one family
real(dp), intent(in) :: returns(:, :), benchmark(:)
integer, intent(in), optional :: hac_lags, method
real(dp), intent(in), optional :: confidence_level, significance_level, af
type(significance_result) :: r
type(sharpe_diff_test_result) :: paired
real(dp) :: cl, ppy, crit
real(dp), allocatable :: p(:)
integer :: nobs, m, j, lags
cl = 0.95_dp; if (present(confidence_level)) cl = confidence_level
cl = check_level(cl)
ppy = 1.0_dp
r%annualised = present(af)
if (present(af)) then
   if (.not. is_finite(af)) call qis_error('af must be finite')
   ppy = af
end if
if (ppy <= 0.0_dp) call qis_error('af must be positive')
nobs = size(returns, 1); m = size(returns, 2)
if (nobs == 0 .or. m == 0) call qis_error('returns must be a nonempty DataFrame')
if (.not. all(is_finite(returns))) call qis_error('returns must be complete and finite')
if (size(benchmark) /= nobs) &
   call qis_error('returns and benchmark must have identical indexes in the same order')
if (.not. all(is_finite(benchmark))) call qis_error('benchmark must be complete and finite')
if (nobs < 24) call qis_error('require at least 24 observations, got T='//str(nobs))
lags = resolve_lags(hac_lags, nobs)
allocate (p(m), r%estimate(m), r%hac_se(m), r%statistic(m), r%sharpe_candidate(m), &
   r%sharpe_benchmark(m))
do j = 1, m
   paired = sharpe_difference_test(returns(:, j), benchmark, n_lags=lags, af=ppy)
   if (paired%n_obs /= nobs .or. paired%n_lags /= lags) &
      call qis_error('paired test changed the common sample or lags for column '//str(j))
   p(j) = paired%p_value
   r%estimate(j) = paired%diff_an
   r%hac_se(j) = paired%se_an
   r%statistic(j) = paired%t_stat
   r%sharpe_candidate(j) = paired%sr1_an
   r%sharpe_benchmark(j) = paired%sr2_an
end do
r%method = multiple_testing_holm; if (present(method)) r%method = method
r%significance_level = 0.05_dp; if (present(significance_level)) r%significance_level = significance_level
allocate (r%pvalue_adjusted(m), r%reject(m))
call adjust_pvalues(p, r%pvalue_adjusted, r%reject, r%method, r%significance_level, &
   r%error_control)
r%pvalue_raw = p
crit = norm_ppf(0.5_dp + 0.5_dp*cl)
r%ci_lower_pointwise = r%estimate - crit*r%hac_se
r%ci_upper_pointwise = r%estimate + crit*r%hac_se
if (.not. (all(is_finite(r%estimate)) .and. all(is_finite(r%hac_se)) .and. &
   all(is_finite(r%statistic)) .and. all(is_finite(r%ci_lower_pointwise)) .and. &
   all(is_finite(r%ci_upper_pointwise)) .and. all(is_finite(r%sharpe_candidate)) .and. &
   all(is_finite(r%sharpe_benchmark)))) &
   call qis_error('Sharpe display or inference contains non-finite values')
r%test = TEST_SHARPE_DIFFERENCE
r%nobs = nobs
r%hac_lags = lags
r%hac_lags_requested = 3; if (present(hac_lags)) r%hac_lags_requested = hac_lags
r%confidence_level = cl
r%af = ppy
end function compute_sharpe_significance

end module qis_significance
