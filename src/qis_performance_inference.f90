! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the numeric parts of the factsheet inference appendices:
!   qis/portfolio/reports/_performance_inference.py (compute_performance_inference,
!      _inference_views, _alpha_estimates, _latest_alpha_sample),
!   qis/portfolio/reports/_paired_performance_inference.py (compute_paired_performance_inference),
!   qis/portfolio/reports/_multi_performance_inference.py (compute_multi_performance_inference).
! Plotting, issue strings and metadata text are not translated; samples, estimates, intervals,
! eligibility rules and the sample provenance counts are. Unavailable fits are NaN.
module qis_performance_inference
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: date_range, get_annualization_factor, infer_data_periods_per_year, &
   shift_date_by_years, date_to_ymd, searchsorted_right
use qis_timeseries, only: tseries, ts_new
use qis_stats, only: norm_ppf
use qis_regression, only: newey_west_lag_rule, estimate_hac_mean, hac_mean_result, &
   estimate_hac_regression, hac_regression_result
use qis_hac, only: estimate_prewhitened_intercepts, prewhitened_intercept_result
use qis_sharpe_inference, only: sharpe_ratio_test, sharpe_ratio_test_result, &
   sharpe_difference_test, sharpe_diff_test_result, sharpe_inference_iid_normal, sharpe_inference_hac
use qis_significance, only: INTERCEPT_INFERENCE_BARTLETT_HAC, INTERCEPT_INFERENCE_PREWHITENED_AR1
use qis_multiple_testing, only: adjust_pvalues, multiple_testing_holm
use qis_backtester, only: portfolio_data_t
use qis_holdings_alpha, only: holdings_alpha_t, holdings_alpha_coverage_t, compute_holdings_alpha, &
   sample_returns, reindex_exact_rows, locate_rows, validate_alpha_coverage
implicit none
private
public :: inference_window_t, inference_path_t, inference_views_t, performance_inference_t, &
   multi_performance_inference_t, inference_views, compute_performance_inference, &
   compute_paired_performance_inference, compute_multi_performance_inference, &
   latest_alpha_sample, NAT_DATE, WINDOW_LABELS, validate_reporting_frequency

integer, parameter :: NAT_DATE = -huge(1)        ! pandas NaT
character(len=14), parameter :: WINDOW_LABELS(3) = ['Full history  ', 'Recent 5 years', &
   'Recent 3 years']

type :: inference_fit_t
   ! internal: result dict of `estimate` (primary and same-sample comparison method)
   logical :: ok = .false.
   real(dp) :: estimate, se, lower, upper, pvalue, lags, rho
   real(dp) :: c_estimate, c_se, c_lower, c_upper, c_pvalue, c_rho
end type inference_fit_t

type :: inference_window_t
   ! one row of the windows table; estimate is 'sharpe' (IID value for single Sharpe) or 'alpha'
   integer :: start_date = NAT_DATE, end_date = NAT_DATE
   integer :: n_obs = 0, n_periods = 0
   real(dp) :: years, hac_lower, hac_upper, hac_se, hac_lags
   real(dp) :: estimate, pvalue, iid_lower, iid_upper, rho
   real(dp) :: comparison_estimate, comparison_se, comparison_lower, comparison_upper, &
      comparison_pvalue, comparison_rho
end type inference_window_t

type :: inference_path_t
   ! expanding or rolling path evaluated at month-end sample dates
   integer, allocatable :: dates(:)
   real(dp), allocatable :: estimate(:), ci_lower(:), ci_upper(:)
   real(dp), allocatable :: comparison_estimate(:), comparison_lower(:), comparison_upper(:)
end type inference_path_t

type :: inference_views_t
   ! output of _inference_views: windows, paths and metadata
   type(inference_window_t) :: windows(3)
   type(inference_path_t) :: expanding, rolling
   real(dp) :: af = 0
   integer :: minimum_observations = 0, rolling_years = 0, expanding_warmup = 0  ! 0 = None
   ! single-strategy alpha sample provenance (_latest_alpha_sample)
   logical :: sample_fallback = .false.
   integer :: report_n_periods = 0, available_n_obs = 0, unavailable_n_obs = 0, &
      discarded_valid_n_obs = 0
   integer, allocatable :: excluded_start(:), excluded_end(:), excluded_n(:)
   integer, allocatable :: unavailable_start(:), unavailable_end(:), unavailable_n(:)
   logical :: trimmed = .false.                  ! leading/trailing unavailable returns trimmed
end type inference_views_t

type :: performance_inference_t
   ! PerformanceInferenceData (numeric content)
   type(inference_views_t) :: sharpe, alpha
   integer, allocatable :: return_dates(:)
   real(dp), allocatable :: returns(:, :)        ! strategy (and comparison) returns
   integer, allocatable :: alpha_dates(:)
   real(dp), allocatable :: alpha_returns(:)     ! holdings alpha or marginal alpha
   type(holdings_alpha_t), allocatable :: holdings(:)  ! diagnostics: 1 (single) or 2 (paired)
   real(dp), allocatable :: strict_alpha(:)      ! paired: strategy minus comparison strict alpha
   logical :: paired = .false., alpha_grid_valid = .true., sharpe_grid_valid = .true.
   logical :: alpha_available = .false.
end type performance_inference_t

type :: multi_performance_inference_t
   ! MultiPerformanceInferenceData: summary rows (portfolio, metric, window) in family order
   integer, allocatable :: portfolio_id(:)       ! 1-based portfolio position
   integer, allocatable :: metric(:)             ! 1 = sharpe, 2 = alpha
   integer, allocatable :: window(:)             ! 1..3 as WINDOW_LABELS
   real(dp), allocatable :: estimate(:), ci_lower(:), ci_upper(:), se(:), pvalue(:), hac_lags(:)
   real(dp), allocatable :: comparison_lower(:), comparison_upper(:), comparison_se(:), &
      comparison_pvalue(:), pvalue_holm(:)
   integer, allocatable :: start_date(:), end_date(:), n_obs(:)
   type(performance_inference_t), allocatable :: pairs(:)
   integer, allocatable :: positions(:)          ! non-base positions, in order
   integer :: base_portfolio_id = 1, family_size = 0
   integer :: adjustment_status = 0              ! 0 unavailable, 1 complete, 2 no comparisons
end type multi_performance_inference_t

contains

! ---------------------------------------------------------------- helpers

function nan_fit() result(f)
type(inference_fit_t) :: f
f%ok = .false.
f%estimate = nan(); f%se = nan(); f%lower = nan(); f%upper = nan(); f%pvalue = nan()
f%lags = nan(); f%rho = nan()
f%c_estimate = nan(); f%c_se = nan(); f%c_lower = nan(); f%c_upper = nan(); f%c_pvalue = nan()
f%c_rho = nan()
end function nan_fit

function finite_rows(x) result(f)
! _finite_rows: rows whose components are all finite
real(dp), intent(in) :: x(:, :)
logical :: f(size(x, 1))
integer :: i
do i = 1, size(x, 1)
   f(i) = all(is_finite(x(i, :)))
end do
end function finite_rows

logical function degenerate_sharpe(v)
! guards the ValueError raised for degenerate return variance by the Sharpe tests
real(dp), intent(in) :: v(:)
real(dp) :: scale, mu, sigma
scale = maxval(abs(v))
degenerate_sharpe = .true.
if (scale == 0.0_dp) return
mu = sum(v/scale)/size(v)
sigma = sqrt(sum((v/scale - mu)**2)/size(v))
degenerate_sharpe = sigma <= 10.0_dp*epsilon(1.0_dp)
end function degenerate_sharpe

logical function prewhitening_fails(y, lags)
! guards the ValueErrors of estimate_prewhitened_intercepts for an intercept-only fit
real(dp), intent(in) :: y(:)
integer, intent(in) :: lags
real(dp), allocatable :: u(:)
real(dp) :: scale, den, rho, rms
integer :: n
n = size(y)
prewhitening_fails = .true.
if (n < 3 .or. lags > n - 2) return
scale = maxval(abs(y))
if (scale == 0.0_dp) return
u = y/scale
u = u - sum(u)/n
rms = sqrt(sum(u**2)/n)
if (rms <= 1.0e-12_dp) return
u = u/maxval(abs(u))
den = sum(u(1:n - 1)**2)
if (den <= 0.0_dp) return
rho = sum(u(2:)*u(1:n - 1))/den
if (abs(rho) >= 1.0_dp) return
prewhitening_fails = .false.
end function prewhitening_fails

subroutine date_ranges(dates, mask, starts, ends, counts)
! _date_ranges: contiguous runs of masked grid positions
integer, intent(in) :: dates(:)
logical, intent(in) :: mask(:)
integer, allocatable, intent(out) :: starts(:), ends(:), counts(:)
integer :: i, k, n, first
n = 0
do i = 1, size(mask)
   if (mask(i) .and. (i == 1)) then
      n = n + 1
   else if (mask(i)) then
      if (.not. mask(i - 1)) n = n + 1
   end if
end do
allocate (starts(n), ends(n), counts(n))
k = 0
first = 0
do i = 1, size(mask)
   if (.not. mask(i)) cycle
   if (i == 1) then
      first = i
   else if (.not. mask(i - 1)) then
      first = i
   end if
   if (i == size(mask)) then
      k = k + 1; starts(k) = dates(first); ends(k) = dates(i); counts(k) = i - first + 1
   else if (.not. mask(i + 1)) then
      k = k + 1; starts(k) = dates(first); ends(k) = dates(i); counts(k) = i - first + 1
   end if
end do
end subroutine date_ranges

subroutine latest_alpha_sample(dates, x, v, i0, i1)
! _latest_alpha_sample: the latest continuous finite block [i0, i1] (empty if i1 < i0) and its
! provenance stored in v
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
type(inference_views_t), intent(inout) :: v
integer, intent(out) :: i0, i1
logical :: fin(size(x, 1)), excluded(size(x, 1))
integer :: first, stop_, i, lastgap
fin = finite_rows(x)
first = 0; stop_ = -1
do i = 1, size(fin)
   if (fin(i)) then
      if (first == 0) first = i
      stop_ = i
   end if
end do
if (first == 0) then
   first = 1; stop_ = 0
end if
lastgap = 0
do i = first, stop_
   if (.not. fin(i)) lastgap = i
end do
if (lastgap > 0) then
   i0 = lastgap + 1
else
   i0 = first
end if
i1 = stop_
excluded = .true.
if (i1 >= i0) excluded(i0:i1) = .false.
v%sample_fallback = lastgap > 0
v%report_n_periods = size(fin)
v%available_n_obs = count(fin)
v%unavailable_n_obs = count(.not. fin)
v%discarded_valid_n_obs = count(fin) - max(0, i1 - i0 + 1)
call date_ranges(dates, excluded, v%excluded_start, v%excluded_end, v%excluded_n)
call date_ranges(dates, .not. fin, v%unavailable_start, v%unavailable_end, v%unavailable_n)
end subroutine latest_alpha_sample

function alpha_estimates(data, lags, af, method, paired) result(f)
! _alpha_estimates: Bartlett HAC (hac mean, or joint HAC regression for paired) and AR(1)
! prewhitened intercept fits on the same sample; the alternate is the comparison
real(dp), intent(in) :: data(:, :)
integer, intent(in) :: lags, method
real(dp), intent(in) :: af
logical, intent(in) :: paired
type(inference_fit_t) :: f
real(dp) :: b(6), p(6)
type(hac_mean_result) :: hm
type(hac_regression_result) :: hr
type(prewhitened_intercept_result) :: pw
integer :: n
n = size(data, 1)
b = nan(); p = nan()
! Bartlett HAC
if (paired) then
   if (n > 1) then
      hr = estimate_hac_regression(data, hac_lags=lags)
      b = [af*hr%coefficients(1, 1), af*hr%hac_se(1, 1), af*hr%confidence_lower(1, 1), &
         af*hr%confidence_upper(1, 1), hr%pvalues(1, 1), nan()]
   end if
else
   if (n >= 2 .and. any(data(:, 1) /= 0.0_dp)) then
      hm = estimate_hac_mean(data(:, 1), hac_lags=lags)
      b = [af*hm%mean, af*hm%hac_se, af*hm%confidence_interval(1), af*hm%confidence_interval(2), &
         hm%pvalue, nan()]
   end if
end if
! AR(1)-prewhitened
if (.not. prewhitening_fails(data(:, 1), lags)) then
   pw = estimate_prewhitened_intercepts(data(:, 1:1), hac_lags=lags)
   p = [af*pw%estimate(1), af*pw%standard_error(1), af*pw%ci_lower_pointwise(1), &
      af*pw%ci_upper_pointwise(1), pw%pvalue_normal(1), pw%rho(1)]
end if
if (method == INTERCEPT_INFERENCE_PREWHITENED_AR1) call swap6(b, p)
f = nan_fit()
f%ok = .true.
f%estimate = b(1); f%se = b(2); f%lower = b(3); f%upper = b(4); f%pvalue = b(5); f%rho = b(6)
f%c_estimate = p(1); f%c_se = p(2); f%c_lower = p(3); f%c_upper = p(4); f%c_pvalue = p(5)
f%c_rho = p(6)
f%lags = real(lags, dp)
contains
   subroutine swap6(a, c)
   real(dp), intent(inout) :: a(6), c(6)
   real(dp) :: t(6)
   t = a; a = c; c = t
   end subroutine swap6
end function alpha_estimates

function estimate_fit(data, iid, af, minimum, alpha, paired, method) result(f)
! the `estimate` closure of _inference_views: eligibility rules and the delegated fit
real(dp), intent(in) :: data(:, :)
logical, intent(in) :: iid, alpha, paired
real(dp), intent(in) :: af
integer, intent(in) :: minimum, method
type(inference_fit_t) :: f
type(sharpe_ratio_test_result) :: sr
type(sharpe_diff_test_result) :: sd
integer :: n, lags, meth
real(dp) :: margin
f = nan_fit()
n = size(data, 1)
if (n < minimum) return
if (.not. all(is_finite(data))) return
if (iid) then
   lags = 0
else
   lags = newey_west_lag_rule(n)
end if
if (.not. iid .and. n < 5*(lags + 1)) return
if (alpha) then
   f = alpha_estimates(data, lags, af, method, paired)
else if (paired) then
   if (degenerate_sharpe(data(:, 1)) .or. degenerate_sharpe(data(:, 2))) return
   sd = sharpe_difference_test(data(:, 1), data(:, 2), n_lags=lags, af=af)
   margin = norm_ppf(0.975_dp)*sd%se_an
   f%ok = .true.
   f%estimate = sd%diff_an; f%se = sd%se_an; f%lower = sd%diff_an - margin
   f%upper = sd%diff_an + margin; f%pvalue = sd%p_value; f%lags = real(sd%n_lags, dp)
else
   if (degenerate_sharpe(data(:, 1))) return
   meth = sharpe_inference_hac
   if (iid) meth = sharpe_inference_iid_normal
   sr = sharpe_ratio_test(data(:, 1), meth, af, n_lags=lags)
   f%ok = .true.
   f%estimate = sr%sr_an; f%se = sr%se_an; f%lower = sr%ci_lower; f%upper = sr%ci_upper
   f%lags = real(sr%n_lags, dp)
end if
end function estimate_fit

subroutine calendar_window(dates, date, years, freq, minimum, k0, k1, complete)
! calendar_window: rows (k0..k1) of the history ending at position k1 after date - years, and
! whether they are exactly the complete calendar grid of that window
integer, intent(in) :: dates(:), date, years, minimum
character(len=*), intent(in) :: freq
integer, intent(out) :: k0, k1
logical, intent(out) :: complete
integer, allocatable :: expected(:)
integer :: cutoff, n
cutoff = shift_date_by_years(date, -years)
k1 = size(dates)
k0 = searchsorted_right(dates, cutoff) + 1
n = k1 - k0 + 1
complete = .false.
if (n < minimum) return
expected = date_range(cutoff + 1, date, freq)
if (size(expected) /= n) return
complete = all(expected == dates(k0:k1))
end subroutine calendar_window

subroutine fill_window(w, dates, data, f, fiid, af, alpha, paired)
! one row of the windows table
type(inference_window_t), intent(out) :: w
integer, intent(in) :: dates(:)
real(dp), intent(in) :: data(:, :)
type(inference_fit_t), intent(in) :: f, fiid
real(dp), intent(in) :: af
logical, intent(in) :: alpha, paired
integer :: n
n = size(dates)
if (n > 0) then
   w%start_date = dates(1); w%end_date = dates(n)
end if
if (alpha) then
   w%n_obs = count(finite_rows(data))
else
   w%n_obs = n
end if
w%n_periods = n
w%years = w%n_obs/af
w%hac_lower = f%lower; w%hac_upper = f%upper; w%hac_se = f%se; w%hac_lags = f%lags
w%pvalue = nan(); w%iid_lower = nan(); w%iid_upper = nan(); w%rho = nan()
w%comparison_estimate = nan(); w%comparison_se = nan(); w%comparison_lower = nan()
w%comparison_upper = nan(); w%comparison_pvalue = nan(); w%comparison_rho = nan()
if (alpha) then
   w%estimate = f%estimate; w%pvalue = f%pvalue; w%rho = f%rho
   w%comparison_estimate = f%c_estimate; w%comparison_se = f%c_se
   w%comparison_lower = f%c_lower; w%comparison_upper = f%c_upper
   w%comparison_pvalue = f%c_pvalue; w%comparison_rho = f%c_rho
else if (paired) then
   w%estimate = f%estimate; w%pvalue = f%pvalue
else
   w%estimate = fiid%estimate; w%iid_lower = fiid%lower; w%iid_upper = fiid%upper
end if
end subroutine fill_window

! ---------------------------------------------------------------- _inference_views

function inference_views(dates, x, freq, end_date, alpha, paired, alpha_inference, &
   include_paths) result(v)
! _inference_views: full / recent 5y / recent 3y windows and month-end expanding and calendar
! rolling paths of the arithmetic Sharpe (x one column), paired Sharpe difference (two columns)
! or annualised mean alpha (alpha) with HAC intervals; single alpha uses the latest continuous
! sample for the history and expanding views
integer, intent(in) :: dates(:), end_date
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: freq
logical, intent(in), optional :: alpha, paired, include_paths
integer, intent(in), optional :: alpha_inference
type(inference_views_t) :: v
logical :: is_alpha, is_paired, paths, complete
integer :: method, n, minimum, normal, warmup, i, j, i0, i1, k0, k1, ne, ny, y, m, d, ym, ym2
integer :: cands(3), ncand, cutoff, first, last
integer, allocatable :: od(:), sd(:), wd(:), endpoints(:)
real(dp), allocatable :: ox(:, :), sx(:, :), wx(:, :)
logical, allocatable :: fin(:)
real(dp) :: af
type(inference_fit_t) :: f, fiid
is_alpha = .false.; if (present(alpha)) is_alpha = alpha
is_paired = .false.; if (present(paired)) is_paired = paired
paths = .true.; if (present(include_paths)) paths = include_paths
method = INTERCEPT_INFERENCE_BARTLETT_HAC
if (present(alpha_inference)) method = alpha_inference
if (method /= INTERCEPT_INFERENCE_BARTLETT_HAC .and. method /= INTERCEPT_INFERENCE_PREWHITENED_AR1) &
   call qis_error('alpha_inference must be an InterceptInference member')
af = get_annualization_factor(freq)
minimum = max(24, ceiling(2.0_dp*af))
v%af = af
v%minimum_observations = minimum
n = size(dates)
if (is_alpha .and. .not. is_paired .and. n > 0) then
   od = date_range(dates(1), dates(n), freq)
   ox = reindex_exact_rows(dates, x, od)
else
   od = dates
   ox = x
end if
fin = finite_rows(ox)
first = 0; last = -1
do i = 1, size(fin)
   if (fin(i)) then
      if (first == 0) first = i
      last = i
   end if
end do
if (first == 0) then
   first = 1; last = 0
end if
v%trimmed = (last - first + 1) /= size(od)
wd = od(first:last)
wx = ox(first:last, :)
if (is_alpha .and. .not. is_paired) then
   call latest_alpha_sample(od, ox, v, i0, i1)
   sd = od(i0:i1)
   sx = ox(i0:i1, :)
else
   sd = wd
   sx = wx
end if
! fixed windows
do j = 1, 3
   if (j == 1) then
      k0 = 1; k1 = size(sd)
      f = estimate_fit(sx, .false., af, minimum, is_alpha, is_paired, method)
      fiid = nan_fit()
      if (.not. (is_alpha .or. is_paired)) fiid = estimate_fit(sx, .true., af, minimum, is_alpha, &
         is_paired, method)
      call fill_window(v%windows(j), sd, sx, f, fiid, af, is_alpha, is_paired)
   else
      ny = merge(5, 3, j == 2)
      cutoff = shift_date_by_years(end_date, -ny)
      k0 = searchsorted_right(wd, cutoff) + 1
      k1 = size(wd)
      f = estimate_fit(wx(k0:k1, :), .false., af, minimum, is_alpha, is_paired, method)
      fiid = nan_fit()
      if (.not. (is_alpha .or. is_paired)) fiid = estimate_fit(wx(k0:k1, :), .true., af, minimum, &
         is_alpha, is_paired, method)
      call fill_window(v%windows(j), wd(k0:k1), wx(k0:k1, :), f, fiid, af, is_alpha, is_paired)
   end if
end do
! paths
normal = max(minimum, ceiling(3.0_dp*af))
if (size(sd) >= normal) then
   warmup = normal
else
   warmup = minimum
end if
v%expanding_warmup = warmup
if (af == 4.0_dp) then
   cands(1) = 6; ncand = 1
else
   cands = [5, 3, 2]; ncand = 3
end if
v%rolling_years = 0
do j = 1, ncand
   call calendar_window(sd, end_date, cands(j), freq, minimum, k0, k1, complete)
   if (complete) then
      v%rolling_years = cands(j)
      exit
   end if
end do
! month-end endpoints of the sample
allocate (endpoints(size(sd)))
ne = 0
if (paths) then
   do i = 1, size(sd)
      call date_to_ymd(sd(i), y, m, d)
      ym = 12*y + m
      if (i < size(sd)) then
         call date_to_ymd(sd(i + 1), y, m, d)
         ym2 = 12*y + m
      else
         ym2 = ym + 1
      end if
      if (ym2 /= ym) then
         ne = ne + 1; endpoints(ne) = i
      end if
   end do
end if
call init_path(v%expanding, ne)
call init_path(v%rolling, ne)
do i = 1, ne
   i1 = endpoints(i)
   if (i1 >= warmup) then
      f = estimate_fit(sx(1:i1, :), .false., af, minimum, is_alpha, is_paired, method)
      call push_path(v%expanding, sd(i1), f)
   end if
   if (v%rolling_years > 0) then
      call calendar_window(sd(1:i1), sd(i1), v%rolling_years, freq, minimum, k0, k1, complete)
      if (complete) then
         f = estimate_fit(sx(k0:k1, :), .false., af, minimum, is_alpha, is_paired, method)
         call push_path(v%rolling, sd(i1), f)
      end if
   end if
end do
call trim_path(v%expanding)
call trim_path(v%rolling)
end function inference_views

subroutine init_path(p, n)
type(inference_path_t), intent(inout) :: p
integer, intent(in) :: n
allocate (p%dates(0:n), p%estimate(n), p%ci_lower(n), p%ci_upper(n), &
   p%comparison_estimate(n), p%comparison_lower(n), p%comparison_upper(n))
p%dates(0) = 0     ! element 0 is the running count
end subroutine init_path

subroutine push_path(p, date, f)
type(inference_path_t), intent(inout) :: p
integer, intent(in) :: date
type(inference_fit_t), intent(in) :: f
integer :: k
k = p%dates(0) + 1
p%dates(0) = k
p%dates(k) = date
p%estimate(k) = f%estimate; p%ci_lower(k) = f%lower; p%ci_upper(k) = f%upper
p%comparison_estimate(k) = f%c_estimate; p%comparison_lower(k) = f%c_lower
p%comparison_upper(k) = f%c_upper
end subroutine push_path

subroutine trim_path(p)
type(inference_path_t), intent(inout) :: p
integer :: k
integer, allocatable :: d(:)
k = p%dates(0)
d = p%dates(1:k)
call move_alloc(d, p%dates)
p%estimate = p%estimate(1:k); p%ci_lower = p%ci_lower(1:k); p%ci_upper = p%ci_upper(1:k)
p%comparison_estimate = p%comparison_estimate(1:k)
p%comparison_lower = p%comparison_lower(1:k)
p%comparison_upper = p%comparison_upper(1:k)
end subroutine trim_path

! ---------------------------------------------------------------- appendix drivers

logical function validate_reporting_frequency(dates, freq) result(ok)
! validate_reporting_frequency (config.py) as a predicate: the reporting frequency must not be
! finer than the native sampling of the data
integer, intent(in) :: dates(:)
character(len=*), intent(in) :: freq
ok = .false.
if (size(dates) < 3) return
ok = get_annualization_factor(freq) <= infer_data_periods_per_year(dates)
end function validate_reporting_frequency

subroutine compute_performance_inference(nav_dates, nav, benchmark_prices, start_date, end_date, &
   freq, res, rate_dates, rates, instrument_prices, weight_dates, weights, freq_beta, &
   factor_beta_span, alpha_inference, alpha_coverage)
! compute_performance_inference: Sharpe appendix on freq and holdings-alpha appendix on
! freq_beta (default freq) against the first benchmark column (factor_beta_span default 52)
integer, intent(in) :: nav_dates(:), start_date, end_date
real(dp), intent(in) :: nav(:)
type(tseries), intent(in) :: benchmark_prices
character(len=*), intent(in) :: freq
type(performance_inference_t), intent(out) :: res
integer, intent(in), optional :: rate_dates(:), weight_dates(:), factor_beta_span, alpha_inference
real(dp), intent(in), optional :: rates(:), weights(:, :)
type(tseries), intent(in), optional :: instrument_prices
character(len=*), intent(in), optional :: freq_beta
type(holdings_alpha_coverage_t), intent(in), optional :: alpha_coverage
integer, allocatable :: rows(:), ad(:), bd(:)
real(dp), allocatable :: ax(:, :), bx(:, :), bref(:, :)
character(len=:), allocatable :: afreq
integer :: endd, alpha_end, span
real(dp) :: nav2(size(nav), 1)
span = 52
if (present(factor_beta_span)) span = factor_beta_span
afreq = freq
if (present(freq_beta)) afreq = freq_beta
if (present(alpha_coverage) .and. present(weights)) call validate_alpha_coverage(alpha_coverage, size(weights, 2))
nav2(:, 1) = nav
rows = locate_rows(nav_dates, start_date, end_date)
if (.not. validate_reporting_frequency(nav_dates(rows), freq)) &
   call qis_error('reporting_frequency is finer than the input data sampling frequency')
call sample_returns(nav_dates, nav2, freq, res%return_dates, res%returns, start_date, end_date, &
   rate_dates, rates)
if (size(res%return_dates) > 0) then
   endd = res%return_dates(size(res%return_dates))
else
   endd = end_date
end if
res%sharpe = inference_views(res%return_dates, res%returns, freq, endd)
res%alpha_grid_valid = validate_reporting_frequency(nav_dates(rows), afreq)
if (res%alpha_grid_valid) then
   call sample_returns(nav_dates, nav2, afreq, ad, ax, start_date, end_date, rate_dates, rates)
else
   allocate (ad(0), ax(0, 1))
end if
if (size(ad) > 0) then
   alpha_end = ad(size(ad))
else
   alpha_end = endd
end if
res%alpha_dates = ad
allocate (res%alpha_returns(size(ad)))
res%alpha_returns = nan()
if (res%alpha_grid_valid .and. size(benchmark_prices%dates) > 0 .and. present(instrument_prices) &
   .and. present(weights)) then
   call sample_returns(benchmark_prices%dates, benchmark_prices%x(:, 1:1), afreq, bd, bx, &
      start_date, end_date, rate_dates, rates)
   bref = reindex_exact_rows(bd, bx, ad)
   allocate (res%holdings(1))
   call compute_holdings_alpha(instrument_prices, weight_dates, weights, &
      ts_new(benchmark_prices%dates, benchmark_prices%x(:, 1:1)), ad, ax(:, 1), bref(:, 1), afreq, &
      span, res%holdings(1), alpha_coverage)
   res%alpha_returns = res%holdings(1)%alpha
   res%alpha_available = .true.
end if
res%alpha = inference_views(ad, reshape(res%alpha_returns, [size(ad), 1]), afreq, alpha_end, &
   alpha=.true., alpha_inference=alpha_inference)
end subroutine compute_performance_inference

subroutine outer_join_navs(p1, p2, dates, navs)
! pd.concat({Strategy, Comparison} navs, axis=1, sort=True)
type(portfolio_data_t), intent(in) :: p1, p2
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: navs(:, :)
integer, allocatable :: all_(:)
integer :: i, n, k
all_ = [p1%dates, p2%dates]
call sort_int(all_)
n = 0
do i = 1, size(all_)
   if (i > 1) then
      if (all_(i) == all_(i - 1)) cycle
   end if
   n = n + 1; all_(n) = all_(i)
end do
dates = all_(1:n)
allocate (navs(n, 2))
navs = nan()
do i = 1, size(p1%dates)
   k = searchsorted_right(dates, p1%dates(i)); navs(k, 1) = p1%nav(i)
end do
do i = 1, size(p2%dates)
   k = searchsorted_right(dates, p2%dates(i)); navs(k, 2) = p2%nav(i)
end do
end subroutine outer_join_navs

subroutine sort_int(a)
integer, intent(inout) :: a(:)
integer :: i, j, t
do i = 2, size(a)
   t = a(i); j = i - 1
   do while (j >= 1)
      if (a(j) <= t) exit
      a(j + 1) = a(j); j = j - 1
   end do
   a(j + 1) = t
end do
end subroutine sort_int

subroutine compute_paired_performance_inference(strategy, comparison, benchmark_prices, &
   start_date, end_date, freq, res, rate_dates, rates, freq_beta, factor_beta_span, &
   alpha_inference, alpha_coverage, include_paths)
! compute_paired_performance_inference: paired Sharpe difference (strategy minus comparison) on
! freq and marginal holdings alpha on freq_beta (default 'B', span default 260) against the
! first benchmark column; start_date / end_date absent = open
type(portfolio_data_t), intent(in) :: strategy, comparison
type(tseries), intent(in) :: benchmark_prices
character(len=*), intent(in) :: freq
type(performance_inference_t), intent(out) :: res
integer, intent(in), optional :: start_date, end_date, rate_dates(:), factor_beta_span, alpha_inference
real(dp), intent(in), optional :: rates(:)
character(len=*), intent(in), optional :: freq_beta
type(holdings_alpha_coverage_t), intent(in), optional :: alpha_coverage
logical, intent(in), optional :: include_paths
integer, allocatable :: nd(:), ad(:), bd(:)
real(dp), allocatable :: navs(:, :), ax(:, :), bx(:, :), market(:, :), comps(:, :)
character(len=:), allocatable :: afreq
integer :: endd, alpha_end, span, k
logical :: ok
type(portfolio_data_t) :: pk
span = 260
if (present(factor_beta_span)) span = factor_beta_span
afreq = 'B'
if (present(freq_beta)) afreq = freq_beta
res%paired = .true.
call outer_join_navs(strategy, comparison, nd, navs)
ok = validate_reporting_frequency(strategy%dates(locate_rows(strategy%dates, start_date, end_date)), freq) &
   .and. validate_reporting_frequency(comparison%dates(locate_rows(comparison%dates, start_date, end_date)), freq)
res%sharpe_grid_valid = ok
if (ok) then
   call sample_returns(nd, navs, freq, res%return_dates, res%returns, start_date, end_date, &
      rate_dates, rates)
else
   allocate (res%return_dates(0), res%returns(0, 2))
end if
if (size(res%return_dates) > 0) then
   endd = res%return_dates(size(res%return_dates))
else if (present(end_date)) then
   endd = end_date
else
   endd = nd(size(nd))
end if
res%sharpe = inference_views(res%return_dates, res%returns, freq, endd, paired=.true., &
   include_paths=include_paths)
ok = validate_reporting_frequency(strategy%dates(locate_rows(strategy%dates, start_date, end_date)), afreq) &
   .and. validate_reporting_frequency(comparison%dates(locate_rows(comparison%dates, start_date, end_date)), afreq)
res%alpha_grid_valid = ok
if (ok) then
   call sample_returns(nd, navs, afreq, ad, ax, start_date, end_date, rate_dates, rates)
else
   allocate (ad(0), ax(0, 2))
end if
if (size(ad) > 0) then
   alpha_end = ad(size(ad))
else
   alpha_end = endd
end if
allocate (comps(size(ad), 2))
comps = nan()
if (size(benchmark_prices%dates) > 0 .and. ok) then
   call sample_returns(benchmark_prices%dates, benchmark_prices%x(:, 1:1), afreq, bd, bx, &
      start_date, end_date, rate_dates, rates)
   market = reindex_exact_rows(bd, bx, ad)
   allocate (res%holdings(2))
   do k = 1, 2
      if (k == 1) then
         pk = strategy
      else
         pk = comparison
      end if
      call compute_holdings_alpha(ts_new(pk%dates, pk%prices), pk%dates, pk%weights, &
         ts_new(benchmark_prices%dates, benchmark_prices%x(:, 1:1)), ad, ax(:, k), market(:, 1), &
         afreq, span, res%holdings(k), alpha_coverage)
      comps(:, k) = res%holdings(k)%alpha
   end do
   res%strict_alpha = res%holdings(1)%strict_alpha - res%holdings(2)%strict_alpha
   res%alpha_available = .true.
end if
res%alpha_dates = ad
res%alpha_returns = comps(:, 1) - comps(:, 2)
res%alpha = inference_views(ad, reshape(res%alpha_returns, [size(ad), 1]), afreq, alpha_end, &
   alpha=.true., paired=.true., alpha_inference=alpha_inference, include_paths=include_paths)
end subroutine compute_paired_performance_inference

subroutine compute_multi_performance_inference(portfolios, benchmark_prices, res, &
   base_portfolio_id, start_date, end_date, freq, rate_dates, rates, freq_beta, &
   factor_beta_span, alpha_inference, alpha_coverage, include_paths)
! compute_multi_performance_inference: paired appendices of every portfolio against the base
! (1-based base_portfolio_id, default 1) and one Holm family over all portfolios, both metrics
! and the three windows; Holm values stay NaN unless every raw p-value is finite. Absent
! start/end dates use the union NAV boundaries; freq default 'ME', freq_beta 'B', span 260
type(portfolio_data_t), intent(in) :: portfolios(:)
type(tseries), intent(in) :: benchmark_prices
type(multi_performance_inference_t), intent(out) :: res
integer, intent(in), optional :: base_portfolio_id, start_date, end_date, rate_dates(:), &
   factor_beta_span, alpha_inference
real(dp), intent(in), optional :: rates(:)
character(len=*), intent(in), optional :: freq, freq_beta
type(holdings_alpha_coverage_t), intent(in), optional :: alpha_coverage
logical, intent(in), optional :: include_paths
character(len=:), allocatable :: fr
integer :: base, np, i, k, metric, w, row, sd_, ed_
type(inference_window_t) :: win
fr = 'ME'
if (present(freq)) fr = freq
base = 1
if (present(base_portfolio_id)) base = base_portfolio_id
np = size(portfolios)
if (base < 1 .or. base > np) call qis_error('base_portfolio_id must be a valid portfolio position')
res%base_portfolio_id = base
res%positions = pack([(i, i=1, np)], [(i /= base, i=1, np)])
res%family_size = 6*size(res%positions)
if (present(start_date)) then
   sd_ = start_date
else
   sd_ = minval([(portfolios(i)%dates(1), i=1, np)])
end if
if (present(end_date)) then
   ed_ = end_date
else
   ed_ = maxval([(portfolios(i)%dates(size(portfolios(i)%dates)), i=1, np)])
end if
allocate (res%pairs(size(res%positions)))
allocate (res%portfolio_id(res%family_size), res%metric(res%family_size), res%window(res%family_size), &
   res%estimate(res%family_size), res%ci_lower(res%family_size), res%ci_upper(res%family_size), &
   res%se(res%family_size), res%pvalue(res%family_size), res%hac_lags(res%family_size), &
   res%comparison_lower(res%family_size), res%comparison_upper(res%family_size), &
   res%comparison_se(res%family_size), res%comparison_pvalue(res%family_size), &
   res%pvalue_holm(res%family_size), res%start_date(res%family_size), &
   res%end_date(res%family_size), res%n_obs(res%family_size))
row = 0
do k = 1, size(res%positions)
   i = res%positions(k)
   call compute_paired_performance_inference(portfolios(i), portfolios(base), benchmark_prices, &
      sd_, ed_, fr, res%pairs(k), rate_dates, rates, freq_beta, factor_beta_span, &
      alpha_inference, alpha_coverage, include_paths)
   do metric = 1, 2
      do w = 1, 3
         row = row + 1
         if (metric == 1) then
            win = res%pairs(k)%sharpe%windows(w)
         else
            win = res%pairs(k)%alpha%windows(w)
         end if
         res%portfolio_id(row) = i; res%metric(row) = metric; res%window(row) = w
         res%estimate(row) = win%estimate; res%ci_lower(row) = win%hac_lower
         res%ci_upper(row) = win%hac_upper; res%se(row) = win%hac_se
         res%pvalue(row) = win%pvalue; res%start_date(row) = win%start_date
         res%end_date(row) = win%end_date; res%n_obs(row) = win%n_obs
         res%hac_lags(row) = win%hac_lags
         res%comparison_lower(row) = win%comparison_lower
         res%comparison_upper(row) = win%comparison_upper
         res%comparison_se(row) = win%comparison_se
         res%comparison_pvalue(row) = win%comparison_pvalue
      end do
   end do
end do
res%pvalue_holm = nan()
if (size(res%positions) == 0) then
   res%adjustment_status = 2
else if (all(is_finite(res%pvalue))) then
   call adjust_pvalues(res%pvalue, res%pvalue_holm, method=multiple_testing_holm)
   res%adjustment_status = 1
else
   res%adjustment_status = 0
end if
end subroutine compute_multi_performance_inference

end module qis_performance_inference
