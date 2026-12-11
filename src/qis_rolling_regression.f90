! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/utils/rolling_regression.py: point-in-time expanding or trailing-window
! samples, each fitted by the shared equal-weight / EWMA Bartlett-HAC regression kernel.
! Dates are row numbers here: the pandas calendar validation (sampling_frequency /
! expected_index), and time_period selection are replaced by the caller passing complete
! rows and, optionally, the output rows fit_rows.
module qis_rolling_regression
use qis_kinds, only: dp, nan, is_finite, qis_error, str
use qis_regression, only: hac_regression_result, estimate_hac_regression
implicit none
private
public :: rolling_hac_regression_result, estimate_rolling_hac_regression, &
   rolling_hac_status_warmup, rolling_hac_status_fitted

! RollingHacStatus
integer, parameter :: rolling_hac_status_warmup = 1   ! 'warmup'
integer, parameter :: rolling_hac_status_fitted = 2   ! 'fitted'

! RollingHacRegressionResult: statistics are (output row, column) with columns ordered
! (equation, parameter), index (e-1)*k + p, the intercept being parameter 1
type :: rolling_hac_regression_result
   integer, allocatable :: fit_rows(:)
   real(dp), allocatable :: coefficients(:, :), hac_se(:, :), pvalues(:, :)
   real(dp), allocatable :: confidence_lower(:, :), confidence_upper(:, :)
   ! diagnostics; requested_start is 0 (NaT) when the window starts before the history
   integer, allocatable :: requested_start(:), requested_end(:), actual_start(:), actual_end(:)
   integer, allocatable :: nobs(:), status(:)
   real(dp), allocatable :: effective_nobs(:), hac_lags(:)
   integer :: window = 0          ! 0 = None (expanding)
   real(dp) :: span = 0           ! NaN = None (equal weights)
   real(dp), allocatable :: parameter_covariance(:, :, :)   ! (mk, mk, output row), if requested
   real(dp) :: confidence_level = 0
end type rolling_hac_regression_result

contains

function estimate_rolling_hac_regression(y, x, window, span, min_periods, hac_lags, &
   confidence_level, fit_rows, include_covariance) result(r)
! estimate_rolling_hac_regression: at each output row i fit the prefix 1..i (window absent)
! or the last `window` rows through i, with equal (span absent) or EWMA weights
real(dp), intent(in) :: y(:, :)
real(dp), intent(in), optional :: x(:, :)
integer, intent(in), optional :: window, min_periods, hac_lags, fit_rows(:)
real(dp), intent(in), optional :: span, confidence_level
logical, intent(in), optional :: include_covariance
type(rolling_hac_regression_result) :: r
type(hac_regression_result) :: h
integer :: nrow, m, k, mp, lags, nfit, o, i, req_start, start, nobs
real(dp) :: cl
logical :: cov_flag
nrow = size(y, 1); m = size(y, 2)
lags = 3
if (present(hac_lags)) lags = hac_lags
cl = 0.95_dp
if (present(confidence_level)) cl = confidence_level
if (lags < 0) call qis_error('hac_lags must be non-negative')
if (.not. (cl > 0.0_dp .and. cl < 1.0_dp)) call qis_error('confidence_level must be between zero and one')
if (present(span)) then
   if (.not. is_finite(span) .or. span <= 1.0_dp) call qis_error('span must be a finite number greater than one')
end if
if (nrow == 0) call qis_error('input dates must be nonempty')
if (.not. all(is_finite(y))) call qis_error('rolling HAC inputs must be finite; rows cannot be dropped or filled')
k = 1
if (present(x)) then
   if (size(x, 1) /= nrow) call qis_error('x must have exactly the same dates as y')
   if (.not. all(is_finite(x))) call qis_error('rolling HAC inputs must be finite; rows cannot be dropped or filled')
   k = 1 + size(x, 2)
end if
cov_flag = .false.
if (present(include_covariance)) cov_flag = include_covariance
r%window = 0
if (present(window)) then
   if (window <= k) call qis_error('window must exceed '//str(k)//' fitted parameters')
   r%window = window
end if
if (present(min_periods)) then
   mp = min_periods
else if (present(window)) then
   mp = window
else
   mp = max(24, k + 1)
end if
if (mp <= k) call qis_error('min_periods must exceed '//str(k)//' fitted parameters')
if (present(window)) then
   if (mp > window) call qis_error('min_periods must not exceed window')
end if
if (present(fit_rows)) then
   if (any(fit_rows < 1 .or. fit_rows > nrow)) call qis_error('fit_rows must be a subset of input rows')
   do i = 2, size(fit_rows)
      if (fit_rows(i) <= fit_rows(i - 1)) call qis_error('fit_rows must be ordered and unique')
   end do
   r%fit_rows = fit_rows
else
   r%fit_rows = [(i, i=1, nrow)]
end if
nfit = size(r%fit_rows)
allocate (r%coefficients(nfit, m*k), r%hac_se(nfit, m*k), r%pvalues(nfit, m*k), &
   r%confidence_lower(nfit, m*k), r%confidence_upper(nfit, m*k))
r%coefficients = nan(); r%hac_se = nan(); r%pvalues = nan()
r%confidence_lower = nan(); r%confidence_upper = nan()
allocate (r%requested_start(nfit), r%requested_end(nfit), r%actual_start(nfit), &
   r%actual_end(nfit), r%nobs(nfit), r%status(nfit), r%effective_nobs(nfit), r%hac_lags(nfit))
if (cov_flag) then
   allocate (r%parameter_covariance(m*k, m*k, nfit))
   r%parameter_covariance = nan()
end if
r%span = nan()
if (present(span)) r%span = span
r%confidence_level = cl
do o = 1, nfit
   i = r%fit_rows(o)
   if (present(window)) then
      req_start = i - window + 1
   else
      req_start = 1
   end if
   start = max(1, req_start)
   nobs = i - start + 1
   r%requested_start(o) = merge(req_start, 0, req_start >= 1)
   r%requested_end(o) = i
   r%actual_start(o) = start
   r%actual_end(o) = i
   r%nobs(o) = nobs
   r%effective_nobs(o) = nan()
   r%hac_lags(o) = nan()
   r%status(o) = rolling_hac_status_warmup
   if (nobs < mp) cycle
   if (present(x)) then
      h = estimate_hac_regression(y(start:i, :), x(start:i, :), span, lags, cl)
   else
      h = estimate_hac_regression(y(start:i, :), span=span, hac_lags=lags, confidence_level=cl)
   end if
   if (any(.not. is_finite(h%r_squared))) call qis_error('HAC fit at row '//str(i)// &
      ' failed: constant response sample has undefined R-squared')
   r%coefficients(o, :) = reshape(h%coefficients, [m*k])
   r%hac_se(o, :) = reshape(h%hac_se, [m*k])
   r%pvalues(o, :) = reshape(h%pvalues, [m*k])
   r%confidence_lower(o, :) = reshape(h%confidence_lower, [m*k])
   r%confidence_upper(o, :) = reshape(h%confidence_upper, [m*k])
   r%effective_nobs(o) = h%effective_nobs
   r%hac_lags(o) = real(h%hac_lags, dp)
   r%status(o) = rolling_hac_status_fitted
   if (cov_flag) r%parameter_covariance(:, :, o) = h%parameter_covariance
end do
end function estimate_rolling_hac_regression

end module qis_rolling_regression
